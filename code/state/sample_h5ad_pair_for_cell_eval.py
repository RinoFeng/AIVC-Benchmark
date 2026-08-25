#!/usr/bin/env python
"""Create sampled pred/real h5ad pairs for faster cell-eval.

The sampler reads AnnData in backed mode, samples cells by perturbation and
optional context column, optionally subsets/remaps genes, then writes small h5ad
files suitable for cell-eval full/de/anndata runs.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Iterable

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def log(msg: str) -> None:
    import datetime as _dt

    print(f"[{_dt.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def read_gene_tokens(path: str | None) -> list[str] | None:
    if not path:
        return None
    text = Path(path).read_text()
    # Some existing gene-list files contain literal "\n" in one physical line.
    text = text.replace("\\n", "\n")
    toks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        toks.extend([x for x in re.split(r"[\t, ]+", line) if x])
    return toks


def safe_name(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip())
    safe = safe.strip("_")
    return safe or "empty"


def map_gene_indices(
    adata: ad.AnnData,
    gene_list_path: str | None,
    var_gene_list_path: str | None,
) -> tuple[np.ndarray | slice, list[str], dict[str, object]]:
    if not gene_list_path:
        return slice(None), [str(x) for x in adata.var_names], {
            "evaluation_gene_space": "native",
            "n_eval_genes": int(adata.n_vars),
        }

    requested = read_gene_tokens(gene_list_path) or []
    if not requested:
        raise ValueError(f"No genes parsed from --gene-list: {gene_list_path}")

    var_names = [str(x) for x in adata.var_names]
    direct = {g: i for i, g in enumerate(var_names)}
    direct_hits = [g for g in requested if g in direct]
    if direct_hits:
        idx = np.array([direct[g] for g in direct_hits], dtype=np.int64)
        return idx, direct_hits, {
            "evaluation_gene_space": "gene_list_by_var_names",
            "gene_list_path": gene_list_path,
            "n_requested_genes": len(requested),
            "n_eval_genes": len(direct_hits),
            "n_missing_genes_by_name": len(requested) - len(direct_hits),
        }

    var_gene_list = read_gene_tokens(var_gene_list_path)
    if var_gene_list is None:
        raise ValueError(
            "No genes from --gene-list matched adata.var_names and --var-gene-list was not provided."
        )
    if len(var_gene_list) != adata.n_vars:
        raise ValueError(
            f"--var-gene-list length {len(var_gene_list)} != adata.n_vars {adata.n_vars}: {var_gene_list_path}"
        )
    mapped = {g: i for i, g in enumerate(var_gene_list)}
    hits = [g for g in requested if g in mapped]
    if not hits:
        raise ValueError(
            f"No requested genes matched var_names or var_gene_list. gene_list={gene_list_path} var_gene_list={var_gene_list_path}"
        )
    idx = np.array([mapped[g] for g in hits], dtype=np.int64)
    return idx, hits, {
        "evaluation_gene_space": "gene_list_via_var_gene_list",
        "gene_list_path": gene_list_path,
        "var_gene_list_path": var_gene_list_path,
        "n_requested_genes": len(requested),
        "n_eval_genes": len(hits),
        "n_missing_genes_by_name": len(requested) - len(hits),
        "gene_symbol_mapping": "external_var_gene_list",
    }


def parse_values(values: str | None, series: pd.Series) -> list[str]:
    if values:
        return [x.strip() for x in values.split(",") if x.strip()]
    return sorted(map(str, series.dropna().unique()))


def _context_subset(obs: pd.DataFrame, context_col: str | None, context_value: str | None) -> pd.DataFrame:
    if context_col:
        mask = obs[context_col].astype(str).to_numpy() == str(context_value)
        return obs.loc[mask]
    return obs


def choose_indices_for_pair(
    obs_real: pd.DataFrame,
    obs_pred: pd.DataFrame,
    pert_col: str,
    control_pert: str,
    context_col: str | None,
    context_value: str | None,
    max_cells_per_group: int,
    max_control_cells_per_context: int,
    min_cells_per_group: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    """Sample pred/real independently but keep the same perturbation set.

    Predicted and real AnnData objects are not guaranteed to have the same row
    order. Sampling by real positional indices and applying them to pred can
    produce different perturbation sets. This function samples each object from
    its own obs table after intersecting valid perturbations.
    """
    sub_real = _context_subset(obs_real, context_col, context_value)
    sub_pred = _context_subset(obs_pred, context_col, context_value)
    if sub_real.empty:
        raise ValueError(f"No real cells for context {context_col}={context_value}")
    if sub_pred.empty:
        raise ValueError(f"No pred cells for context {context_col}={context_value}")

    real_groups = {str(k): g.index.to_numpy() for k, g in sub_real.groupby(pert_col, observed=False, sort=True)}
    pred_groups = {str(k): g.index.to_numpy() for k, g in sub_pred.groupby(pert_col, observed=False, sort=True)}
    common = sorted(set(real_groups) & set(pred_groups))
    if control_pert not in common:
        raise ValueError(
            f"Control perturbation {control_pert!r} missing from common pred/real groups for context {context_value}"
        )

    valid: list[str] = []
    rows: list[dict[str, object]] = []
    for pert in common:
        n_real = int(len(real_groups[pert]))
        n_pred = int(len(pred_groups[pert]))
        ok = n_real >= min_cells_per_group and n_pred >= min_cells_per_group
        if ok:
            valid.append(pert)
        rows.append({
            "context_col": context_col or "",
            "context_value": context_value or "",
            "perturbation": pert,
            "n_real_total": n_real,
            "n_pred_total": n_pred,
            "valid_common_group": bool(ok),
        })

    if control_pert not in valid:
        raise ValueError(
            f"Control perturbation {control_pert!r} has fewer than min_cells_per_group={min_cells_per_group} cells in pred or real"
        )
    valid = [p for p in valid if p == control_pert or p != control_pert]

    selected_real: list[np.ndarray] = []
    selected_pred: list[np.ndarray] = []
    selected_rows: list[dict[str, object]] = []
    for pert in valid:
        cap = max_control_cells_per_context if pert == control_pert else max_cells_per_group
        real_pos = np.asarray(real_groups[pert], dtype=np.int64)
        pred_pos = np.asarray(pred_groups[pert], dtype=np.int64)
        n_real_total = int(real_pos.size)
        n_pred_total = int(pred_pos.size)
        if cap <= 0:
            n_pick_real = n_real_total
            n_pick_pred = n_pred_total
        else:
            # Keep pred/real sample sizes matched where possible. Cell-eval does
            # not require paired cells, but equal arm sizes reduce metric bias.
            n_pick = min(n_real_total, n_pred_total, cap)
            n_pick_real = n_pick
            n_pick_pred = n_pick
        if n_pick_real < n_real_total:
            real_pos = rng.choice(real_pos, size=n_pick_real, replace=False)
        if n_pick_pred < n_pred_total:
            pred_pos = rng.choice(pred_pos, size=n_pick_pred, replace=False)
        selected_real.append(real_pos.astype(np.int64))
        selected_pred.append(pred_pos.astype(np.int64))
        selected_rows.append({
            "context_col": context_col or "",
            "context_value": context_value or "",
            "perturbation": pert,
            "n_real_total": n_real_total,
            "n_pred_total": n_pred_total,
            "n_real_selected": int(n_pick_real),
            "n_pred_selected": int(n_pick_pred),
            "skipped": False,
        })

    if not selected_real or not selected_pred:
        raise ValueError(f"No common groups selected for context {context_value}")
    idx_real = np.concatenate(selected_real)
    idx_pred = np.concatenate(selected_pred)
    idx_real.sort()
    idx_pred.sort()

    count_frame = pd.DataFrame(rows).merge(
        pd.DataFrame(selected_rows),
        on=["context_col", "context_value", "perturbation", "n_real_total", "n_pred_total"],
        how="left",
    )
    count_frame["skipped"] = count_frame["skipped"].fillna(~count_frame["valid_common_group"])
    count_frame["n_real_selected"] = count_frame["n_real_selected"].fillna(0).astype(int)
    count_frame["n_pred_selected"] = count_frame["n_pred_selected"].fillna(0).astype(int)
    return idx_real, idx_pred, count_frame


def subset_write(
    src: ad.AnnData,
    idx: np.ndarray,
    gene_idx: np.ndarray | slice,
    gene_names: list[str],
    out_path: Path,
    compression: str | None,
) -> ad.AnnData:
    log(f"slice {out_path.name}: n_obs={len(idx)} n_vars={len(gene_names)}")
    sub = src[idx, gene_idx].to_memory().copy()
    # Put mapped gene symbols into var_names so cell-eval DE feature IDs are comparable.
    sub.var = sub.var.copy()
    sub.var_names = pd.Index(gene_names)
    sub.var_names_make_unique()
    if sparse.issparse(sub.X):
        sub.X = sub.X.astype(np.float32)
    else:
        sub.X = np.asarray(sub.X, dtype=np.float32)
    log(f"write {out_path}")
    sub.write_h5ad(out_path, compression=compression)
    return sub


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--adata-pred", required=True)
    ap.add_argument("--adata-real", required=True)
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--pert-col", default="cytokine")
    ap.add_argument("--control-pert", default="PBS")
    ap.add_argument("--context-col", default="")
    ap.add_argument("--context-values", default="")
    ap.add_argument("--max-cells-per-group", type=int, default=500)
    ap.add_argument("--max-control-cells-per-context", type=int, default=2000)
    ap.add_argument("--min-cells-per-group", type=int, default=20)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--gene-list", default="")
    ap.add_argument("--var-gene-list", default="")
    ap.add_argument("--compression", default="lzf", choices=["none", "lzf", "gzip"])
    args = ap.parse_args()

    out_root = Path(args.out_root)
    out_root.mkdir(parents=True, exist_ok=True)
    compression = None if args.compression == "none" else args.compression

    log(f"read pred backed: {args.adata_pred}")
    pred = ad.read_h5ad(args.adata_pred, backed="r")
    log(f"read real backed: {args.adata_real}")
    real = ad.read_h5ad(args.adata_real, backed="r")
    if pred.n_vars != real.n_vars:
        raise ValueError(f"n_vars mismatch pred={pred.n_vars} real={real.n_vars}")

    context_col = args.context_col.strip() or None
    for col in [args.pert_col] + ([context_col] if context_col else []):
        if col not in real.obs.columns:
            raise ValueError(f"Column {col!r} missing from real.obs: {list(real.obs.columns)}")
        if col not in pred.obs.columns:
            raise ValueError(f"Column {col!r} missing from pred.obs: {list(pred.obs.columns)}")

    gene_idx, gene_names, gene_info = map_gene_indices(real, args.gene_list or None, args.var_gene_list or None)
    log(f"gene_info={gene_info}")

    if context_col:
        contexts = parse_values(args.context_values or None, real.obs[context_col].astype(str))
    else:
        contexts = [""]

    rng = np.random.default_rng(args.seed)
    manifest_rows: list[dict[str, object]] = []
    all_counts: list[pd.DataFrame] = []
    for ctx in contexts:
        label = safe_name(ctx) if ctx else "all"
        ctx_dir = out_root / label
        ctx_dir.mkdir(parents=True, exist_ok=True)
        log(f"context {ctx or 'all'} -> {ctx_dir}")

        idx_real, idx_pred, counts = choose_indices_for_pair(
            real.obs.reset_index(drop=True),
            pred.obs.reset_index(drop=True),
            pert_col=args.pert_col,
            control_pert=args.control_pert,
            context_col=context_col,
            context_value=ctx if ctx else None,
            max_cells_per_group=args.max_cells_per_group,
            max_control_cells_per_context=args.max_control_cells_per_context,
            min_cells_per_group=args.min_cells_per_group,
            rng=rng,
        )

        pred_out = ctx_dir / "adata_pred.h5ad"
        real_out = ctx_dir / "adata_real.h5ad"
        subset_write(pred, idx_pred, gene_idx, gene_names, pred_out, compression)
        subset_write(real, idx_real, gene_idx, gene_names, real_out, compression)

        counts.insert(0, "context_safe", label)
        counts.to_csv(ctx_dir / "sample_counts.csv", index=False)
        all_counts.append(counts)
        manifest_rows.append({
            "context": ctx,
            "context_safe": label,
            "adata_pred": str(pred_out),
            "adata_real": str(real_out),
            "n_obs": int(len(idx_real)),
            "n_vars": int(len(gene_names)),
        })

    pd.DataFrame(manifest_rows).to_csv(out_root / "sampled_pairs.tsv", sep="\t", index=False)
    if all_counts:
        pd.concat(all_counts, ignore_index=True).to_csv(out_root / "sample_counts_all.csv", index=False)
    with open(out_root / "sampling_request.json", "w") as fh:
        json.dump({
            "adata_pred": args.adata_pred,
            "adata_real": args.adata_real,
            "out_root": str(out_root),
            "pert_col": args.pert_col,
            "control_pert": args.control_pert,
            "context_col": context_col,
            "context_values": contexts,
            "max_cells_per_group": args.max_cells_per_group,
            "max_control_cells_per_context": args.max_control_cells_per_context,
            "min_cells_per_group": args.min_cells_per_group,
            "seed": args.seed,
            "gene_info": gene_info,
        }, fh, indent=2)
    log(f"done: {out_root}")


if __name__ == "__main__":
    main()
