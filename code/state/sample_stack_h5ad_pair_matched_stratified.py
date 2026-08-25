#!/usr/bin/env python
"""Create Stack pred/real matched sampled h5ad pairs with optional HVG overlap.

Stack PBMC predictions are generated from query/control cells, so pred and real
condition sizes can differ strongly. This sampler matches pred/real within:

    context column x perturbation column x optional strata columns

For donor zero-shot use context=donor and strata=cell_type.
For celltype zero-shot use context=cell_type and strata=donor.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def safe_name(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value).strip()).strip("_")
    return safe or "empty"


def read_gene_tokens(path: str | None) -> list[str] | None:
    if not path:
        return None
    text = Path(path).read_text()
    text = text.replace("\\n", "\n").replace("\r", "\n")
    toks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        toks.extend([x for x in re.split(r"[\t, ]+", line) if x])
    return toks


def parse_csv_values(value: str | None) -> list[str]:
    if not value:
        return []
    return [x.strip() for x in value.split(",") if x.strip()]


def parse_cols(value: str | None) -> list[str]:
    return parse_csv_values(value)


def sizeof_gib(n_bytes: int) -> float:
    return n_bytes / 1024**3


def matrix_nbytes(x) -> int:
    if sparse.issparse(x):
        return int(x.data.nbytes + x.indices.nbytes + x.indptr.nbytes)
    return int(np.asarray(x).nbytes)


def map_gene_indices(
    a: ad.AnnData,
    gene_list_path: str | None,
    var_gene_list_path: str | None,
) -> tuple[np.ndarray | slice, list[str], dict[str, object]]:
    if not gene_list_path:
        genes = [str(x) for x in a.var_names]
        return slice(None), genes, {
            "evaluation_gene_space": "native",
            "n_eval_genes": int(a.n_vars),
            "gene_list_hash": hashlib.sha256("\n".join(genes).encode()).hexdigest()[:16],
        }

    requested = read_gene_tokens(gene_list_path) or []
    if not requested:
        raise ValueError(f"No genes parsed from --gene-list: {gene_list_path}")

    var_names = [str(x) for x in a.var_names]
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
            "gene_list_hash": hashlib.sha256("\n".join(direct_hits).encode()).hexdigest()[:16],
        }

    var_gene_list = read_gene_tokens(var_gene_list_path)
    if var_gene_list is None:
        raise ValueError("No gene-list hits in var_names and --var-gene-list was not provided.")
    if len(var_gene_list) != a.n_vars:
        raise ValueError(f"--var-gene-list length {len(var_gene_list)} != adata.n_vars {a.n_vars}")
    mapped = {g: i for i, g in enumerate(var_gene_list)}
    hits = [g for g in requested if g in mapped]
    if not hits:
        raise ValueError("No requested genes matched var_names or --var-gene-list.")
    idx = np.array([mapped[g] for g in hits], dtype=np.int64)
    return idx, hits, {
        "evaluation_gene_space": "gene_list_via_var_gene_list",
        "gene_list_path": gene_list_path,
        "var_gene_list_path": var_gene_list_path,
        "n_requested_genes": len(requested),
        "n_eval_genes": len(hits),
        "n_missing_genes_by_name": len(requested) - len(hits),
        "gene_symbol_mapping": "external_var_gene_list",
        "gene_list_hash": hashlib.sha256("\n".join(hits).encode()).hexdigest()[:16],
    }


def make_obs_frame(a: ad.AnnData, cols: list[str]) -> pd.DataFrame:
    missing = [c for c in cols if c not in a.obs.columns]
    if missing:
        raise ValueError(f"Missing obs columns {missing}; available={list(a.obs.columns)}")
    df = a.obs[cols].copy()
    for c in cols:
        df[c] = df[c].astype(str)
    df["_pos"] = np.arange(a.n_obs, dtype=np.int64)
    return df


def get_context_values(
    real_obs: pd.DataFrame,
    pred_obs: pd.DataFrame,
    context_col: str,
    requested: list[str],
) -> list[str]:
    if requested:
        return requested
    real_values = set(real_obs[context_col].dropna().astype(str))
    pred_values = set(pred_obs[context_col].dropna().astype(str))
    return sorted(real_values & pred_values)


def sample_positions(
    real_ctx: pd.DataFrame,
    pred_ctx: pd.DataFrame,
    context_col: str,
    context_value: str,
    pert_col: str,
    control_pert: str,
    strata_cols: list[str],
    max_cells_per_stratum: int,
    max_control_cells_per_stratum: int,
    min_cells_per_stratum: int,
    mode: str,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    group_cols = [pert_col] + strata_cols
    real_groups = {k: g["_pos"].to_numpy(dtype=np.int64) for k, g in real_ctx.groupby(group_cols, sort=True, observed=False)}
    pred_groups = {k: g["_pos"].to_numpy(dtype=np.int64) for k, g in pred_ctx.groupby(group_cols, sort=True, observed=False)}
    common_keys = sorted(set(real_groups) & set(pred_groups), key=lambda x: tuple(map(str, x if isinstance(x, tuple) else (x,))))
    if not common_keys:
        raise ValueError(f"No common pred/real groups for {context_col}={context_value}")

    if mode == "uniform_strata":
        strata_to_perts: dict[tuple[str, ...], set[str]] = {}
        for key in common_keys:
            key_t = key if isinstance(key, tuple) else (key,)
            pert = str(key_t[0])
            strata = tuple(map(str, key_t[1:]))
            strata_to_perts.setdefault(strata, set()).add(pert)
        perts = {str(k[0] if isinstance(k, tuple) else k) for k in common_keys}
        valid_strata = {s for s, ps in strata_to_perts.items() if control_pert in ps and len(ps) >= 2}
        common_keys = [k for k in common_keys if tuple(map(str, (k if isinstance(k, tuple) else (k,))[1:])) in valid_strata]
        if control_pert not in perts:
            raise ValueError(f"Control perturbation {control_pert!r} missing for {context_col}={context_value}")

    selected_real: list[np.ndarray] = []
    selected_pred: list[np.ndarray] = []
    rows: list[dict[str, object]] = []
    for key in common_keys:
        key_t = key if isinstance(key, tuple) else (key,)
        pert = str(key_t[0])
        strata = tuple(map(str, key_t[1:]))
        real_pos = real_groups[key]
        pred_pos = pred_groups[key]
        cap = max_control_cells_per_stratum if pert == control_pert else max_cells_per_stratum
        n_pick = min(real_pos.size, pred_pos.size)
        if cap > 0:
            n_pick = min(n_pick, cap)
        ok = n_pick >= min_cells_per_stratum
        row = {
            "context_col": context_col,
            "context_value": context_value,
            "perturbation": pert,
            "strata_key": "|".join(strata),
            "n_real_total": int(real_pos.size),
            "n_pred_total": int(pred_pos.size),
            "n_selected_each": int(n_pick if ok else 0),
            "selected": bool(ok),
            "sampling_mode": mode,
        }
        for c, v in zip(strata_cols, strata):
            row[c] = v
        rows.append(row)
        if not ok:
            continue
        if real_pos.size > n_pick:
            real_pos = rng.choice(real_pos, size=n_pick, replace=False)
        if pred_pos.size > n_pick:
            pred_pos = rng.choice(pred_pos, size=n_pick, replace=False)
        selected_real.append(real_pos.astype(np.int64))
        selected_pred.append(pred_pos.astype(np.int64))

    if not selected_real:
        raise ValueError(f"No groups selected for {context_col}={context_value}; lower --min-cells-per-stratum or caps.")
    idx_real = np.concatenate(selected_real)
    idx_pred = np.concatenate(selected_pred)
    idx_real.sort()
    idx_pred.sort()
    return idx_real, idx_pred, pd.DataFrame(rows)


def subset_write(
    src: ad.AnnData,
    idx: np.ndarray,
    gene_idx: np.ndarray | slice,
    gene_names: list[str],
    out_path: Path,
    compression: str | None,
) -> None:
    log(f"slice {out_path.name}: n_obs={len(idx)} n_vars={len(gene_names)}")
    t0 = time.time()
    sub = src[idx, gene_idx].to_memory().copy()
    sub.var = sub.var.copy()
    sub.var_names = pd.Index(gene_names)
    sub.var_names_make_unique()
    if sparse.issparse(sub.X):
        sub.X = sub.X.astype(np.float32).tocsr()
    else:
        sub.X = np.ascontiguousarray(sub.X, dtype=np.float32)
    sub.layers.clear()
    sub.obsm.clear()
    sub.varm.clear()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".tmp")
    if tmp.exists():
        tmp.unlink()
    log(f"write {tmp}: x_gib={sizeof_gib(matrix_nbytes(sub.X)):.2f} compression={compression}")
    sub.write_h5ad(tmp, compression=compression)
    tmp.replace(out_path)
    log(f"wrote {out_path}: size_gib={sizeof_gib(out_path.stat().st_size):.2f} elapsed_min={(time.time() - t0) / 60:.1f}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--adata-pred", required=True)
    ap.add_argument("--adata-real", required=True)
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--context-col", required=True)
    ap.add_argument("--context-values", default="")
    ap.add_argument("--pert-col", default="cytokine")
    ap.add_argument("--control-pert", default="PBS")
    ap.add_argument("--strata-cols", default="")
    ap.add_argument("--max-cells-per-stratum", type=int, default=500)
    ap.add_argument("--max-control-cells-per-stratum", type=int, default=2000)
    ap.add_argument("--min-cells-per-stratum", type=int, default=10)
    ap.add_argument("--sampling-mode", choices=["real_stratified", "uniform_strata"], default="real_stratified")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--gene-list", default="")
    ap.add_argument("--var-gene-list", default="")
    ap.add_argument("--compression", choices=["none", "lzf", "gzip"], default="lzf")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    out_root = Path(args.out_root)
    out_root.mkdir(parents=True, exist_ok=True)
    compression = None if args.compression == "none" else args.compression
    strata_cols = parse_cols(args.strata_cols)
    obs_cols = sorted(set([args.context_col, args.pert_col] + strata_cols))

    log(f"read pred backed: {args.adata_pred}")
    pred = ad.read_h5ad(args.adata_pred, backed="r")
    log(f"read real backed: {args.adata_real}")
    real = ad.read_h5ad(args.adata_real, backed="r")
    try:
        if pred.n_vars != real.n_vars:
            raise ValueError(f"n_vars mismatch pred={pred.n_vars} real={real.n_vars}")
        gene_idx, gene_names, gene_info = map_gene_indices(real, args.gene_list or None, args.var_gene_list or None)
        log(f"gene_info={gene_info}")
        log(f"load obs columns: {obs_cols}")
        real_obs = make_obs_frame(real, obs_cols)
        pred_obs = make_obs_frame(pred, obs_cols)
        contexts = get_context_values(real_obs, pred_obs, args.context_col, parse_csv_values(args.context_values))
        if not contexts:
            raise ValueError(f"No common contexts found for column {args.context_col}")
        log(f"contexts={contexts}")

        rng = np.random.default_rng(args.seed)
        manifest_rows: list[dict[str, object]] = []
        all_counts: list[pd.DataFrame] = []
        for ctx in contexts:
            label = safe_name(ctx)
            ctx_dir = out_root / label
            pred_out = ctx_dir / "adata_pred.h5ad"
            real_out = ctx_dir / "adata_real.h5ad"
            if not args.force and pred_out.exists() and real_out.exists() and (ctx_dir / "sample_counts.csv").exists():
                log(f"{label}: reuse existing sampled pair")
                manifest_rows.append({
                    "context": ctx,
                    "context_safe": label,
                    "adata_pred": str(pred_out),
                    "adata_real": str(real_out),
                    "n_vars": len(gene_names),
                    "reused": True,
                })
                continue

            real_ctx = real_obs.loc[real_obs[args.context_col] == str(ctx)]
            pred_ctx = pred_obs.loc[pred_obs[args.context_col] == str(ctx)]
            if real_ctx.empty or pred_ctx.empty:
                log(f"{label}: skip empty context real={len(real_ctx)} pred={len(pred_ctx)}")
                continue
            log(f"{label}: sample context real_total={len(real_ctx)} pred_total={len(pred_ctx)}")
            idx_real, idx_pred, counts = sample_positions(
                real_ctx=real_ctx,
                pred_ctx=pred_ctx,
                context_col=args.context_col,
                context_value=str(ctx),
                pert_col=args.pert_col,
                control_pert=args.control_pert,
                strata_cols=strata_cols,
                max_cells_per_stratum=args.max_cells_per_stratum,
                max_control_cells_per_stratum=args.max_control_cells_per_stratum,
                min_cells_per_stratum=args.min_cells_per_stratum,
                mode=args.sampling_mode,
                rng=rng,
            )
            subset_write(pred, idx_pred, gene_idx, gene_names, pred_out, compression)
            subset_write(real, idx_real, gene_idx, gene_names, real_out, compression)
            counts.to_csv(ctx_dir / "sample_counts.csv", index=False)
            all_counts.append(counts)
            manifest_rows.append({
                "context": ctx,
                "context_safe": label,
                "adata_pred": str(pred_out),
                "adata_real": str(real_out),
                "n_obs_pred": int(len(idx_pred)),
                "n_obs_real": int(len(idx_real)),
                "n_vars": int(len(gene_names)),
                "reused": False,
            })

        pd.DataFrame(manifest_rows).to_csv(out_root / "sampled_pairs.tsv", sep="\t", index=False)
        if all_counts:
            pd.concat(all_counts, ignore_index=True).to_csv(out_root / "sample_counts_all.csv", index=False)
        request = vars(args).copy()
        request["contexts"] = contexts
        request["strata_cols"] = strata_cols
        request["gene_info"] = gene_info
        (out_root / "sampling_request.json").write_text(json.dumps(request, indent=2) + "\n")
        log(f"done: {out_root}")
    finally:
        if getattr(pred, "isbacked", False):
            pred.file.close()
        if getattr(real, "isbacked", False):
            real.file.close()


if __name__ == "__main__":
    main()
