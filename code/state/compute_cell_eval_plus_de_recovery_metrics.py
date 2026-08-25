#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute Cell-Eval+ DE recovery metrics from pred_de.csv and real_de.csv.")
    p.add_argument("--pred-de", required=True)
    p.add_argument("--real-de", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--target-col", default="target")
    p.add_argument("--gene-col", default="feature")
    p.add_argument("--lfc-col", default="log2_fold_change")
    p.add_argument("--fdr-col", default="fdr")
    p.add_argument("--pval-col", default="p_value")
    p.add_argument("--fdr-threshold", type=float, default=0.05)
    p.add_argument("--min-abs-logfc", type=float, default=0.0)
    p.add_argument("--top-ks", default="50,100,200")
    p.add_argument("--gene-list", default="", help="Optional newline-delimited common evaluation gene list.")
    p.add_argument(
        "--var-gene-list",
        default="",
        help=(
            "Optional newline-delimited full var gene list. Use this when DE feature values "
            "are positional indices in a larger native gene space but --gene-list is a subset."
        ),
    )
    p.add_argument("--max-targets", type=int, default=0)
    return p.parse_args()


def read_de(path: str, args: argparse.Namespace, label: str) -> pd.DataFrame:
    log(f"Reading {label}: {path}")
    usecols = [args.target_col, args.gene_col, args.lfc_col]
    for c in [args.fdr_col, args.pval_col]:
        if c and c not in usecols:
            usecols.append(c)
    df = pd.read_csv(path, usecols=lambda c: c in set(usecols))
    required = [args.target_col, args.gene_col, args.lfc_col]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(f"{label} missing columns: {missing}")
    if args.fdr_col not in df.columns:
        df[args.fdr_col] = np.nan
    if args.pval_col not in df.columns:
        df[args.pval_col] = np.nan
    df[args.target_col] = df[args.target_col].astype(str)
    df[args.gene_col] = df[args.gene_col].astype(str)
    df[args.lfc_col] = pd.to_numeric(df[args.lfc_col], errors="coerce").replace([np.inf, -np.inf], np.nan).fillna(0.0).astype(float)
    df[args.fdr_col] = pd.to_numeric(df[args.fdr_col], errors="coerce")
    df[args.pval_col] = pd.to_numeric(df[args.pval_col], errors="coerce")
    df["abs_lfc"] = df[args.lfc_col].abs()
    df["is_sig"] = (df[args.fdr_col] <= args.fdr_threshold) & (df["abs_lfc"] >= args.min_abs_logfc)
    return df


def read_gene_tokens(path: str) -> list[str]:
    text = Path(path).read_text()
    # Some generated gene-list files contain literal backslash-n separators in one physical line.
    text = text.replace("\\n", "\n").replace("\r", "\n")
    return [x.strip() for x in text.splitlines() if x.strip()]


def map_positional_gene_ids(
    df: pd.DataFrame,
    gene_col: str,
    index_to_gene: list[str],
    label: str,
) -> tuple[pd.DataFrame, dict]:
    """Map DE feature IDs like 0..N-1 back to gene symbols by an explicit ordered list."""
    vals = df[gene_col].astype(str)
    numeric = pd.to_numeric(vals, errors="coerce")
    if numeric.isna().any():
        bad = vals[numeric.isna()].head(5).tolist()
        raise ValueError(
            f"{label} has no gene-name overlap with --gene-list and non-numeric {gene_col} values: {bad}"
        )
    if not np.all(np.equal(numeric.to_numpy(), np.floor(numeric.to_numpy()))):
        bad = vals[~np.equal(numeric.to_numpy(), np.floor(numeric.to_numpy()))].head(5).tolist()
        raise ValueError(
            f"{label} has no gene-name overlap with --gene-list and non-integer {gene_col} values: {bad}"
        )
    idx = numeric.astype(int)
    if (idx < 0).any() or (idx >= len(index_to_gene)).any():
        bad = vals[(idx < 0) | (idx >= len(index_to_gene))].head(5).tolist()
        raise ValueError(
            f"{label} positional {gene_col} values outside mapping range 0..{len(index_to_gene)-1}: {bad}"
        )
    out = df.copy()
    original_col = f"{gene_col}_original"
    if original_col not in out.columns:
        out[original_col] = out[gene_col].astype(str)
    out[gene_col] = [index_to_gene[i] for i in idx.to_numpy()]
    return out, {
        f"{label}_positional_feature_min": int(idx.min()) if len(idx) else None,
        f"{label}_positional_feature_max": int(idx.max()) if len(idx) else None,
        f"{label}_positional_feature_n_unique": int(idx.nunique()),
    }


def apply_gene_list(pred: pd.DataFrame, real: pd.DataFrame, args: argparse.Namespace) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    if not args.gene_list:
        genes = sorted(set(pred[args.gene_col]).intersection(set(real[args.gene_col])))
        joined = "\n".join(genes).encode()
        return pred, real, {
            "evaluation_gene_space": "native_de_intersection",
            "n_eval_genes": int(len(genes)),
            "gene_list_hash": hashlib.sha256(joined).hexdigest()[:16] if genes else "",
        }
    genes_requested = read_gene_tokens(args.gene_list)
    gene_set = set(genes_requested)
    pred_overlap = set(pred[args.gene_col]).intersection(gene_set)
    real_overlap = set(real[args.gene_col]).intersection(gene_set)
    positional_info = {}
    mapped_positionally = False
    if not pred_overlap and not real_overlap:
        if args.var_gene_list:
            index_to_gene = read_gene_tokens(args.var_gene_list)
            mapping_source = str(Path(args.var_gene_list).resolve())
            mapping_kind = "feature_index_to_var_gene_list_position"
        else:
            index_to_gene = genes_requested
            mapping_source = str(Path(args.gene_list).resolve())
            mapping_kind = "feature_index_to_gene_list_position"
        pred, pred_info = map_positional_gene_ids(pred, args.gene_col, index_to_gene, "pred_de")
        real, real_info = map_positional_gene_ids(real, args.gene_col, index_to_gene, "real_de")
        positional_info.update(pred_info)
        positional_info.update(real_info)
        mapped_positionally = True
        log(
            "Mapped numeric DE feature IDs to gene symbols by ordered mapping "
            f"(mapping={mapping_source}, n_genes={len(index_to_gene)})"
        )
    pred = pred[pred[args.gene_col].isin(gene_set)].copy()
    real = real[real[args.gene_col].isin(gene_set)].copy()
    # Build each membership set once. Rebuilding them inside the list
    # comprehension is catastrophic for full-space DE tables with millions of rows.
    pred_genes = set(pred[args.gene_col])
    real_genes = set(real[args.gene_col])
    genes = [g for g in genes_requested if g in pred_genes and g in real_genes]
    joined = "\n".join(genes).encode()
    return pred, real, {
        "evaluation_gene_space": "gene_list_position_mapped_de" if mapped_positionally else "gene_list",
        "gene_list_path": str(Path(args.gene_list).resolve()),
        "n_requested_genes": int(len(genes_requested)),
        "n_eval_genes": int(len(genes)),
        "gene_list_hash": hashlib.sha256(joined).hexdigest()[:16] if genes else "",
        "var_gene_list_path": str(Path(args.var_gene_list).resolve()) if args.var_gene_list else "",
        "de_feature_mapping": mapping_kind if mapped_positionally else "feature_gene_symbol",
        **positional_info,
    }


def top_genes(df: pd.DataFrame, gene_col: str, k: int) -> list[str]:
    if k <= 0:
        return []
    d = df.sort_values(["abs_lfc", gene_col], ascending=[False, True])
    return d[gene_col].head(k).tolist()


def cosine(x: np.ndarray, y: np.ndarray) -> float:
    den = np.linalg.norm(x) * np.linalg.norm(y)
    return float(np.dot(x, y) / den) if den > 0 else float("nan")


def signed_recovery(merged: pd.DataFrame, genes: set[str], gene_col: str, denom: int) -> tuple[float, float, int]:
    if denom <= 0:
        return float("nan"), float("nan"), 0
    if not genes:
        return 0.0, float("nan"), 0
    sub = merged.set_index(gene_col).loc[list(genes)]
    n_correct = int((np.sign(sub["real_lfc"]) == np.sign(sub["pred_lfc"])).sum())
    directionality_among_recovered = float(n_correct / len(sub)) if len(sub) else float("nan")
    return float(n_correct / denom), directionality_among_recovered, n_correct


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    top_ks = [int(x.strip()) for x in args.top_ks.split(",") if x.strip()]
    pred = read_de(args.pred_de, args, "pred_de")
    real = read_de(args.real_de, args, "real_de")
    pred, real, gene_info = apply_gene_list(pred, real, args)
    log(f"Evaluation gene space: {gene_info}")
    targets = sorted(set(pred[args.target_col]).intersection(set(real[args.target_col])))
    if args.max_targets:
        targets = targets[: args.max_targets]
    log(f"Computing DE recovery for {len(targets)} shared targets")

    rows = []
    # Grouping once avoids scanning both million-row tables again for every target.
    pred_by_target = pred.groupby(args.target_col, sort=False)
    real_by_target = real.groupby(args.target_col, sort=False)
    for i, target in enumerate(targets, start=1):
        pr = pred_by_target.get_group(target).copy()
        rr = real_by_target.get_group(target).copy()
        merged = rr[[args.gene_col, args.lfc_col, "abs_lfc", "is_sig"]].rename(columns={args.lfc_col: "real_lfc", "abs_lfc": "real_abs_lfc", "is_sig": "real_sig"}).merge(
            pr[[args.gene_col, args.lfc_col, "abs_lfc", "is_sig"]].rename(columns={args.lfc_col: "pred_lfc", "abs_lfc": "pred_abs_lfc", "is_sig": "pred_sig"}),
            on=args.gene_col,
            how="inner",
        )
        real_sig_genes = set(merged.loc[merged["real_sig"], args.gene_col])
        pred_sig_genes = set(merged.loc[merged["pred_sig"], args.gene_col])
        n_real = len(real_sig_genes)
        n_pred = len(pred_sig_genes)
        n_real_eff = max(n_real, 1)
        row = {
            "target": target,
            "n_genes_shared": int(len(merged)),
            "n_real_sig": int(n_real),
            "n_pred_sig": int(n_pred),
            "sig_overlap": int(len(real_sig_genes & pred_sig_genes)),
            "sig_recall": float(len(real_sig_genes & pred_sig_genes) / n_real) if n_real else float("nan"),
            "sig_precision": float(len(real_sig_genes & pred_sig_genes) / n_pred) if n_pred else float("nan"),
        }
        pred_rank = top_genes(merged.rename(columns={"pred_abs_lfc": "abs_lfc"}), args.gene_col, len(merged))
        real_rank = top_genes(merged.rename(columns={"real_abs_lfc": "abs_lfc"}), args.gene_col, len(merged))
        for k in top_ks:
            k_eff = min(k, len(merged))
            rt = set(real_rank[:k_eff])
            pt = set(pred_rank[:k_eff])
            ov = len(rt & pt)
            row[f"overlap_at_{k}"] = float(ov / k_eff) if k_eff else float("nan")
            row[f"precision_at_{k}"] = float(ov / k_eff) if k_eff else float("nan")
            row[f"real_sig_recall_at_{k}"] = float(len(pt & real_sig_genes) / n_real) if n_real else float("nan")
            sr, direc, n_correct = signed_recovery(merged, rt & pt, args.gene_col, k_eff)
            row[f"signed_recovery_at_{k}"] = sr
            row[f"directionality_among_recovered_at_{k}"] = direc
            row[f"n_correct_direction_at_{k}"] = n_correct
        k_nr = min(n_real_eff, len(merged))
        rt_nr = set(real_rank[:k_nr])
        pt_nr = set(pred_rank[:k_nr])
        ov_nr = len(rt_nr & pt_nr)
        recovery_nr = float(ov_nr / k_nr) if k_nr else float("nan")
        row["overlap_at_N_real"] = float(ov_nr / k_nr) if k_nr else float("nan")
        row["recovery_at_N_real"] = recovery_nr
        # Deprecated aliases kept for backward compatibility. When K=N_real,
        # precision and recall collapse to the same value as recovery_at_N_real.
        row["precision_at_N_real_deprecated"] = recovery_nr
        row["recall_at_N_real_deprecated"] = recovery_nr
        inter = list(rt_nr & pt_nr)
        if inter:
            sub = merged.set_index(args.gene_col).loc[inter]
            row["directionality_agreement_at_N_real"] = float((np.sign(sub["real_lfc"]) == np.sign(sub["pred_lfc"])).mean())
        else:
            row["directionality_agreement_at_N_real"] = float("nan")
        sr_nr, direc_nr, n_correct_nr = signed_recovery(merged, rt_nr & pt_nr, args.gene_col, k_nr)
        row["signed_recovery_at_N_real"] = sr_nr
        row["n_correct_direction_at_N_real"] = n_correct_nr
        if len(merged) >= 3 and merged["real_lfc"].std() > 0 and merged["pred_lfc"].std() > 0:
            row["spearman_lfc_all"] = float(spearmanr(merged["real_lfc"], merged["pred_lfc"]).statistic)
            row["cosine_logfc_all"] = cosine(merged["real_lfc"].to_numpy(), merged["pred_lfc"].to_numpy())
        else:
            row["spearman_lfc_all"] = float("nan")
            row["cosine_logfc_all"] = float("nan")
        real_top_nr = real_rank[:k_nr]
        if len(real_top_nr) >= 3:
            sub = merged.set_index(args.gene_col).loc[real_top_nr]
            row["spearman_lfc_real_top_N"] = float(spearmanr(sub["real_lfc"], sub["pred_lfc"]).statistic) if sub["real_lfc"].std() > 0 and sub["pred_lfc"].std() > 0 else float("nan")
            row["directionality_agreement_real_top_N"] = float((np.sign(sub["real_lfc"]) == np.sign(sub["pred_lfc"])).mean())
        else:
            row["spearman_lfc_real_top_N"] = float("nan")
            row["directionality_agreement_real_top_N"] = float("nan")
        rows.append(row)
        if i % 5 == 0 or i == len(targets):
            log(f"Processed {i}/{len(targets)} targets")

    out = pd.DataFrame(rows)
    out.to_csv(outdir / "cell_eval_plus_de_recovery_metrics.csv", index=False)
    num_cols = [c for c in out.columns if pd.api.types.is_numeric_dtype(out[c])]
    summary = {
        "pred_de": args.pred_de,
        "real_de": args.real_de,
        "outdir": str(outdir),
        "n_targets": int(len(out)),
        "n_expected_targets": int(len(set(pred[args.target_col]).union(set(real[args.target_col])))),
        "evaluation_coverage": float(len(out) / max(1, len(set(pred[args.target_col]).union(set(real[args.target_col]))))),
        **gene_info,
        "parameters": vars(args),
        "metric_means": {c: float(out[c].mean()) for c in num_cols},
        "metric_medians": {c: float(out[c].median()) for c in num_cols},
    }
    with open(outdir / "cell_eval_plus_de_recovery_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    log(f"Wrote {outdir / 'cell_eval_plus_de_recovery_metrics.csv'}")


if __name__ == "__main__":
    main()
