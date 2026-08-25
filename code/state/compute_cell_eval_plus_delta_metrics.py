#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import time
import hashlib
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/data/zyfeng/State/tmp/matplotlib_cache")
os.environ.setdefault("NUMBA_CACHE_DIR", "/data/zyfeng/State/tmp/numba_cache")
os.environ.setdefault("TMPDIR", "/data/zyfeng/State/tmp")
for _p in (os.environ["MPLCONFIGDIR"], os.environ["NUMBA_CACHE_DIR"], os.environ["TMPDIR"]):
    Path(_p).mkdir(parents=True, exist_ok=True)

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import pearsonr, spearmanr


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute Cell-Eval+ delta/global perturbation effect metrics from pred/real h5ad.")
    p.add_argument("--adata-pred", required=True)
    p.add_argument("--adata-real", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--pert-col", default="cytokine")
    p.add_argument("--control-pert", default="PBS")
    p.add_argument("--group-cols", default="cytokine", help="Comma-separated obs columns for conditions. Include pert-col. Examples: cytokine or cytokine,cell_type")
    p.add_argument("--control-group-cols", default="", help="Columns used to match controls. Default: group-cols without pert-col. Example: cell_type")
    p.add_argument("--control-reference", choices=["separate", "real"], default="separate", help="separate: pred_delta=pred_pert-pred_ctrl, real_delta=real_pert-real_ctrl. real: both subtract real_ctrl.")
    p.add_argument("--skip-control", action=argparse.BooleanOptionalAction, default=True)
    p.add_argument("--min-cells-per-group", type=int, default=20)
    p.add_argument("--max-cells-per-group", type=int, default=0, help="0 means use all cells; otherwise random cap per group/control.")
    p.add_argument("--max-groups", type=int, default=0)
    p.add_argument("--preload-x-in-memory", action="store_true", help="Load pred/real X into RAM once before group calculations. Faster for large dense uncompressed h5ad on enough memory.")
    p.add_argument("--gene-list", default="", help="Optional newline-delimited gene list. Metrics are restricted to these genes in this order when present.")
    p.add_argument("--var-gene-list", default="", help="Optional full var-position gene list for h5ad files whose var_names are column indices.")
    p.add_argument("--sign-top-k", type=int, default=100, help="Compute sign match on top-K real absolute delta genes.")
    p.add_argument("--sign-real-threshold", type=float, default=0.0, help="Compute sign match only where abs(real delta) exceeds this threshold; 0 disables threshold-specific filtering.")
    p.add_argument("--norm-eps", type=float, default=1e-8, help="Epsilon for log2 delta norm ratio.")
    p.add_argument("--min-real-delta-norm", type=float, default=1e-8, help="Rows below this real delta norm are excluded from norm-ratio summary interpretation.")
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def obs_key(obs: pd.DataFrame, cols: list[str]) -> pd.Series:
    if not cols:
        return pd.Series(["__all__"] * len(obs), index=obs.index)
    if len(cols) == 1:
        return obs[cols[0]].astype(str)
    return obs[cols].astype(str).agg("|".join, axis=1)


def to_dense(x) -> np.ndarray:
    if sparse.issparse(x):
        x = x.toarray()
    return np.asarray(x, dtype=np.float32)


def sample_idx(idx: np.ndarray, max_n: int, rng: np.random.Generator) -> np.ndarray:
    idx = np.asarray(idx, dtype=np.int64)
    if max_n and idx.size > max_n:
        idx = rng.choice(idx, size=max_n, replace=False)
    return np.sort(idx)


def mean_rows(a: ad.AnnData | np.ndarray, idx: np.ndarray, max_n: int, rng: np.random.Generator) -> tuple[np.ndarray, int]:
    idx = sample_idx(idx, max_n, rng)
    if isinstance(a, np.ndarray):
        x = a[idx, :]
    else:
        x = to_dense(a.X[idx, :])
    return x.mean(axis=0).astype(np.float64), int(idx.size)


def preload_x(a: ad.AnnData, label: str) -> np.ndarray:
    log(f"Preloading {label}.X into memory shape={a.shape}")
    t0 = time.time()
    x = to_dense(a.X[:, :])
    x = np.ascontiguousarray(x, dtype=np.float32)
    gib = x.nbytes / 1024**3
    log(f"Preloaded {label}.X into memory: {gib:.2f} GiB, elapsed={(time.time() - t0) / 60:.1f} min")
    return x


def read_gene_tokens(path: str) -> list[str]:
    text = Path(path).read_text()
    # Some generated metadata files contain literal backslash-n separators in one physical line.
    text = text.replace("\\n", "\n").replace("\r", "\n")
    return [x.strip() for x in text.splitlines() if x.strip()]


def load_gene_list(path: str, pred: ad.AnnData, real: ad.AnnData, var_gene_list: str = "") -> tuple[np.ndarray | None, dict]:
    if not path:
        return None, {"evaluation_gene_space": "native", "n_eval_genes": int(pred.n_vars), "gene_list_hash": ""}
    genes = read_gene_tokens(path)
    if not genes:
        raise ValueError(f"Empty --gene-list: {path}")
    pred_pos = pd.Series(np.arange(pred.n_vars), index=pred.var_names.astype(str))
    real_pos = pd.Series(np.arange(real.n_vars), index=real.var_names.astype(str))
    keep = [g for g in genes if g in pred_pos.index and g in real_pos.index]
    if not keep and var_gene_list:
        var_genes = read_gene_tokens(var_gene_list)
        if len(var_genes) != pred.n_vars or len(var_genes) != real.n_vars:
            raise ValueError(
                f"--var-gene-list length does not match h5ad n_vars "
                f"(var_gene_list={len(var_genes)}, pred.n_vars={pred.n_vars}, real.n_vars={real.n_vars})."
            )
        var_pos = pd.Series(np.arange(len(var_genes)), index=pd.Index(var_genes).astype(str))
        keep = [g for g in genes if g in var_pos.index]
        if keep:
            idx = var_pos.loc[keep].to_numpy(dtype=np.int64)
            joined = "\n".join(keep).encode()
            return idx, {
                "evaluation_gene_space": "gene_list_via_var_gene_list",
                "gene_list_path": str(Path(path).resolve()),
                "var_gene_list_path": str(Path(var_gene_list).resolve()),
                "n_requested_genes": int(len(genes)),
                "n_eval_genes": int(len(keep)),
                "n_missing_genes_by_name": int(len(genes) - len(keep)),
                "gene_list_hash": hashlib.sha256(joined).hexdigest()[:16],
                "gene_symbol_mapping": "external_var_gene_list",
            }
    if not keep:
        if pred.n_vars == real.n_vars == len(genes):
            joined = "\n".join(genes).encode()
            return None, {
                "evaluation_gene_space": "gene_list_position_fallback",
                "gene_list_path": str(Path(path).resolve()),
                "n_requested_genes": int(len(genes)),
                "n_eval_genes": int(pred.n_vars),
                "n_missing_genes_by_name": int(len(genes)),
                "gene_list_hash": hashlib.sha256(joined).hexdigest()[:16],
                "gene_symbol_mapping": "column_index_to_gene_list_position",
                "column_index_min": 0,
                "column_index_max": int(pred.n_vars - 1),
                "warning": "No gene names matched pred/real var_names; interpreting column i as gene-list line i because n_vars equals gene-list length.",
            }
        raise ValueError(
            "No genes from --gene-list are present in both pred and real, and positional fallback is unsafe "
            f"(pred.n_vars={pred.n_vars}, real.n_vars={real.n_vars}, gene_list={len(genes)})."
        )
    idx_pred = pred_pos.loc[keep].to_numpy(dtype=np.int64)
    idx_real = real_pos.loc[keep].to_numpy(dtype=np.int64)
    if not np.array_equal(idx_pred, idx_real) or not np.array_equal(pred.var_names[idx_pred].astype(str), real.var_names[idx_real].astype(str)):
        # The downstream slicing assumes the same column positions. Fall back to
        # requiring identical var order rather than silently mismatching genes.
        raise ValueError("Pred/real gene positions differ for --gene-list; align h5ad var order first.")
    joined = "\n".join(keep).encode()
    return idx_pred, {
        "evaluation_gene_space": "gene_list",
        "gene_list_path": str(Path(path).resolve()),
        "n_eval_genes": int(len(keep)),
        "n_requested_genes": int(len(genes)),
        "gene_list_hash": hashlib.sha256(joined).hexdigest()[:16],
    }


def safe_corr(fn, x, y) -> float:
    if x.size < 2 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(fn(x, y)[0])


def cosine(x, y) -> float:
    den = np.linalg.norm(x) * np.linalg.norm(y)
    if den == 0:
        return float("nan")
    return float(np.dot(x, y) / den)


def ols_with_intercept(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    if x.size < 2 or np.std(x) == 0:
        return float("nan"), float("nan"), float("nan")
    X = np.column_stack([np.ones_like(x), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return float(beta[1]), float(beta[0]), float(r2)


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    group_cols = [c.strip() for c in args.group_cols.split(",") if c.strip()]
    if not group_cols:
        raise ValueError("--group-cols cannot be empty")
    if args.pert_col not in group_cols:
        group_cols = [args.pert_col] + group_cols
    if args.control_group_cols.strip():
        control_group_cols = [c.strip() for c in args.control_group_cols.split(",") if c.strip()]
    else:
        control_group_cols = [c for c in group_cols if c != args.pert_col]

    log(f"Reading pred backed: {args.adata_pred}")
    pred = ad.read_h5ad(args.adata_pred, backed="r")
    log(f"Reading real backed: {args.adata_real}")
    real = ad.read_h5ad(args.adata_real, backed="r")
    if pred.shape != real.shape:
        raise ValueError(f"shape mismatch: pred={pred.shape} real={real.shape}")
    for col in set(group_cols + control_group_cols + [args.pert_col]):
        if col and (col not in pred.obs or col not in real.obs):
            raise KeyError(f"Missing obs column {col!r}")
    gene_idx, gene_info = load_gene_list(args.gene_list, pred, real, args.var_gene_list)
    if gene_idx is not None:
        pred = pred[:, gene_idx]
        real = real[:, gene_idx]
    log(f"Evaluation gene space: {gene_info}")

    pred_x = real_x = None
    if args.preload_x_in_memory:
        pred_x = preload_x(pred, "pred")
        real_x = preload_x(real, "real")

    pred_group_key = obs_key(pred.obs, group_cols).to_numpy()
    real_group_key = obs_key(real.obs, group_cols).to_numpy()
    pred_ctrl_key = obs_key(pred.obs, control_group_cols).to_numpy()
    real_ctrl_key = obs_key(real.obs, control_group_cols).to_numpy()
    pred_pert = pred.obs[args.pert_col].astype(str).to_numpy()
    real_pert = real.obs[args.pert_col].astype(str).to_numpy()

    group_counts = pd.concat([
        pd.Series(pred_group_key).value_counts().rename("n_pred"),
        pd.Series(real_group_key).value_counts().rename("n_real"),
    ], axis=1).fillna(0).astype(int).reset_index(names="group_key")
    parts = group_counts["group_key"].str.split("|", regex=False, expand=True)
    for i, c in enumerate(group_cols):
        group_counts[c] = parts[i]
    if args.skip_control:
        group_counts = group_counts[group_counts[args.pert_col].astype(str) != args.control_pert].copy()
    group_counts = group_counts[(group_counts["n_pred"] >= args.min_cells_per_group) & (group_counts["n_real"] >= args.min_cells_per_group)]
    if args.max_groups:
        group_counts = group_counts.head(args.max_groups).copy()
    group_counts.to_csv(outdir / "cell_eval_plus_delta_group_counts.csv", index=False)

    # Cache control means by context key.
    control_cache: dict[tuple[str, str], tuple[np.ndarray, int]] = {}

    def get_control(a: ad.AnnData | np.ndarray, ctrl_keys: np.ndarray, pert_vals: np.ndarray, key: str, label: str) -> tuple[np.ndarray, int]:
        cache_key = (label, key)
        if cache_key in control_cache:
            return control_cache[cache_key]
        idx = np.where((ctrl_keys == key) & (pert_vals == args.control_pert))[0]
        if idx.size < args.min_cells_per_group and key != "__all__":
            idx = np.where(pert_vals == args.control_pert)[0]
        if idx.size < args.min_cells_per_group:
            raise ValueError(f"Not enough control cells for key={key!r}, label={label}, n={idx.size}")
        val = mean_rows(a, idx, args.max_cells_per_group, rng)
        control_cache[cache_key] = val
        return val

    rows = []
    for i, rec in enumerate(group_counts.to_dict("records"), start=1):
        gkey = rec["group_key"]
        ctrl_key = "|".join(str(rec[c]) for c in control_group_cols) if control_group_cols else "__all__"
        pred_idx = np.where(pred_group_key == gkey)[0]
        real_idx = np.where(real_group_key == gkey)[0]
        pred_source = pred_x if pred_x is not None else pred
        real_source = real_x if real_x is not None else real
        pred_mean, n_pred_used = mean_rows(pred_source, pred_idx, args.max_cells_per_group, rng)
        real_mean, n_real_used = mean_rows(real_source, real_idx, args.max_cells_per_group, rng)
        real_ctrl, n_real_ctrl = get_control(real_source, real_ctrl_key, real_pert, ctrl_key, "real")
        if args.control_reference == "real":
            pred_ctrl, n_pred_ctrl = real_ctrl, n_real_ctrl
        else:
            pred_ctrl, n_pred_ctrl = get_control(pred_source, pred_ctrl_key, pred_pert, ctrl_key, "pred")
        dp = pred_mean - pred_ctrl
        dr = real_mean - real_ctrl
        norm_p = float(np.linalg.norm(dp))
        norm_r = float(np.linalg.norm(dr))
        den = float(np.dot(dr, dr))
        slope_origin = float(np.dot(dr, dp) / den) if den > 0 else float("nan")
        slope, intercept, r2 = ols_with_intercept(dr, dp)
        sign_mask_all = (np.abs(dp) > 0) | (np.abs(dr) > 0)
        sign_match_all = float((np.sign(dp[sign_mask_all]) == np.sign(dr[sign_mask_all])).mean()) if sign_mask_all.any() else float("nan")
        k = min(args.sign_top_k, dr.size)
        top_idx = np.argsort(np.abs(dr))[-k:] if k > 0 else np.array([], dtype=int)
        sign_match_top = float((np.sign(dp[top_idx]) == np.sign(dr[top_idx])).mean()) if top_idx.size else float("nan")
        if args.sign_real_threshold > 0:
            sign_mask_thr = np.abs(dr) >= args.sign_real_threshold
            sign_match_thr = float((np.sign(dp[sign_mask_thr]) == np.sign(dr[sign_mask_thr])).mean()) if sign_mask_thr.any() else float("nan")
            n_sign_thr = int(sign_mask_thr.sum())
        else:
            sign_match_thr = float("nan")
            n_sign_thr = 0
        row = {k: rec[k] for k in ["group_key"] + group_cols if k in rec}
        row.update({
            "n_pred": int(rec["n_pred"]), "n_real": int(rec["n_real"]),
            "n_pred_used": n_pred_used, "n_real_used": n_real_used,
            "n_pred_control_used": n_pred_ctrl, "n_real_control_used": n_real_ctrl,
            "pearson_delta": safe_corr(pearsonr, dp, dr),
            "spearman_delta": safe_corr(spearmanr, dp, dr),
            "delta_cosine_similarity": cosine(dp, dr),
            "delta_norm_pred": norm_p,
            "delta_norm_real": norm_r,
            "delta_norm_ratio": float(norm_p / norm_r) if norm_r > 0 else float("nan"),
            "log2_delta_norm_ratio": float(np.log2((norm_p + args.norm_eps) / (norm_r + args.norm_eps))),
            "norm_ratio_valid": bool(norm_r >= args.min_real_delta_norm),
            "delta_slope_origin": slope_origin,
            "delta_slope": slope,
            "delta_intercept": intercept,
            "delta_r2": r2,
            "sign_match_rate": sign_match_all,
            "sign_match_real_topK": sign_match_top,
            "sign_match_real_topK_k": int(k),
            "sign_match_real_threshold": sign_match_thr,
            "sign_match_real_threshold_n": n_sign_thr,
            "mse_delta": float(np.mean((dp - dr) ** 2)),
            "mae_delta": float(np.mean(np.abs(dp - dr))),
            "mean_abs_delta_pred": float(np.mean(np.abs(dp))),
            "mean_abs_delta_real": float(np.mean(np.abs(dr))),
        })
        rows.append(row)
        if i % 20 == 0 or i == len(group_counts):
            log(f"Processed {i}/{len(group_counts)} groups")

    pred.file.close(); real.file.close()
    df = pd.DataFrame(rows)
    df.to_csv(outdir / "cell_eval_plus_delta_metrics.csv", index=False)
    metric_cols = [c for c in df.columns if c not in set(["group_key"] + group_cols) and pd.api.types.is_numeric_dtype(df[c])]
    summary = {
        "adata_pred": args.adata_pred,
        "adata_real": args.adata_real,
        "outdir": str(outdir),
        "group_cols": group_cols,
        "control_group_cols": control_group_cols,
        "pert_col": args.pert_col,
        "control_pert": args.control_pert,
        "control_reference": args.control_reference,
        **gene_info,
        "n_groups": int(len(df)),
        "parameters": vars(args),
        "metric_means": {c: float(df[c].mean()) for c in metric_cols if c in df},
        "metric_medians": {c: float(df[c].median()) for c in metric_cols if c in df},
    }
    with open(outdir / "cell_eval_plus_delta_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    log(f"Wrote {outdir / 'cell_eval_plus_delta_metrics.csv'}")


if __name__ == "__main__":
    main()
