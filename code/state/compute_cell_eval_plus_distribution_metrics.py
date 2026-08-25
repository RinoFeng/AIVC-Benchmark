#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time
from pathlib import Path
from typing import Iterable

os.environ.setdefault("MPLCONFIGDIR", "/data/zyfeng/State/tmp/matplotlib_cache")
os.environ.setdefault("NUMBA_CACHE_DIR", "/data/zyfeng/State/tmp/numba_cache")
os.environ.setdefault("TMPDIR", "/data/zyfeng/State/tmp")
for _p in (os.environ["MPLCONFIGDIR"], os.environ["NUMBA_CACHE_DIR"], os.environ["TMPDIR"]):
    Path(_p).mkdir(parents=True, exist_ok=True)

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import joblib
from scipy import sparse
from scipy.spatial.distance import jensenshannon
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import pairwise_distances
from sklearn.neighbors import NearestNeighbors


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Compute Cell-Eval+ distribution-level metrics on fixed evaluation PCA space."
    )
    p.add_argument("--adata-pred", required=True, help="Predicted AnnData h5ad")
    p.add_argument("--adata-real", required=True, help="Real AnnData h5ad")
    p.add_argument("--outdir", required=True)
    p.add_argument("--pert-col", default="cytokine")
    p.add_argument("--control-pert", default="PBS")
    p.add_argument(
        "--group-cols",
        default="cytokine",
        help="Comma-separated obs columns defining evaluation groups. Default: cytokine. Use cytokine,cell_type for per-celltype metrics.",
    )
    p.add_argument("--control-group-cols", default="", help="Columns used to match controls for relative gain. Default: group-cols without pert-col.")
    p.add_argument("--skip-control", action=argparse.BooleanOptionalAction, default=True)
    p.add_argument("--gene-list", default="", help="Optional newline-delimited common evaluation gene list.")
    p.add_argument("--var-gene-list", default="", help="Optional full var-position gene list for h5ad files whose var_names are column indices.")
    p.add_argument("--n-pcs", type=int, default=50)
    p.add_argument("--max-pca-fit-cells", type=int, default=50000)
    p.add_argument("--pca-model-in", default="", help="Load frozen PCA model from joblib instead of fitting.")
    p.add_argument("--pca-model-out", default="", help="Save fitted PCA model and metadata to joblib.")
    p.add_argument("--mmd-gamma", type=float, default=0.0, help="Fixed RBF gamma. 0 means estimate once from PCA reference or first valid group.")
    p.add_argument("--mmd-gamma-out", default="", help="Optional JSON path to write the gamma used.")
    p.add_argument("--max-cells-per-group", type=int, default=1000)
    p.add_argument("--min-cells-per-group", type=int, default=50)
    p.add_argument("--preload-x-in-memory", action="store_true", help="Load pred/real X into RAM once before group calculations. Faster for large dense uncompressed h5ad on enough memory.")
    p.add_argument("--mmd-subsample", type=int, default=1000)
    p.add_argument("--nn-k", type=int, default=15)
    p.add_argument("--n-sliced-projections", type=int, default=128)
    p.add_argument("--n-clusters", type=int, default=10)
    p.add_argument("--max-groups", type=int, default=0, help="Debug cap; 0 means all groups")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument(
        "--pca-reference",
        default="real_control",
        choices=["real_control", "real_all", "real_pred_control"],
        help="Cells used to fit fixed evaluation PCA.",
    )
    return p.parse_args()


def obs_key_df(obs: pd.DataFrame, cols: list[str]) -> pd.Series:
    if len(cols) == 1:
        return obs[cols[0]].astype(str)
    return obs[cols].astype(str).agg("|".join, axis=1)


def to_dense_float32(x) -> np.ndarray:
    if sparse.issparse(x):
        x = x.toarray()
    arr = np.asarray(x, dtype=np.float32)
    if arr.ndim == 1:
        arr = arr.reshape(1, -1)
    return arr


def sample_indices(indices: np.ndarray, max_n: int, rng: np.random.Generator) -> np.ndarray:
    indices = np.asarray(indices, dtype=np.int64)
    if max_n > 0 and indices.size > max_n:
        indices = rng.choice(indices, size=max_n, replace=False)
    # h5py fancy indexing is much faster and safer when sorted.
    return np.sort(indices)


def load_rows(a: ad.AnnData | np.ndarray, indices: np.ndarray) -> np.ndarray:
    if isinstance(a, np.ndarray):
        return np.asarray(a[indices, :], dtype=np.float32)
    return to_dense_float32(a.X[indices, :])


def preload_x(a: ad.AnnData, label: str) -> np.ndarray:
    log(f"Preloading {label}.X into memory shape={a.shape}")
    t0 = time.time()
    x = to_dense_float32(a.X[:, :])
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
        raise ValueError("Pred/real gene positions differ for --gene-list; align h5ad var order first.")
    joined = "\n".join(keep).encode()
    return idx_pred, {
        "evaluation_gene_space": "gene_list",
        "gene_list_path": str(Path(path).resolve()),
        "n_requested_genes": int(len(genes)),
        "n_eval_genes": int(len(keep)),
        "gene_list_hash": hashlib.sha256(joined).hexdigest()[:16],
    }


def fit_eval_pca(
    pred: ad.AnnData,
    real: ad.AnnData,
    pert_col: str,
    control_pert: str,
    n_pcs: int,
    max_fit_cells: int,
    reference: str,
    rng: np.random.Generator,
) -> tuple[PCA, dict, np.ndarray | None]:
    real_obs = real.obs
    pred_obs = pred.obs
    ref_blocks = []
    ref_info = {"reference": reference, "n_real_control": 0, "n_pred_control": 0, "n_fit_cells": 0}

    if reference in {"real_control", "real_pred_control"}:
        real_ctrl = np.where(real_obs[pert_col].astype(str).to_numpy() == control_pert)[0]
        ref_info["n_real_control"] = int(real_ctrl.size)
        if real_ctrl.size:
            idx = sample_indices(real_ctrl, max_fit_cells, rng)
            ref_blocks.append(load_rows(real, idx))

    if reference == "real_pred_control":
        pred_ctrl = np.where(pred_obs[pert_col].astype(str).to_numpy() == control_pert)[0]
        ref_info["n_pred_control"] = int(pred_ctrl.size)
        if pred_ctrl.size:
            idx = sample_indices(pred_ctrl, max_fit_cells, rng)
            ref_blocks.append(load_rows(pred, idx))

    if reference == "real_all" or not ref_blocks:
        if not ref_blocks:
            log("No control reference cells found; falling back to sampled real_all for PCA fit.")
            ref_info["reference_fallback"] = "real_all"
        all_idx = sample_indices(np.arange(real.n_obs), max_fit_cells, rng)
        ref_blocks = [load_rows(real, all_idx)]

    x_ref = np.vstack(ref_blocks)
    if max_fit_cells > 0 and x_ref.shape[0] > max_fit_cells:
        keep = rng.choice(np.arange(x_ref.shape[0]), size=max_fit_cells, replace=False)
        x_ref = x_ref[np.sort(keep)]
    ref_info["n_fit_cells"] = int(x_ref.shape[0])
    ref_info["n_vars"] = int(x_ref.shape[1])
    ref_info["n_pcs"] = int(min(n_pcs, x_ref.shape[1], x_ref.shape[0] - 1))

    log(f"Fitting PCA on reference matrix shape={x_ref.shape}, n_pcs={ref_info['n_pcs']}")
    pca = PCA(n_components=ref_info["n_pcs"], svd_solver="randomized", random_state=int(rng.integers(0, 2**31 - 1)))
    pca.fit(x_ref)
    ref_info["explained_variance_ratio_sum"] = float(np.sum(pca.explained_variance_ratio_))
    x_ref_pca = pca.transform(x_ref).astype(np.float32)
    return pca, ref_info, x_ref_pca


def energy_distance_multivariate(x: np.ndarray, y: np.ndarray) -> float:
    dxy = pairwise_distances(x, y, metric="euclidean", n_jobs=1).mean()
    dxx = pairwise_distances(x, x, metric="euclidean", n_jobs=1).mean()
    dyy = pairwise_distances(y, y, metric="euclidean", n_jobs=1).mean()
    return float(2.0 * dxy - dxx - dyy)


def median_heuristic_gamma(z: np.ndarray, rng: np.random.Generator, max_points: int = 1000) -> float:
    if z.shape[0] > max_points:
        idx = rng.choice(z.shape[0], size=max_points, replace=False)
        z = z[idx]
    d2 = pairwise_distances(z, z, metric="sqeuclidean", n_jobs=1)
    vals = d2[np.triu_indices_from(d2, k=1)]
    vals = vals[vals > 0]
    if vals.size == 0:
        return 1.0
    med = float(np.median(vals))
    return 1.0 / (2.0 * med + 1e-12)


def rbf_mmd2(x: np.ndarray, y: np.ndarray, gamma: float) -> float:
    kxx = np.exp(-gamma * pairwise_distances(x, x, metric="sqeuclidean", n_jobs=1))
    kyy = np.exp(-gamma * pairwise_distances(y, y, metric="sqeuclidean", n_jobs=1))
    kxy = np.exp(-gamma * pairwise_distances(x, y, metric="sqeuclidean", n_jobs=1))
    return float(kxx.mean() + kyy.mean() - 2.0 * kxy.mean())


def distribution_metric_block(x: np.ndarray, y: np.ndarray, gamma: float, args: argparse.Namespace, rng: np.random.Generator, prefix: str = "") -> dict:
    out = {
        f"{prefix}energy_distance_pca": energy_distance_multivariate(x, y),
        f"{prefix}mmd_rbf_pca": rbf_mmd2(x, y, gamma),
        f"{prefix}sliced_wasserstein_pca": sliced_wasserstein(x, y, args.n_sliced_projections, rng),
        f"{prefix}covariance_corr_pca": covariance_correlation(x, y),
        f"{prefix}nn_mixing_fraction": nn_mixing(x, y, args.nn_k),
    }
    return out


def pc_variance_metrics(x: np.ndarray, y: np.ndarray) -> dict:
    if x.shape[0] < 2 or y.shape[0] < 2:
        return {"pc_variance_corr": float("nan"), "pc_variance_relative_l1": float("nan"), "pc_variance_relative_l2": float("nan")}
    vx = np.var(x, axis=0, ddof=1)
    vy = np.var(y, axis=0, ddof=1)
    if np.std(vx) == 0 or np.std(vy) == 0:
        corr = float("nan")
    else:
        corr = float(np.corrcoef(vx, vy)[0, 1])
    denom_l1 = float(np.sum(np.abs(vy))) + 1e-12
    denom_l2 = float(np.linalg.norm(vy)) + 1e-12
    return {
        "pc_variance_corr": corr,
        "pc_variance_relative_l1": float(np.sum(np.abs(vx - vy)) / denom_l1),
        "pc_variance_relative_l2": float(np.linalg.norm(vx - vy) / denom_l2),
    }


def sliced_wasserstein(x: np.ndarray, y: np.ndarray, n_proj: int, rng: np.random.Generator) -> float:
    d = x.shape[1]
    dirs = rng.normal(size=(n_proj, d)).astype(np.float32)
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True) + 1e-12
    xp = x @ dirs.T
    yp = y @ dirs.T
    xp.sort(axis=0)
    yp.sort(axis=0)
    n = min(xp.shape[0], yp.shape[0])
    if xp.shape[0] != yp.shape[0]:
        xp = xp[np.linspace(0, xp.shape[0] - 1, n).astype(int)]
        yp = yp[np.linspace(0, yp.shape[0] - 1, n).astype(int)]
    return float(np.mean(np.abs(xp - yp)))


def covariance_correlation(x: np.ndarray, y: np.ndarray) -> float:
    if x.shape[0] < 3 or y.shape[0] < 3:
        return float("nan")
    cx = np.cov(x, rowvar=False)
    cy = np.cov(y, rowvar=False)
    iu = np.triu_indices(cx.shape[0], k=1)
    vx = cx[iu]
    vy = cy[iu]
    if np.std(vx) == 0 or np.std(vy) == 0:
        return float("nan")
    return float(np.corrcoef(vx, vy)[0, 1])


def nn_mixing(x: np.ndarray, y: np.ndarray, k: int) -> float:
    z = np.vstack([x, y])
    labels = np.array([0] * x.shape[0] + [1] * y.shape[0])
    k_eff = min(k + 1, z.shape[0])
    nn = NearestNeighbors(n_neighbors=k_eff, metric="euclidean")
    nn.fit(z)
    neigh = nn.kneighbors(z, return_distance=False)
    neigh = neigh[:, 1:] if k_eff > 1 else neigh[:, :0]
    if neigh.shape[1] == 0:
        return float("nan")
    other = labels[neigh] != labels[:, None]
    return float(other.mean())


def cluster_shift_metrics(x: np.ndarray, y: np.ndarray, n_clusters: int, rng: np.random.Generator) -> tuple[float, float]:
    z = np.vstack([x, y])
    n_clusters = min(n_clusters, max(2, z.shape[0] // 20), z.shape[0])
    if n_clusters < 2:
        return float("nan"), float("nan")
    km = KMeans(n_clusters=n_clusters, n_init=10, random_state=int(rng.integers(0, 2**31 - 1)))
    lab = km.fit_predict(z)
    lab_x = lab[: x.shape[0]]
    lab_y = lab[x.shape[0] :]
    px = np.bincount(lab_x, minlength=n_clusters).astype(float)
    py = np.bincount(lab_y, minlength=n_clusters).astype(float)
    px /= px.sum()
    py /= py.sum()
    l1 = float(np.abs(px - py).sum())
    js = float(jensenshannon(px, py, base=2.0) ** 2)
    return l1, js


def group_table(pred: ad.AnnData, real: ad.AnnData, group_cols: list[str], pert_col: str, control_pert: str, skip_control: bool) -> pd.DataFrame:
    pred_keys = obs_key_df(pred.obs, group_cols)
    real_keys = obs_key_df(real.obs, group_cols)
    pred_counts = pred_keys.value_counts().rename("n_pred")
    real_counts = real_keys.value_counts().rename("n_real")
    tbl = pd.concat([pred_counts, real_counts], axis=1).fillna(0).astype(int).reset_index(names="group_key")
    for i, col in enumerate(group_cols):
        tbl[col] = tbl["group_key"].str.split("|", regex=False).str[i]
    if skip_control and pert_col in group_cols:
        tbl = tbl[tbl[pert_col].astype(str) != control_pert].copy()
    return tbl.sort_values(group_cols).reset_index(drop=True)


def relative_gain(model_dist: float, ctrl_dist: float) -> float:
    if not np.isfinite(model_dist) or not np.isfinite(ctrl_dist) or ctrl_dist <= 0:
        return float("nan")
    return float(1.0 - model_dist / ctrl_dist)


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    group_cols = [x.strip() for x in args.group_cols.split(",") if x.strip()]
    if args.control_group_cols.strip():
        control_group_cols = [x.strip() for x in args.control_group_cols.split(",") if x.strip()]
    else:
        control_group_cols = [c for c in group_cols if c != args.pert_col]

    log(f"Reading pred backed: {args.adata_pred}")
    pred = ad.read_h5ad(args.adata_pred, backed="r")
    log(f"Reading real backed: {args.adata_real}")
    real = ad.read_h5ad(args.adata_real, backed="r")
    if pred.shape != real.shape:
        raise ValueError(f"pred/real shape mismatch: {pred.shape} vs {real.shape}")
    for col in set(group_cols + control_group_cols + [args.pert_col]):
        if col not in pred.obs or col not in real.obs:
            raise KeyError(f"Missing obs column {col!r} in pred or real")
    gene_idx, gene_info = load_gene_list(args.gene_list, pred, real, args.var_gene_list)
    if gene_idx is not None:
        pred = pred[:, gene_idx]
        real = real[:, gene_idx]
    log(f"Evaluation gene space: {gene_info}")

    pred_x = real_x = None
    if args.preload_x_in_memory:
        pred_x = preload_x(pred, "pred")
        real_x = preload_x(real, "real")
    pred_source = pred_x if pred_x is not None else pred
    real_source = real_x if real_x is not None else real

    x_ref_pca = None
    if args.pca_model_in:
        log(f"Loading frozen PCA model: {args.pca_model_in}")
        pca_payload = joblib.load(args.pca_model_in)
        pca = pca_payload["pca"] if isinstance(pca_payload, dict) and "pca" in pca_payload else pca_payload
        pca_info = pca_payload.get("pca_info", {}) if isinstance(pca_payload, dict) else {}
        pca_info["loaded_from"] = str(Path(args.pca_model_in).resolve())
    else:
        pca, pca_info, x_ref_pca = fit_eval_pca(
            pred=pred,
            real=real,
            pert_col=args.pert_col,
            control_pert=args.control_pert,
            n_pcs=args.n_pcs,
            max_fit_cells=args.max_pca_fit_cells,
            reference=args.pca_reference,
            rng=rng,
        )
        if args.pca_model_out:
            Path(args.pca_model_out).parent.mkdir(parents=True, exist_ok=True)
            joblib.dump({"pca": pca, "pca_info": pca_info, "gene_info": gene_info}, args.pca_model_out)
            pca_info["saved_to"] = str(Path(args.pca_model_out).resolve())

    if args.mmd_gamma > 0:
        mmd_gamma = float(args.mmd_gamma)
        mmd_gamma_source = "user"
    elif x_ref_pca is not None:
        mmd_gamma = median_heuristic_gamma(x_ref_pca, rng)
        mmd_gamma_source = "pca_reference_median_heuristic"
    else:
        mmd_gamma = float("nan")
        mmd_gamma_source = "first_valid_group_fallback"

    tbl = group_table(pred, real, group_cols, args.pert_col, args.control_pert, args.skip_control)
    tbl.to_csv(outdir / "cell_eval_plus_group_counts.csv", index=False)
    if args.max_groups and args.max_groups > 0:
        tbl = tbl.head(args.max_groups).copy()
    log(f"Computing metrics for {len(tbl)} groups")

    pred_key_series = obs_key_df(pred.obs, group_cols).to_numpy()
    real_key_series = obs_key_df(real.obs, group_cols).to_numpy()
    real_ctrl_key_series = obs_key_df(real.obs, control_group_cols).to_numpy() if control_group_cols else np.array(["__all__"] * real.n_obs)
    real_pert_vals = real.obs[args.pert_col].astype(str).to_numpy()
    rows = []
    for gi, rec in enumerate(tbl.to_dict("records"), start=1):
        key = rec["group_key"]
        n_pred = int(rec["n_pred"])
        n_real = int(rec["n_real"])
        row = {k: rec[k] for k in ["group_key"] + group_cols + ["n_pred", "n_real"] if k in rec}
        if n_pred < args.min_cells_per_group or n_real < args.min_cells_per_group:
            row.update({"status": "skipped_low_cells"})
            rows.append(row)
            continue

        n_sample = min(args.max_cells_per_group, n_pred, n_real)
        pred_idx_all = np.where(pred_key_series == key)[0]
        real_idx_all = np.where(real_key_series == key)[0]
        pred_idx = sample_indices(pred_idx_all, n_sample, rng)
        real_idx = sample_indices(real_idx_all, n_sample, rng)
        xp = pca.transform(load_rows(pred_source, pred_idx)).astype(np.float32)
        xr = pca.transform(load_rows(real_source, real_idx)).astype(np.float32)

        # Balance and optionally cap pairwise-heavy metrics.
        if args.mmd_subsample > 0 and xp.shape[0] > args.mmd_subsample:
            keep = rng.choice(xp.shape[0], size=args.mmd_subsample, replace=False)
            xp_m = xp[keep]
            xr_m = xr[keep]
        else:
            xp_m, xr_m = xp, xr
        if not np.isfinite(mmd_gamma):
            mmd_gamma = median_heuristic_gamma(np.vstack([xp_m, xr_m]), rng)
            mmd_gamma_source = "first_valid_group_median_heuristic"

        row.update({"status": "ok", "n_used_each": int(n_sample)})
        row.update(distribution_metric_block(xp_m, xr_m, mmd_gamma, args, rng))
        row.update(pc_variance_metrics(xp, xr))
        # Relative gain versus matched real controls: 1 is perfect, 0 equals no-change control, <0 worse than control.
        ctrl_key = "|".join(str(rec[c]) for c in control_group_cols) if control_group_cols else "__all__"
        ctrl_idx_all = np.where((real_ctrl_key_series == ctrl_key) & (real_pert_vals == args.control_pert))[0]
        if ctrl_idx_all.size >= args.min_cells_per_group:
            ctrl_n = min(args.max_cells_per_group, ctrl_idx_all.size, n_real)
            ctrl_idx = sample_indices(ctrl_idx_all, ctrl_n, rng)
            real_for_ctrl_idx = sample_indices(real_idx_all, ctrl_n, rng)
            xc = pca.transform(load_rows(real_source, ctrl_idx)).astype(np.float32)
            xr_ctrl = pca.transform(load_rows(real_source, real_for_ctrl_idx)).astype(np.float32)
            if args.mmd_subsample > 0 and xc.shape[0] > args.mmd_subsample:
                keep = rng.choice(xc.shape[0], size=args.mmd_subsample, replace=False)
                xc_m = xc[keep]
                xr_ctrl_m = xr_ctrl[keep]
            else:
                xc_m, xr_ctrl_m = xc, xr_ctrl
            ctrl_metrics = distribution_metric_block(xc_m, xr_ctrl_m, mmd_gamma, args, rng, prefix="control_vs_real_")
            row.update(ctrl_metrics)
            for metric in ["energy_distance_pca", "mmd_rbf_pca", "sliced_wasserstein_pca"]:
                row[f"{metric}_relative_gain_vs_control"] = relative_gain(row[metric], row[f"control_vs_real_{metric}"])
            row["n_control_used"] = int(ctrl_n)
        else:
            row["n_control_used"] = int(ctrl_idx_all.size)
            for metric in ["energy_distance_pca", "mmd_rbf_pca", "sliced_wasserstein_pca"]:
                row[f"{metric}_relative_gain_vs_control"] = float("nan")
        c_l1, c_js = cluster_shift_metrics(xp_m, xr_m, args.n_clusters, rng)
        row["cluster_abundance_l1"] = c_l1
        row["cluster_abundance_js"] = c_js
        rows.append(row)
        if gi % 10 == 0 or gi == len(tbl):
            log(f"Processed {gi}/{len(tbl)} groups")

    pred.file.close()
    real.file.close()

    df = pd.DataFrame(rows)
    df.to_csv(outdir / "cell_eval_plus_distribution_metrics.csv", index=False)

    ok = df[df["status"] == "ok"].copy() if "status" in df else df.copy()
    summary = {
        "adata_pred": args.adata_pred,
        "adata_real": args.adata_real,
        "outdir": str(outdir),
        "group_cols": group_cols,
        "control_group_cols": control_group_cols,
        "pert_col": args.pert_col,
        "control_pert": args.control_pert,
        **gene_info,
        "n_groups_total": int(len(df)),
        "n_groups_ok": int(len(ok)),
        "pca": pca_info,
        "mmd_gamma": float(mmd_gamma),
        "mmd_gamma_source": mmd_gamma_source,
        "sliced_wasserstein_n_projections": int(args.n_sliced_projections),
        "projection_seed": int(args.seed),
        "cluster_abundance_note": "diagnostic only; KMeans is fit per evaluated group unless a frozen cluster mapper is implemented",
        "parameters": vars(args),
    }
    if args.mmd_gamma_out:
        Path(args.mmd_gamma_out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.mmd_gamma_out).write_text(json.dumps({"mmd_gamma": float(mmd_gamma), "source": mmd_gamma_source}, indent=2))
    metric_cols = [
        "energy_distance_pca",
        "mmd_rbf_pca",
        "sliced_wasserstein_pca",
        "energy_distance_pca_relative_gain_vs_control",
        "mmd_rbf_pca_relative_gain_vs_control",
        "sliced_wasserstein_pca_relative_gain_vs_control",
        "covariance_corr_pca",
        "pc_variance_corr",
        "pc_variance_relative_l1",
        "pc_variance_relative_l2",
        "nn_mixing_fraction",
        "cluster_abundance_l1",
        "cluster_abundance_js",
    ]
    if not ok.empty:
        summary["metric_means"] = {c: float(ok[c].mean()) for c in metric_cols if c in ok}
        summary["metric_medians"] = {c: float(ok[c].median()) for c in metric_cols if c in ok}
    with open(outdir / "cell_eval_plus_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    if not ok.empty:
        # Summary bar plot.
        plot_metrics = [c for c in metric_cols if c in ok]
        means = ok[plot_metrics].mean().sort_index()
        fig, ax = plt.subplots(figsize=(10, 4.5))
        ax.bar(means.index, means.values, color="#476f95")
        ax.set_title("Cell-Eval+ distribution metrics: mean across groups")
        ax.tick_params(axis="x", rotation=35, labelsize=8)
        ax.grid(axis="y", alpha=0.25)
        fig.tight_layout()
        fig.savefig(outdir / "cell_eval_plus_metric_means.png", dpi=220)
        plt.close(fig)

        # Per perturbation metric grid when cytokine is available.
        xcol = args.pert_col if args.pert_col in ok.columns else "group_key"
        top = ok.sort_values("energy_distance_pca", ascending=False).head(30)
        fig, axes = plt.subplots(2, 2, figsize=(14, 8))
        for ax, metric in zip(
            axes.ravel(),
            ["energy_distance_pca", "mmd_rbf_pca", "sliced_wasserstein_pca", "covariance_corr_pca"],
        ):
            if metric not in top:
                ax.axis("off")
                continue
            ax.bar(top[xcol].astype(str), top[metric], color="#9b5a2e")
            ax.set_title(metric)
            ax.tick_params(axis="x", rotation=80, labelsize=7)
            ax.grid(axis="y", alpha=0.25)
        fig.suptitle("Top groups by energy distance", y=1.02)
        fig.tight_layout()
        fig.savefig(outdir / "cell_eval_plus_top_groups.png", dpi=220, bbox_inches="tight")
        plt.close(fig)

    log(f"Wrote metrics: {outdir / 'cell_eval_plus_distribution_metrics.csv'}")
    log(f"Wrote summary: {outdir / 'cell_eval_plus_summary.json'}")


if __name__ == "__main__":
    main()
