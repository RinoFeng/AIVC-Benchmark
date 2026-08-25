#!/usr/bin/env python3
"""
Build State-style official mean baselines from an h5ad + split manifest.

Baselines implemented to match the State repository models:

1. context_mean
   - For each context, average visible non-control perturbed cells.
   - If a context has no visible perturbed cells, fall back to visible control mean.
   - Control eval cells are copied from real expression.

2. perturbation_mean
   - For each visible context c, compute control mean mu_ctrl[c].
   - For each visible (context c, perturbation p), compute delta[c,p] = mean(c,p) - mu_ctrl[c].
   - For each perturbation p, average delta[c,p] across contexts with equal context weight.
   - For each eval cell, prediction = matched target-context control cell + mean_delta[p].
   - Control eval cells are copied from real expression.

This differs from the older /data/zyfeng/State/Script/compute_mean_baselines.py,
which used direct perturbation means for perturbation_mean.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp


def effective_cpu_count() -> int:
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 1


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute State official mean baselines and write adata_pred/adata_real.")
    p.add_argument("--adata-path", required=True)
    p.add_argument("--manifest-path", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--baseline", default="all", choices=["all", "context_mean", "perturbation_mean"])
    p.add_argument("--feature-space", default="all", choices=["all", "highly_variable"])
    p.add_argument("--matrix-key", default="X", choices=["X"])
    p.add_argument("--chunk-size", type=int, default=32768)
    p.add_argument("--max-eval-cells-per-combo", type=int, default=0)
    p.add_argument("--subsample-seed", type=int, default=42)
    p.add_argument("--clip-min", type=float, default=0.0)
    p.add_argument("--clip-max", type=float, default=14.0)
    p.add_argument("--num-threads", type=int, default=min(16, effective_cpu_count()))
    p.add_argument(
        "--high-memory",
        action="store_true",
        help="Load the full expression matrix into RAM once. Faster for dense 2000-HVG h5ad files, but needs large RAM.",
    )
    p.add_argument(
        "--high-memory-load-chunk-size",
        type=int,
        default=131072,
        help="Rows per chunk when materializing backed matrices into RAM.",
    )
    return p.parse_args()


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def load_manifest(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text())


def read_h5_string_array(ds) -> np.ndarray:
    """Read an AnnData string-array dataset as a 1D numpy object array of str."""
    try:
        return np.asarray(ds.asstr()[:], dtype=object)
    except Exception:
        values = np.asarray(ds[:], dtype=object)
        return np.asarray(
            [v.decode("utf-8") if isinstance(v, (bytes, bytearray)) else str(v) for v in values],
            dtype=object,
        )


def read_h5_obs_column(obs_group, col: str):
    obj = obs_group[col]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        categories = read_h5_string_array(obj["categories"])
        codes = np.asarray(obj["codes"][:], dtype=np.int64)
        return pd.Categorical.from_codes(codes, categories=list(categories))
    if isinstance(obj, h5py.Dataset) and obj.dtype.kind in {"O", "S", "U"}:
        return read_h5_string_array(obj)
    return np.asarray(obj[:])


def read_h5_var_dataframe(var_group) -> pd.DataFrame:
    index_name = var_group.attrs.get("_index", "_index")
    index_name = index_name.decode("utf-8") if isinstance(index_name, bytes) else str(index_name)
    if index_name in var_group:
        index = read_h5_string_array(var_group[index_name])
    else:
        n_vars = next(iter(var_group.values())).shape[0]
        index = np.asarray([str(i) for i in range(n_vars)], dtype=object)

    data = {}
    column_order = var_group.attrs.get("column-order", [])
    for col in list(column_order):
        col = col.decode("utf-8") if isinstance(col, bytes) else str(col)
        if col == index_name or col not in var_group:
            continue
        obj = var_group[col]
        if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
            data[col] = read_h5_obs_column(var_group, col)
        elif isinstance(obj, h5py.Dataset) and obj.dtype.kind in {"O", "S", "U"}:
            data[col] = read_h5_string_array(obj)
        else:
            data[col] = np.asarray(obj[:])
    return pd.DataFrame(data, index=pd.Index(index, name=index_name))


def load_high_memory_h5ad_fast(args: argparse.Namespace, manifest: dict[str, Any]):
    """Fast path for dense 2000-HVG h5ad files.

    Avoids ``anndata.read_h5ad(backed='r')`` because constructing the backed
    AnnData object still reads/decodes all obs metadata for this 9.7M-cell file.
    """
    if args.feature_space != "all":
        raise ValueError("fast high-memory path currently supports --feature-space all only")

    context_col = manifest["columns"]["context_col"]
    pert_col = manifest["columns"]["pert_col"]
    batch_col = manifest["columns"].get("batch_col")
    keep_cols = [context_col, pert_col] + ([batch_col] if batch_col else [])

    log(f"[open-fast] opening h5ad with h5py: {args.adata_path}")
    h5_file = h5py.File(args.adata_path, "r")
    try:
        matrix_ds = h5_file["X"]
        n_obs, n_vars = map(int, matrix_ds.shape)
        log(
            "[open-fast] X "
            f"shape=({n_obs:,}, {n_vars:,}) dtype={matrix_ds.dtype} "
            f"chunks={matrix_ds.chunks} compression={matrix_ds.compression}"
        )
        if matrix_ds.dtype != np.float32:
            log(f"[open-fast] warning: X dtype is {matrix_ds.dtype}, output RAM copy will be float32")

        log(f"[open-fast] reading obs columns only: {keep_cols}")
        obs_data = {}
        for col in keep_cols:
            t0 = time.time()
            obs_data[col] = read_h5_obs_column(h5_file["obs"], col)
            log(f"[open-fast] read obs[{col}] elapsed_sec={time.time() - t0:.1f}")
        obs_df = pd.DataFrame(obs_data)
        obs_df["obs_id"] = np.arange(n_obs, dtype=np.int64)
        obs_df["row_idx"] = np.arange(n_obs, dtype=np.int64)
        obs_df["split"] = assign_zeroshot_splits(obs_df, manifest)

        log("[open-fast] reading var dataframe")
        var = read_h5_var_dataframe(h5_file["var"])

        matrix = materialize_matrix_to_memory(matrix_ds, n_obs, n_vars, args.high_memory_load_chunk_size)
    except Exception:
        h5_file.close()
        raise

    h5_file.close()
    return matrix, var, n_obs, n_vars, "X -> RAM ndarray (h5py-fast)", obs_df


def normalize_protocol_splits(manifest: dict[str, Any]) -> tuple[list[str], list[str], list[str]]:
    protocol = str(manifest.get("protocol", ""))
    splits = manifest.get("splits", {})
    if protocol in {"zeroshot", "zeroshot_control_visible_multi_context"}:
        if "zeroshot_contexts" in splits:
            z = splits["zeroshot_contexts"]
            return list(splits.get("train_contexts", [])), list(z.get("val", [])), list(z.get("test", []))
        return list(splits.get("train_contexts", [])), list(splits.get("val_contexts", [])), list(splits.get("test_contexts", []))
    raise ValueError(f"Only zeroshot-like manifests are supported here, got protocol={protocol!r}")


def assign_zeroshot_splits(obs: pd.DataFrame, manifest: dict[str, Any]) -> np.ndarray:
    context_col = manifest["columns"]["context_col"]
    pert_col = manifest["columns"]["pert_col"]
    control_pert = str(manifest["columns"].get("control_pert", "PBS"))
    _, val_contexts, test_contexts = normalize_protocol_splits(manifest)
    heldout = set(map(str, val_contexts + test_contexts))

    context = obs[context_col].astype(str)
    perturb = obs[pert_col].astype(str)
    split = np.full(obs.shape[0], "train", dtype=object)
    heldout_mask = context.isin(heldout)
    split[heldout_mask & (perturb == control_pert)] = "control"
    split[heldout_mask & (perturb != control_pert)] = "test"
    split[context.isin(set(map(str, val_contexts))) & (perturb != control_pert)] = "val"
    return split


def prepare_feature_matrix(adata_path: str, adata: ad.AnnData, feature_space: str):
    if feature_space == "all":
        return adata.X, adata.var.copy(), int(adata.n_vars), "X", None

    if "highly_variable" not in adata.var.columns:
        raise ValueError("feature_space=highly_variable requires adata.var['highly_variable']")
    mask = adata.var["highly_variable"].to_numpy().astype(bool)
    if not np.any(mask):
        raise ValueError("No highly_variable genes found")

    h5_file = h5py.File(adata_path, "r")
    if "obsm" in h5_file and "X_hvg" in h5_file["obsm"]:
        matrix = h5_file["obsm"]["X_hvg"]
        var = adata.var.iloc[np.flatnonzero(mask)].copy()
        return matrix, var, int(matrix.shape[1]), "obsm/X_hvg", h5_file
    h5_file.close()
    adata_hvg = adata[:, mask]
    return adata_hvg.X, adata_hvg.var.copy(), int(adata_hvg.n_vars), "X[:, highly_variable]", None


def dense_matrix(x) -> np.ndarray:
    if sp.issparse(x):
        return x.toarray().astype(np.float32, copy=False)
    return np.asarray(x, dtype=np.float32)


def materialize_matrix_to_memory(matrix, n_obs: int, n_vars: int, chunk_size: int) -> np.ndarray:
    """Load backed/dense/sparse matrix to a contiguous float32 RAM array."""
    if isinstance(matrix, np.ndarray) and matrix.dtype == np.float32 and matrix.flags.c_contiguous:
        log("[high-memory] matrix already resident as contiguous float32 ndarray")
        return matrix

    out = np.empty((n_obs, n_vars), dtype=np.float32)
    t0 = time.time()
    for start in range(0, n_obs, chunk_size):
        stop = min(start + chunk_size, n_obs)
        out[start:stop] = dense_matrix(matrix[start:stop])
        done = stop / n_obs * 100.0
        log(f"[high-memory] loaded rows {stop:,}/{n_obs:,} ({done:.1f}%), elapsed_sec={time.time() - t0:.1f}")
    log(f"[high-memory] full matrix resident in RAM shape={out.shape} elapsed_sec={time.time() - t0:.1f}")
    return out


def matrix_for_sorted_indices(matrix, n_obs: int, n_vars: int, row_indices: np.ndarray, chunk_size: int) -> np.ndarray:
    row_indices = np.asarray(row_indices, dtype=np.int64)
    if row_indices.size and np.any(np.diff(row_indices) < 0):
        raise ValueError("row_indices must be sorted")
    if isinstance(matrix, np.ndarray):
        return matrix[row_indices].astype(np.float32, copy=False)
    out = np.empty((row_indices.size, n_vars), dtype=np.float32)
    out_cursor = 0
    cursor = 0
    while cursor < row_indices.size:
        start = int(row_indices[cursor])
        stop = min(start + chunk_size, n_obs)
        end = int(np.searchsorted(row_indices, stop, side="left"))
        local = row_indices[cursor:end] - start
        chunk = dense_matrix(matrix[start:stop])
        n = end - cursor
        out[out_cursor : out_cursor + n] = chunk[local]
        out_cursor += n
        cursor = end
    return out


def matrix_for_any_indices(matrix, n_obs: int, n_vars: int, row_indices: np.ndarray, chunk_size: int) -> np.ndarray:
    row_indices = np.asarray(row_indices, dtype=np.int64)
    if row_indices.size == 0:
        return np.empty((0, n_vars), dtype=np.float32)
    if isinstance(matrix, np.ndarray):
        return matrix[row_indices].astype(np.float32, copy=False)
    order = np.argsort(row_indices, kind="stable")
    sorted_idx = row_indices[order]
    sorted_x = matrix_for_sorted_indices(matrix, n_obs, n_vars, sorted_idx, chunk_size)
    inv = np.empty_like(order)
    inv[order] = np.arange(order.size)
    return sorted_x[inv]


def build_group_sums(matrix, n_obs: int, n_vars: int, df: pd.DataFrame, key_cols: list[str], chunk_size: int):
    if df.empty:
        return {}, {}
    if isinstance(matrix, np.ndarray):
        t0 = time.time()
        sums: dict[Any, np.ndarray] = {}
        counts: dict[Any, int] = {}
        group_key = key_cols[0] if len(key_cols) == 1 else key_cols
        grouped = df[["row_idx"] + key_cols].copy()
        grouped[key_cols] = grouped[key_cols].astype(str)
        for i, (key, group) in enumerate(grouped.groupby(group_key, sort=False, observed=True), start=1):
            if len(key_cols) == 1:
                norm_key = str(key)
            else:
                norm_key = tuple(map(str, key if isinstance(key, tuple) else (key,)))
            rows = group["row_idx"].to_numpy(np.int64)
            sums[norm_key] = matrix[rows].sum(axis=0, dtype=np.float64)
            counts[norm_key] = int(rows.size)
            if i == 1 or i % 50 == 0:
                log(f"[high-memory][group-sums] key_cols={key_cols} groups_done={i} rows_seen={sum(counts.values()):,} elapsed_sec={time.time() - t0:.1f}")
        log(f"[high-memory][group-sums] key_cols={key_cols} groups={len(sums)} rows={sum(counts.values()):,} elapsed_sec={time.time() - t0:.1f}")
        return sums, counts

    work = df[["row_idx"] + key_cols].copy().sort_values("row_idx")
    row_idx = work["row_idx"].to_numpy(np.int64)
    key_frame = work[key_cols].astype(str)
    if len(key_cols) == 1:
        keys = key_frame[key_cols[0]].to_numpy(dtype=object)
    else:
        key_rows = key_frame.to_numpy(dtype=object)
        # Force a 1D object array of tuple keys. np.array(list_of_tuples, dtype=object)
        # can become a 2D object array, which breaks equality checks below.
        keys = np.empty(key_rows.shape[0], dtype=object)
        keys[:] = [tuple(row) for row in key_rows]

    sums: dict[Any, np.ndarray] = {}
    counts: dict[Any, int] = {}
    cursor = 0
    while cursor < row_idx.size:
        start = int(row_idx[cursor])
        stop = min(start + chunk_size, n_obs)
        end = int(np.searchsorted(row_idx, stop, side="left"))
        local_rows = row_idx[cursor:end] - start
        local_keys = keys[cursor:end]
        chunk = dense_matrix(matrix[start:stop])
        vals = chunk[local_rows]
        for key in pd.unique(local_keys):
            if len(key_cols) == 1:
                mask = local_keys == key
            else:
                mask = np.fromiter((local_key == key for local_key in local_keys), dtype=bool, count=local_keys.size)
            if key not in sums:
                sums[key] = np.zeros(n_vars, dtype=np.float64)
                counts[key] = 0
            sums[key] += vals[mask].sum(axis=0, dtype=np.float64)
            counts[key] += int(mask.sum())
        cursor = end
    return sums, counts


def sums_to_means(sums: dict[Any, np.ndarray], counts: dict[Any, int]) -> dict[Any, np.ndarray]:
    return {k: (v / counts[k]).astype(np.float32, copy=False) for k, v in sums.items() if counts.get(k, 0) > 0}


def maybe_subsample_eval(obs_eval: pd.DataFrame, context_col: str, pert_col: str, max_cells: int, seed: int) -> pd.DataFrame:
    if max_cells <= 0 or obs_eval.empty:
        return obs_eval
    rng = np.random.default_rng(seed)
    parts = []
    for _, g in obs_eval.groupby([context_col, pert_col], sort=True, observed=False):
        if g.shape[0] <= max_cells:
            parts.append(g)
        else:
            idx = rng.choice(g.index.to_numpy(), size=max_cells, replace=False)
            parts.append(g.loc[idx])
    return pd.concat(parts).sort_values("row_idx").reset_index(drop=True)


def select_test_eval_df(
    obs_df: pd.DataFrame,
    manifest: dict[str, Any],
    context_col: str,
    pert_col: str,
    args: argparse.Namespace,
) -> pd.DataFrame:
    """Return test perturbation rows plus matching controls for test contexts.

    The split logic labels held-out validation controls as ``control`` too. Passing
    those val-only control contexts to cell-eval creates control-only AnnData
    groups, which makes pdex fail with ``cannot concat empty list``. For final
    test metrics, keep only controls from contexts that also have test
    perturbation rows.
    """
    _, _, test_contexts = normalize_protocol_splits(manifest)
    test_contexts = set(map(str, test_contexts))
    context = obs_df[context_col].astype(str)
    split = obs_df["split"].astype(str)
    if test_contexts:
        eval_mask = (split == "test") | ((split == "control") & context.isin(test_contexts))
    else:
        eval_mask = split.isin(["test", "control"])
    eval_df = maybe_subsample_eval(
        obs_df[eval_mask].copy(),
        context_col,
        pert_col,
        args.max_eval_cells_per_combo,
        args.subsample_seed,
    )
    return eval_df.sort_values("row_idx").reset_index(drop=True)


def clip_values(x: np.ndarray, lo: float, hi: float) -> np.ndarray:
    np.clip(x, lo, hi, out=x)
    return x


def build_context_mean(matrix, n_obs, n_vars, var, obs_df, manifest, outdir, args):
    context_col = manifest["columns"]["context_col"]
    pert_col = manifest["columns"]["pert_col"]
    batch_col = manifest["columns"].get("batch_col")
    control_pert = str(manifest["columns"].get("control_pert", "PBS"))

    visible = obs_df[obs_df["split"].isin(["train", "control"])]
    visible_pert = visible[visible[pert_col].astype(str) != control_pert]
    visible_ctrl = visible[visible[pert_col].astype(str) == control_pert]
    eval_df = select_test_eval_df(obs_df, manifest, context_col, pert_col, args)
    log(f"[context_mean] visible_pert={len(visible_pert):,} visible_ctrl={len(visible_ctrl):,} eval={len(eval_df):,}")

    pert_means = sums_to_means(*build_group_sums(matrix, n_obs, n_vars, visible_pert, [context_col], args.chunk_size))
    ctrl_means = sums_to_means(*build_group_sums(matrix, n_obs, n_vars, visible_ctrl, [context_col], args.chunk_size))
    global_ctrl = np.mean(list(ctrl_means.values()), axis=0).astype(np.float32) if ctrl_means else np.zeros(n_vars, dtype=np.float32)

    real_X = matrix_for_sorted_indices(matrix, n_obs, n_vars, eval_df["row_idx"].to_numpy(np.int64), args.chunk_size)
    pred_X = np.empty_like(real_X)
    contexts = eval_df[context_col].astype(str).to_numpy()
    perts = eval_df[pert_col].astype(str).to_numpy()
    missing = []
    for ctx in pd.unique(contexts):
        mask_ctx = contexts == ctx
        mask_ctrl = mask_ctx & (perts == control_pert)
        pred_X[mask_ctrl] = real_X[mask_ctrl]
        mask_pert = mask_ctx & (perts != control_pert)
        if not mask_pert.any():
            continue
        vec = pert_means.get(ctx)
        if vec is None:
            vec = ctrl_means.get(ctx, global_ctrl)
            missing.append(ctx)
        pred_X[mask_pert] = vec

    write_baseline_adatas(pred_X, real_X, var, eval_df, [context_col, pert_col, batch_col], outdir, args)
    return {
        "baseline": "context_mean",
        "formula": "mean visible non-control perturbed cells per context; fallback to context control mean",
        "n_visible_perturbed": int(len(visible_pert)),
        "n_visible_control": int(len(visible_ctrl)),
        "n_eval_cells_used": int(len(eval_df)),
        "n_context_pert_means": int(len(pert_means)),
        "n_context_control_means": int(len(ctrl_means)),
        "fallback_contexts": sorted(set(missing)),
    }


def build_perturbation_mean(matrix, n_obs, n_vars, var, obs_df, manifest, outdir, args):
    context_col = manifest["columns"]["context_col"]
    pert_col = manifest["columns"]["pert_col"]
    batch_col = manifest["columns"].get("batch_col")
    control_pert = str(manifest["columns"].get("control_pert", "PBS"))

    visible = obs_df[obs_df["split"].isin(["train", "control"])]
    visible_ctrl = visible[visible[pert_col].astype(str) == control_pert]
    visible_pert = visible[visible[pert_col].astype(str) != control_pert]
    eval_df = select_test_eval_df(obs_df, manifest, context_col, pert_col, args)
    log(f"[perturbation_mean] visible_pert={len(visible_pert):,} visible_ctrl={len(visible_ctrl):,} eval={len(eval_df):,}")

    ctrl_means = sums_to_means(*build_group_sums(matrix, n_obs, n_vars, visible_ctrl, [context_col], args.chunk_size))
    pert_means = sums_to_means(*build_group_sums(matrix, n_obs, n_vars, visible_pert, [context_col, pert_col], args.chunk_size))
    deltas_by_pert: dict[str, list[np.ndarray]] = {}
    skipped_pairs = []
    for key, pert_mean in pert_means.items():
        ctx, pert = key
        ctrl_mean = ctrl_means.get(ctx)
        if ctrl_mean is None:
            skipped_pairs.append([ctx, pert])
            continue
        deltas_by_pert.setdefault(pert, []).append(pert_mean - ctrl_mean)
    offsets = {p: np.stack(v).mean(axis=0).astype(np.float32) for p, v in deltas_by_pert.items() if v}
    offsets[control_pert] = np.zeros(n_vars, dtype=np.float32)
    global_ctrl = np.mean(list(ctrl_means.values()), axis=0).astype(np.float32) if ctrl_means else np.zeros(n_vars, dtype=np.float32)

    real_X = matrix_for_sorted_indices(matrix, n_obs, n_vars, eval_df["row_idx"].to_numpy(np.int64), args.chunk_size)

    # Deterministically pair every eval row with a visible control cell from the same target context.
    ctrl_rows_by_context = {
        str(ctx): g["row_idx"].to_numpy(np.int64)
        for ctx, g in visible_ctrl.groupby(context_col, sort=False, observed=False)
    }
    base_idx = np.empty(len(eval_df), dtype=np.int64)
    contexts = eval_df[context_col].astype(str).to_numpy()
    perts = eval_df[pert_col].astype(str).to_numpy()
    missing_ctrl_contexts = []
    for ctx in pd.unique(contexts):
        mask = contexts == ctx
        idxs = np.where(mask)[0]
        ctrl_rows = ctrl_rows_by_context.get(ctx)
        if ctrl_rows is None or ctrl_rows.size == 0:
            missing_ctrl_contexts.append(ctx)
            base_idx[idxs] = -1
        else:
            base_idx[idxs] = ctrl_rows[np.arange(idxs.size) % ctrl_rows.size]

    pred_X = np.empty_like(real_X)
    has_base = base_idx >= 0
    if has_base.any():
        pred_X[has_base] = matrix_for_any_indices(matrix, n_obs, n_vars, base_idx[has_base], args.chunk_size)
    if (~has_base).any():
        pred_X[~has_base] = global_ctrl

    missing_offsets = []
    for pert in pd.unique(perts):
        mask = perts == pert
        if pert == control_pert:
            pred_X[mask] = real_X[mask]
            continue
        offset = offsets.get(pert)
        if offset is None:
            offset = offsets[control_pert]
            missing_offsets.append(pert)
        pred_X[mask] += offset

    write_baseline_adatas(pred_X, real_X, var, eval_df, [context_col, pert_col, batch_col], outdir, args)
    return {
        "baseline": "perturbation_mean",
        "formula": "target-context matched control cell + equal-context-weighted mean perturbation delta",
        "n_visible_perturbed": int(len(visible_pert)),
        "n_visible_control": int(len(visible_ctrl)),
        "n_eval_cells_used": int(len(eval_df)),
        "n_context_control_means": int(len(ctrl_means)),
        "n_context_perturbation_means": int(len(pert_means)),
        "n_offsets": int(len(offsets)),
        "skipped_context_perturbation_pairs_without_control": skipped_pairs[:200],
        "missing_control_contexts": sorted(set(missing_ctrl_contexts)),
        "missing_offsets": sorted(set(missing_offsets)),
    }


def write_baseline_adatas(pred_X, real_X, var, eval_df, obs_cols, outdir: Path, args) -> None:
    obs_cols = [c for c in obs_cols if c and c in eval_df.columns]
    obs = eval_df.loc[:, obs_cols].copy()
    obs.index = eval_df["obs_id"].astype(str)
    clip_values(pred_X, args.clip_min, args.clip_max)
    clip_values(real_X, args.clip_min, args.clip_max)
    adata_pred = ad.AnnData(X=pred_X, obs=obs.copy(), var=var.copy())
    adata_real = ad.AnnData(X=real_X, obs=obs.copy(), var=var.copy())
    outdir.mkdir(parents=True, exist_ok=True)
    log(f"[write] {outdir / 'adata_pred.h5ad'} shape={adata_pred.shape}")
    adata_pred.write_h5ad(outdir / "adata_pred.h5ad")
    log(f"[write] {outdir / 'adata_real.h5ad'} shape={adata_real.shape}")
    adata_real.write_h5ad(outdir / "adata_real.h5ad")


def main() -> None:
    args = parse_args()
    manifest = load_manifest(Path(args.manifest_path))
    context_col = manifest["columns"]["context_col"]
    pert_col = manifest["columns"]["pert_col"]
    batch_col = manifest["columns"].get("batch_col")

    adata = None
    h5_file = None
    if args.high_memory and args.feature_space == "all":
        matrix, var, n_obs, n_vars, matrix_source, obs_df = load_high_memory_h5ad_fast(args, manifest)
    else:
        log(f"[open] reading h5ad backed with anndata: {args.adata_path}")
        adata = ad.read_h5ad(args.adata_path, backed="r")
        log(f"[open] backed AnnData ready shape={adata.shape}")
        matrix, var, n_vars, matrix_source, h5_file = prepare_feature_matrix(args.adata_path, adata, args.feature_space)
        n_obs = int(adata.n_obs)
        if args.high_memory:
            matrix = materialize_matrix_to_memory(matrix, n_obs, n_vars, args.high_memory_load_chunk_size)
            matrix_source = f"{matrix_source} -> RAM ndarray"

        keep_cols = [context_col, pert_col] + ([batch_col] if batch_col else [])
        log(f"[obs] copying obs columns: {keep_cols}")
        obs_df = adata.obs.loc[:, keep_cols].copy()
        obs_df["obs_id"] = np.arange(obs_df.shape[0], dtype=np.int64)
        obs_df["row_idx"] = np.arange(obs_df.shape[0], dtype=np.int64)
        obs_df["split"] = assign_zeroshot_splits(obs_df, manifest)

    out_root = Path(args.output_dir)
    out_root.mkdir(parents=True, exist_ok=True)
    train_contexts, val_contexts, test_contexts = normalize_protocol_splits(manifest)
    run_summary = {
        "script": str(Path(__file__).resolve()),
        "adata_path": str(Path(args.adata_path).resolve()),
        "manifest_path": str(Path(args.manifest_path).resolve()),
        "protocol": manifest.get("protocol"),
        "dataset_name": manifest.get("dataset_name"),
        "context_col": context_col,
        "pert_col": pert_col,
        "batch_col": batch_col,
        "control_pert": manifest["columns"].get("control_pert"),
        "train_contexts": train_contexts,
        "val_contexts": val_contexts,
        "test_contexts": test_contexts,
        "n_obs_total": int(obs_df.shape[0]),
        "split_counts": {str(k): int(v) for k, v in obs_df["split"].value_counts().items()},
        "feature_space": args.feature_space,
        "matrix_source": matrix_source,
        "n_vars": int(n_vars),
        "chunk_size": int(args.chunk_size),
        "max_eval_cells_per_combo": int(args.max_eval_cells_per_combo),
        "num_threads": int(args.num_threads),
        "high_memory": bool(args.high_memory),
        "high_memory_load_chunk_size": int(args.high_memory_load_chunk_size),
    }
    (out_root / "run_summary.json").write_text(json.dumps(run_summary, indent=2))
    log(f"[setup] n_obs={n_obs:,} n_vars={n_vars:,} matrix_source={matrix_source} split_counts={run_summary['split_counts']}")

    baselines = ["context_mean", "perturbation_mean"] if args.baseline == "all" else [args.baseline]
    try:
        for b in baselines:
            outdir = out_root / b
            if b == "context_mean":
                summary = build_context_mean(matrix, n_obs, n_vars, var, obs_df, manifest, outdir, args)
            elif b == "perturbation_mean":
                summary = build_perturbation_mean(matrix, n_obs, n_vars, var, obs_df, manifest, outdir, args)
            else:
                raise ValueError(b)
            summary.update({
                "feature_space": args.feature_space,
                "matrix_source": matrix_source,
                "n_vars": int(n_vars),
                "clip_min": float(args.clip_min),
                "clip_max": float(args.clip_max),
            })
            (outdir / "baseline_summary.json").write_text(json.dumps(summary, indent=2))
            log(f"[{b}] done")
    finally:
        if h5_file is not None:
            h5_file.close()
        if adata is not None:
            adata.file.close()

    log(str(out_root))


if __name__ == "__main__":
    main()
