#!/usr/bin/env python3
"""
Compute simple mean baselines for State-style benchmark splits.

Supported baselines:
  - perturbation_mean
  - context_mean

Supported protocols:
  - fewshot
  - zeroshot
  - perturb_holdout

Recommended input:
  use the preprocessed `train_data.h5ad` produced by `state tx preprocess_train`
  so that baseline outputs live in the same expression space as State predictions.

This script now focuses on the baseline construction stage only:
  - compute visible means
  - build `adata_pred.h5ad`
  - build `adata_real.h5ad`
  - write baseline summaries

Run cell-eval in a separate process afterwards to avoid stacking large in-memory
baseline construction tensors with cell-eval working sets in the same Python process.
"""

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute mean baselines and write baseline h5ad files.")
    parser.add_argument("--adata-path", required=True, help="Path to processed train_data.h5ad")
    parser.add_argument("--manifest-path", required=True, help="Path to benchmark manifest JSON")
    parser.add_argument("--output-dir", required=True, help="Directory to write baseline outputs")
    parser.add_argument(
        "--baseline",
        default="all",
        choices=["all", "perturbation_mean", "context_mean"],
        help="Which baseline to compute",
    )
    parser.add_argument("--chunk-size", type=int, default=32768, help="Chunk size for backed matrix reads")
    parser.add_argument(
        "--matrix-key",
        default="X",
        help="Expression matrix source. Only 'X' is currently supported.",
    )
    parser.add_argument(
        "--feature-space",
        default="highly_variable",
        choices=["highly_variable", "all"],
        help="Feature space used for baseline outputs. Default matches State HVG evaluation.",
    )
    parser.add_argument(
        "--num-threads",
        type=int,
        default=min(16, effective_cpu_count()),
        help="Reserved for downstream cell-eval execution metadata.",
    )
    parser.add_argument(
        "--max-eval-cells-per-combo",
        type=int,
        default=0,
        help=(
            "Maximum cells to keep per (context, perturbation) combo in eval splits. "
            "Set to 0 to disable subsampling."
        ),
    )
    parser.add_argument(
        "--subsample-seed",
        type=int,
        default=42,
        help="Random seed used when subsampling eval cells per combo.",
    )
    return parser.parse_args()


def effective_cpu_count() -> int:
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 1


def clip_anndata_values(adata: ad.AnnData, max_value: float = 14.0, min_value: float = 0.0) -> None:
    if sp.issparse(adata.X):
        if adata.X.data.size:
            np.clip(adata.X.data, min_value, max_value, out=adata.X.data)
            if hasattr(adata.X, "eliminate_zeros"):
                adata.X.eliminate_zeros()
    else:
        np.clip(adata.X, min_value, max_value, out=adata.X)


def load_manifest(path: Path) -> dict:
    return json.loads(path.read_text())


def prepare_feature_matrix(adata_path: str, adata: ad.AnnData, feature_space: str):
    if feature_space == "all":
        return adata.X, adata.var.copy(), adata.n_vars, "X", None
    if feature_space != "highly_variable":
        raise ValueError(f"Unsupported feature space: {feature_space}")
    if "highly_variable" not in adata.var.columns:
        raise ValueError("Requested --feature-space highly_variable, but adata.var has no 'highly_variable' column")
    mask = adata.var["highly_variable"].to_numpy().astype(bool)
    if not np.any(mask):
        raise ValueError("Requested --feature-space highly_variable, but no highly_variable genes were found")
    h5_file = h5py.File(adata_path, "r")
    if "obsm" in h5_file and "X_hvg" in h5_file["obsm"]:
        matrix = h5_file["obsm"]["X_hvg"]
        return matrix, adata.var.iloc[np.flatnonzero(mask)].copy(), int(matrix.shape[1]), "obsm/X_hvg", h5_file
    h5_file.close()
    adata_hvg = adata[:, mask]
    return adata_hvg.X, adata_hvg.var.copy(), adata_hvg.n_vars, "X[:, highly_variable]", None


def assign_splits(obs: pd.DataFrame, manifest: dict) -> np.ndarray:
    protocol = manifest["protocol"]
    context_col = manifest["columns"]["context_col"]
    pert_col = manifest["columns"]["pert_col"]
    control_pert = manifest["columns"]["control_pert"]

    context = obs[context_col].astype(str)
    perturbation = obs[pert_col].astype(str)

    split = np.full(obs.shape[0], "excluded", dtype=object)

    if protocol == "fewshot":
        split[:] = "train"
        targets = manifest["splits"]["target_contexts"]
        for ctx, spec in targets.items():
            mask_ctx = context == ctx
            split[mask_ctx] = "excluded"
            if control_pert is not None:
                split[mask_ctx & (perturbation == control_pert)] = "control"
            support = set(spec["support_perts"])
            val = set(spec["val_perts"])
            test = set(spec["test_perts"])
            split[mask_ctx & perturbation.isin(list(support))] = "train"
            split[mask_ctx & perturbation.isin(list(val))] = "val"
            split[mask_ctx & perturbation.isin(list(test))] = "test"
        return split

    if protocol == "zeroshot":
        split[:] = "train"
        spec = manifest["splits"]["zeroshot_contexts"]
        val_contexts = set(spec.get("val", []))
        test_contexts = set(spec.get("test", []))
        split[context.isin(list(val_contexts))] = "val"
        split[context.isin(list(test_contexts))] = "test"
        if control_pert is not None:
            heldout_mask = context.isin(list(val_contexts | test_contexts))
            split[heldout_mask & (perturbation == control_pert)] = "control"
        return split

    if protocol == "perturb_holdout":
        split[:] = "train"
        spec = manifest["splits"]["perturbation_holdout"]
        val_perts = set(spec.get("val_perts", []))
        test_perts = set(spec.get("test_perts", []))
        split[perturbation.isin(list(val_perts))] = "val"
        split[perturbation.isin(list(test_perts))] = "test"
        if control_pert is not None:
            split[perturbation == control_pert] = "control"
        return split

    raise ValueError(f"Unsupported protocol for baseline computation: {protocol}")


def mean_vector_for_indices(matrix, n_vars: int, row_indices: np.ndarray, chunk_size: int) -> np.ndarray:
    row_indices = np.asarray(row_indices, dtype=np.int64)
    if row_indices.size == 0:
        raise ValueError("Cannot compute mean over an empty index set")
    row_indices = np.sort(row_indices)
    total = None
    count = 0
    for start in range(0, row_indices.size, chunk_size):
        chunk_idx = row_indices[start : start + chunk_size]
        chunk = matrix[chunk_idx]
        if sp.issparse(chunk):
            chunk_sum = np.asarray(chunk.sum(axis=0)).ravel().astype(np.float64, copy=False)
        else:
            chunk_sum = np.asarray(chunk, dtype=np.float64).sum(axis=0)
        if total is None:
            total = np.zeros_like(chunk_sum, dtype=np.float64)
        total += chunk_sum
        count += chunk_idx.size
    return (total / float(count)).astype(np.float32, copy=False)


def matrix_for_indices(matrix, n_obs: int, n_vars: int, row_indices: np.ndarray, chunk_size: int) -> np.ndarray:
    row_indices = np.asarray(row_indices, dtype=np.int64)
    if row_indices.size and np.any(np.diff(row_indices) < 0):
        raise ValueError("matrix_for_indices expects row_indices sorted by row_idx")
    parts: list[np.ndarray] = []
    cursor = 0
    while cursor < row_indices.size:
        start = int(row_indices[cursor])
        stop = min(start + chunk_size, n_obs)
        end_cursor = int(np.searchsorted(row_indices, stop, side="left"))
        local_rows = row_indices[cursor:end_cursor] - start
        parts.append(dense_matrix(matrix[start:stop])[local_rows])
        cursor = end_cursor
    if not parts:
        return np.empty((0, n_vars), dtype=np.float32)
    return np.vstack(parts)


def dense_matrix(chunk) -> np.ndarray:
    if sp.issparse(chunk):
        return chunk.toarray().astype(np.float32, copy=False)
    return np.asarray(chunk, dtype=np.float32)


def build_group_means(
    matrix,
    n_obs: int,
    n_vars: int,
    visible_df: pd.DataFrame,
    key_col: str,
    chunk_size: int,
) -> dict[str, np.ndarray]:
    if visible_df.empty:
        return {}

    visible = visible_df[["row_idx", key_col]].copy()
    visible["row_idx"] = visible["row_idx"].astype(np.int64)
    visible[key_col] = visible[key_col].astype(str)
    visible = visible.sort_values("row_idx")

    row_idx = visible["row_idx"].to_numpy()
    keys = visible[key_col].to_numpy()
    sums: dict[str, np.ndarray] = {}
    counts: dict[str, int] = {}

    cursor = 0
    n_visible = row_idx.size
    while cursor < n_visible:
        start = int(row_idx[cursor])
        stop = min(start + chunk_size, n_obs)
        end_cursor = int(np.searchsorted(row_idx, stop, side="left"))

        local_rows = row_idx[cursor:end_cursor] - start
        local_keys = keys[cursor:end_cursor]
        chunk = dense_matrix(matrix[start:stop])

        for key in np.unique(local_keys):
            mask = local_keys == key
            if key not in sums:
                sums[key] = np.zeros(n_vars, dtype=np.float64)
                counts[key] = 0
            sums[key] += chunk[local_rows[mask]].sum(axis=0, dtype=np.float64)
            counts[key] += int(mask.sum())

        cursor = end_cursor

    return {key: (value / counts[key]).astype(np.float32, copy=False) for key, value in sums.items()}


def print_status(message: str) -> None:
    print(message, flush=True)


def maybe_subsample_eval_df(
    eval_df: pd.DataFrame,
    context_col: str,
    pert_col: str,
    max_eval_cells_per_combo: int,
    random_seed: int,
) -> pd.DataFrame:
    if max_eval_cells_per_combo <= 0:
        return eval_df

    if eval_df.empty:
        return eval_df

    pieces: list[pd.DataFrame] = []
    rng = np.random.default_rng(random_seed)
    grouped = eval_df.groupby([context_col, pert_col], sort=True, observed=False, group_keys=False)
    for _, combo_df in grouped:
        if combo_df.shape[0] <= max_eval_cells_per_combo:
            pieces.append(combo_df)
            continue
        chosen = rng.choice(combo_df.index.to_numpy(), size=max_eval_cells_per_combo, replace=False)
        pieces.append(combo_df.loc[chosen].copy())

    if not pieces:
        return eval_df.iloc[0:0].copy()
    return pd.concat(pieces, axis=0).sort_values("row_idx").reset_index(drop=True)


def build_context_visible_means(
    matrix,
    n_obs: int,
    n_vars: int,
    obs_df: pd.DataFrame,
    context_col: str,
    split_col: str,
    chunk_size: int,
) -> dict[str, np.ndarray]:
    visible_df = obs_df[obs_df[split_col].isin(["train", "control"])].copy()
    return build_group_means(matrix, n_obs, n_vars, visible_df, context_col, chunk_size)


def build_perturbation_visible_means(
    matrix,
    n_obs: int,
    n_vars: int,
    obs_df: pd.DataFrame,
    pert_col: str,
    split_col: str,
    chunk_size: int,
) -> dict[str, np.ndarray]:
    visible_df = obs_df[obs_df[split_col].isin(["train", "control"])].copy()
    return build_group_means(matrix, n_obs, n_vars, visible_df, pert_col, chunk_size)


def compute_single_baseline(
    matrix,
    n_obs: int,
    n_vars: int,
    var: pd.DataFrame,
    obs_df: pd.DataFrame,
    manifest: dict,
    baseline_name: str,
    outdir: Path,
    chunk_size: int,
    num_threads: int,
    max_eval_cells_per_combo: int,
    subsample_seed: int,
    feature_space: str,
) -> None:
    context_col = manifest["columns"]["context_col"]
    pert_col = manifest["columns"]["pert_col"]
    batch_col = manifest["columns"]["batch_col"]
    control_pert = manifest["columns"]["control_pert"]

    eval_df = obs_df[obs_df["split"].isin(["test", "control"])].copy()
    if eval_df.empty:
        raise ValueError("No eval cells found for split labels {test, control}")
    n_eval_cells_raw = int(eval_df.shape[0])
    eval_df = maybe_subsample_eval_df(
        eval_df=eval_df,
        context_col=context_col,
        pert_col=pert_col,
        max_eval_cells_per_combo=max_eval_cells_per_combo,
        random_seed=subsample_seed,
    )

    visible_df = obs_df[obs_df["split"].isin(["train", "control"])].copy()
    if visible_df.empty:
        raise ValueError("No visible cells found for split labels {train, control}")

    print_status(
        f"[{baseline_name}] visible_cells={visible_df.shape[0]} eval_cells={eval_df.shape[0]} n_vars={n_vars}"
    )
    if baseline_name == "perturbation_mean":
        print_status(f"[{baseline_name}] computing visible perturbation means")
        mean_map = build_perturbation_visible_means(matrix, n_obs, n_vars, obs_df, pert_col, "split", chunk_size)
        default_key = str(control_pert)
        if default_key not in mean_map:
            raise ValueError(f"Control perturbation {control_pert!r} is missing from visible data")
        fallback_vector = mean_map[default_key]
        keys = eval_df[pert_col].astype(str).tolist()
    elif baseline_name == "context_mean":
        print_status(f"[{baseline_name}] computing visible context means")
        mean_map = build_context_visible_means(matrix, n_obs, n_vars, obs_df, context_col, "split", chunk_size)
        fallback_vector = None
        keys = eval_df[context_col].astype(str).tolist()
    else:
        raise ValueError(f"Unsupported baseline: {baseline_name}")

    missing_keys: list[str] = []
    pred_rows: list[np.ndarray] = []
    for key in keys:
        vec = mean_map.get(key)
        if vec is None:
            missing_keys.append(key)
            if fallback_vector is None:
                raise ValueError(f"Missing mean for key {key!r} under baseline {baseline_name}")
            vec = fallback_vector
        pred_rows.append(vec)

    print_status(f"[{baseline_name}] assembling pred matrix")
    pred_X = np.vstack(pred_rows).astype(np.float32, copy=False)
    print_status(f"[{baseline_name}] reading real matrix")
    real_X = matrix_for_indices(matrix, n_obs, n_vars, eval_df["row_idx"].to_numpy(), chunk_size)

    obs_keep_cols = [context_col, pert_col]
    if batch_col:
        obs_keep_cols.append(batch_col)
    obs_eval = eval_df.loc[:, obs_keep_cols].copy()
    obs_eval.index = eval_df["obs_id"].astype(str)

    adata_pred = ad.AnnData(X=pred_X, obs=obs_eval.copy(), var=var.copy())
    adata_real = ad.AnnData(X=real_X, obs=obs_eval.copy(), var=var.copy())
    clip_anndata_values(adata_pred)
    clip_anndata_values(adata_real)

    summary = {
        "baseline": baseline_name,
        "protocol": manifest["protocol"],
        "dataset_name": manifest["dataset_name"],
        "context_col": context_col,
        "pert_col": pert_col,
        "control_pert": control_pert,
        "n_visible_cells": int(visible_df.shape[0]),
        "eval_split_labels": ["test", "control"],
        "n_eval_cells_raw": n_eval_cells_raw,
        "n_eval_cells_used": int(eval_df.shape[0]),
        "feature_space": feature_space,
        "n_vars_used": int(n_vars),
        "max_eval_cells_per_combo": int(max_eval_cells_per_combo),
        "num_threads": int(num_threads),
        "n_missing_keys": int(len(missing_keys)),
        "missing_keys": sorted(set(missing_keys)),
    }
    outdir.mkdir(parents=True, exist_ok=True)
    print_status(f"[{baseline_name}] writing h5ad files to {outdir}")
    adata_pred.write_h5ad(outdir / "adata_pred.h5ad")
    adata_real.write_h5ad(outdir / "adata_real.h5ad")
    (outdir / "baseline_summary.json").write_text(json.dumps(summary, indent=2))
    print_status(f"[{baseline_name}] done")


def main() -> None:
    args = parse_args()
    if args.matrix_key != "X":
        raise ValueError("Only --matrix-key X is currently supported")

    manifest = load_manifest(Path(args.manifest_path))
    adata = ad.read_h5ad(args.adata_path, backed="r")
    matrix, var, n_vars, matrix_source, h5_file = prepare_feature_matrix(args.adata_path, adata, args.feature_space)
    n_obs = int(adata.n_obs)
    print_status(
        f"[setup] feature_space={args.feature_space} matrix_source={matrix_source} n_obs={n_obs} n_vars={n_vars}"
    )

    context_col = manifest["columns"]["context_col"]
    pert_col = manifest["columns"]["pert_col"]
    batch_col = manifest["columns"]["batch_col"]

    keep_cols = [context_col, pert_col]
    if batch_col:
        keep_cols.append(batch_col)
    obs_df = adata.obs.loc[:, keep_cols].copy()
    obs_df["obs_id"] = obs_df.index.astype(str)
    obs_df["row_idx"] = np.arange(obs_df.shape[0], dtype=np.int64)
    obs_df["split"] = assign_splits(obs_df, manifest)

    baselines = ["perturbation_mean", "context_mean"] if args.baseline == "all" else [args.baseline]
    output_root = Path(args.output_dir)
    output_root.mkdir(parents=True, exist_ok=True)

    run_summary = {
        "adata_path": str(Path(args.adata_path).resolve()),
        "manifest_path": str(Path(args.manifest_path).resolve()),
        "protocol": manifest["protocol"],
        "dataset_name": manifest["dataset_name"],
        "n_obs_total": int(obs_df.shape[0]),
        "feature_space": args.feature_space,
        "matrix_source": matrix_source,
        "n_vars_used": int(n_vars),
        "split_counts": obs_df["split"].value_counts().to_dict(),
        "baselines": baselines,
        "num_threads": int(args.num_threads),
        "max_eval_cells_per_combo": int(args.max_eval_cells_per_combo),
        "subsample_seed": int(args.subsample_seed),
    }
    (output_root / "run_summary.json").write_text(json.dumps(run_summary, indent=2))

    try:
        for baseline_name in baselines:
            compute_single_baseline(
                matrix=matrix,
                n_obs=n_obs,
                n_vars=n_vars,
                var=var,
                obs_df=obs_df,
                manifest=manifest,
                baseline_name=baseline_name,
                outdir=output_root / baseline_name,
                chunk_size=args.chunk_size,
                num_threads=args.num_threads,
                max_eval_cells_per_combo=args.max_eval_cells_per_combo,
                subsample_seed=args.subsample_seed,
                feature_space=args.feature_space,
            )
    finally:
        if h5_file is not None:
            h5_file.close()

    print(output_root)


if __name__ == "__main__":
    main()
