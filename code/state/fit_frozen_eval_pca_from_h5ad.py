#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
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
import joblib
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.metrics import pairwise_distances


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def parse_list(s: str) -> list[str]:
    return [x.strip() for x in s.split(",") if x.strip()]


def read_gene_list(path: str, var_names: pd.Index) -> tuple[np.ndarray | None, dict]:
    if not path:
        joined = "\n".join(map(str, var_names)).encode()
        return None, {
            "evaluation_gene_space": "native_h5ad_var",
            "gene_list_path": "",
            "n_eval_genes": int(len(var_names)),
            "gene_list_hash": hashlib.sha256(joined).hexdigest()[:16],
        }
    genes = [x.strip() for x in Path(path).read_text().splitlines() if x.strip()]
    if not genes:
        raise ValueError(f"Empty --gene-list: {path}")
    pos = pd.Series(np.arange(len(var_names)), index=var_names.astype(str))
    keep = [g for g in genes if g in pos.index]
    if not keep:
        raise ValueError("No genes from --gene-list are present in input h5ad var_names")
    idx = pos.loc[keep].to_numpy(dtype=np.int64)
    joined = "\n".join(keep).encode()
    return idx, {
        "evaluation_gene_space": "gene_list",
        "gene_list_path": str(Path(path).resolve()),
        "n_eval_genes": int(len(keep)),
        "n_requested_genes": int(len(genes)),
        "n_missing_genes": int(len(genes) - len(keep)),
        "gene_list_hash": hashlib.sha256(joined).hexdigest()[:16],
    }


def as_str_array(s: pd.Series) -> np.ndarray:
    return s.astype(str).to_numpy()


def sample_indices(indices: np.ndarray, max_n: int, rng: np.random.Generator) -> np.ndarray:
    indices = np.asarray(indices, dtype=np.int64)
    if indices.size == 0:
        return indices
    if max_n > 0 and indices.size > max_n:
        indices = rng.choice(indices, size=max_n, replace=False)
    return np.sort(indices)


def load_rows(a: ad.AnnData, obs_idx: np.ndarray, var_idx: np.ndarray | None, chunk_size: int) -> np.ndarray:
    if obs_idx.size == 0:
        raise ValueError("No reference cells selected")
    blocks = []
    for start in range(0, obs_idx.size, chunk_size):
        part = obs_idx[start:start + chunk_size]
        if var_idx is None:
            x = a.X[part, :]
        else:
            x = a.X[part, :][:, var_idx]
        if sparse.issparse(x):
            x = x.toarray()
        blocks.append(np.asarray(x, dtype=np.float32))
        log(f"Loaded expression rows {min(start + chunk_size, obs_idx.size)}/{obs_idx.size}")
    return np.vstack(blocks)


def median_heuristic_gamma(x: np.ndarray, rng: np.random.Generator, max_cells: int) -> tuple[float, dict]:
    if x.shape[0] > max_cells:
        idx = np.sort(rng.choice(x.shape[0], size=max_cells, replace=False))
        xs = x[idx]
    else:
        xs = x
    if xs.shape[0] < 2:
        return 1.0, {"mmd_gamma_source": "fallback_single_cell", "mmd_gamma_n_cells": int(xs.shape[0])}
    d = pairwise_distances(xs, metric="sqeuclidean", n_jobs=1)
    tri = d[np.triu_indices_from(d, k=1)]
    med = float(np.median(tri[tri > 0])) if np.any(tri > 0) else 1.0
    gamma = float(1.0 / (2.0 * med)) if med > 0 else 1.0
    return gamma, {"mmd_gamma_source": "reference_pca_median_heuristic", "mmd_gamma_n_cells": int(xs.shape[0]), "mmd_gamma_median_sqdist": med}


def build_task_mask(obs: pd.DataFrame, args: argparse.Namespace) -> tuple[np.ndarray, pd.DataFrame, dict]:
    pert = as_str_array(obs[args.pert_col])
    is_control = pert == args.control_pert
    if args.task == "donor":
        context_col = args.donor_col
        train_contexts = set(parse_list(args.train_contexts))
        val_contexts = set(parse_list(args.val_contexts))
        test_contexts = set(parse_list(args.test_contexts))
    elif args.task == "celltype":
        context_col = args.celltype_col
        train_contexts = set(parse_list(args.train_contexts))
        val_contexts = set(parse_list(args.val_contexts))
        test_contexts = set(parse_list(args.test_contexts))
    else:
        raise ValueError(args.task)

    ctx = as_str_array(obs[context_col])
    train_mask = np.isin(ctx, list(train_contexts))
    val_mask = np.isin(ctx, list(val_contexts))
    test_mask = np.isin(ctx, list(test_contexts))
    target_control_mask = (val_mask | test_mask) & is_control

    if args.reference_policy == "train_all_plus_target_controls":
        ref_mask = train_mask | target_control_mask
    elif args.reference_policy == "train_controls_plus_target_controls":
        ref_mask = (train_mask & is_control) | target_control_mask
    elif args.reference_policy == "all_controls":
        ref_mask = is_control
    elif args.reference_policy == "non_test_all_plus_test_controls":
        ref_mask = (~test_mask) | (test_mask & is_control)
    else:
        raise ValueError(args.reference_policy)

    role = np.full(obs.shape[0], "unused", dtype=object)
    role[train_mask] = "train_context"
    role[val_mask] = "val_context"
    role[test_mask] = "test_context"
    role[target_control_mask] = "target_control"

    summary_rows = []
    for c in sorted(set(ctx)):
        m = ctx == c
        summary_rows.append({
            "task": args.task,
            "context_col": context_col,
            "context": c,
            "split_role": "train" if c in train_contexts else "val" if c in val_contexts else "test" if c in test_contexts else "unused",
            "n_cells": int(m.sum()),
            "n_control": int((m & is_control).sum()),
            "n_perturbed": int((m & ~is_control).sum()),
            "n_reference_cells": int((m & ref_mask).sum()),
        })
    meta = {
        "task": args.task,
        "context_col": context_col,
        "pert_col": args.pert_col,
        "control_pert": args.control_pert,
        "train_contexts": sorted(train_contexts),
        "val_contexts": sorted(val_contexts),
        "test_contexts": sorted(test_contexts),
        "reference_policy": args.reference_policy,
        "n_reference_cells_total": int(ref_mask.sum()),
        "n_reference_controls": int((ref_mask & is_control).sum()),
        "n_reference_perturbed": int((ref_mask & ~is_control).sum()),
    }
    return ref_mask, pd.DataFrame(summary_rows), meta


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Fit frozen evaluation PCA/MMD template from a processed h5ad, independent of model predictions.")
    p.add_argument("--h5ad", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--task", choices=["donor", "celltype"], required=True)
    p.add_argument("--gene-list", default="")
    p.add_argument("--pert-col", default="cytokine")
    p.add_argument("--control-pert", default="PBS")
    p.add_argument("--donor-col", default="donor")
    p.add_argument("--celltype-col", default="cell_type")
    p.add_argument("--train-contexts", required=True, help="Comma-separated train donor/celltype names")
    p.add_argument("--val-contexts", required=True, help="Comma-separated val donor/celltype names")
    p.add_argument("--test-contexts", required=True, help="Comma-separated test donor/celltype names")
    p.add_argument("--reference-policy", default="train_all_plus_target_controls", choices=["train_all_plus_target_controls", "train_controls_plus_target_controls", "all_controls", "non_test_all_plus_test_controls"])
    p.add_argument("--n-pcs", type=int, default=50)
    p.add_argument("--max-fit-cells", type=int, default=50000)
    p.add_argument("--fit-cell-batch-size", type=int, default=5000)
    p.add_argument("--mmd-max-cells", type=int, default=5000)
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    log(f"Reading h5ad backed: {args.h5ad}")
    a = ad.read_h5ad(args.h5ad, backed="r")
    needed_cols = {args.pert_col, args.donor_col if args.task == "donor" else args.celltype_col}
    missing = [c for c in needed_cols if c not in a.obs]
    if missing:
        raise KeyError(f"Missing obs columns: {missing}; available={list(a.obs.columns)}")
    log(f"Input shape={a.shape}")

    var_idx, gene_info = read_gene_list(args.gene_list, a.var_names)
    eval_genes = list(a.var_names[var_idx] if var_idx is not None else a.var_names)
    ref_mask, ref_summary, split_meta = build_task_mask(a.obs, args)
    ref_summary.to_csv(outdir / "pca_reference_context_summary.csv", index=False)

    all_ref_idx = np.where(ref_mask)[0]
    fit_idx = sample_indices(all_ref_idx, args.max_fit_cells, rng)
    log(f"Selected reference cells: total={all_ref_idx.size}, fit={fit_idx.size}")
    x_ref = load_rows(a, fit_idx, var_idx, args.fit_cell_batch_size)
    a.file.close()

    n_pcs = min(args.n_pcs, x_ref.shape[0] - 1, x_ref.shape[1])
    if n_pcs < 2:
        raise ValueError(f"Too few cells/genes for PCA: x_ref={x_ref.shape}")
    log(f"Fitting PCA: x_ref={x_ref.shape}, n_pcs={n_pcs}")
    pca = PCA(n_components=n_pcs, svd_solver="randomized", random_state=args.seed)
    x_pca = pca.fit_transform(x_ref)
    gamma, gamma_info = median_heuristic_gamma(x_pca, rng, args.mmd_max_cells)

    pca_info = {
        **split_meta,
        **gene_info,
        "h5ad": str(Path(args.h5ad).resolve()),
        "n_obs": int(a.n_obs),
        "n_vars": int(a.n_vars),
        "n_fit_cells": int(fit_idx.size),
        "n_pcs": int(n_pcs),
        "max_fit_cells": int(args.max_fit_cells),
        "seed": int(args.seed),
        "explained_variance_ratio_sum": float(np.sum(pca.explained_variance_ratio_)),
        "explained_variance_ratio": [float(x) for x in pca.explained_variance_ratio_],
        **gamma_info,
        "mmd_gamma": float(gamma),
    }

    joblib.dump({"pca": pca, "pca_info": pca_info, "gene_info": gene_info}, outdir / "eval_pca.joblib")
    with open(outdir / "mmd_gamma.json", "w") as f:
        json.dump({"mmd_gamma": float(gamma), **gamma_info}, f, indent=2)
    with open(outdir / "pca_template_metadata.json", "w") as f:
        json.dump(pca_info, f, indent=2)
    pd.DataFrame({"fit_obs_index": fit_idx}).to_csv(outdir / "pca_fit_obs_indices.csv", index=False)
    pd.DataFrame({"gene": eval_genes}).to_csv(outdir / "pca_eval_genes.csv", index=False)
    Path(outdir / "pca_eval_genes.txt").write_text("\n".join(map(str, eval_genes)) + "\n")

    log(f"Wrote {outdir / 'eval_pca.joblib'}")
    log(f"Wrote {outdir / 'mmd_gamma.json'} gamma={gamma:.8g}")
    log(f"Explained variance ratio sum={pca_info['explained_variance_ratio_sum']:.4f}")


if __name__ == "__main__":
    main()
