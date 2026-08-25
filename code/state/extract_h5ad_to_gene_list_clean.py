#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def read_tokens(path: str) -> list[str]:
    text = Path(path).read_text()
    text = text.replace('\\n', '\n').replace('\r', '\n')
    return [x.strip() for x in text.splitlines() if x.strip()]


def sizeof_gib(n_bytes: int) -> float:
    return n_bytes / 1024**3


def matrix_nbytes(x) -> int:
    if sparse.issparse(x):
        return int(x.data.nbytes + x.indices.nbytes + x.indptr.nbytes)
    return int(np.asarray(x).nbytes)


def x_dtype(a: ad.AnnData) -> np.dtype:
    dtype = getattr(a.X, "dtype", None)
    if dtype is None:
        return np.dtype("float32")
    return np.dtype(dtype)


def estimate_dense_gib(n_obs: int, n_vars: int, dtype: np.dtype) -> float:
    return n_obs * n_vars * dtype.itemsize / 1024**3


def check_memory_budget(label: str, estimate_gib: float, max_memory_gb: float) -> None:
    if max_memory_gb > 0 and estimate_gib > max_memory_gb:
        raise MemoryError(
            f"[{label}] estimated peak {estimate_gib:.1f} GiB exceeds --max-memory-gb {max_memory_gb:.1f}. "
            "Use backed_columns mode or increase the limit."
        )


def resolve_gene_indices(a: ad.AnnData, gene_list: list[str], var_gene_list_path: str) -> tuple[np.ndarray, list[str], dict]:
    var_names = pd.Index(a.var_names.astype(str))
    var_pos = pd.Series(np.arange(a.n_vars), index=var_names)
    keep = [g for g in gene_list if g in var_pos.index]
    mapping = "var_names"
    missing = [g for g in gene_list if g not in var_pos.index]

    if not keep and var_gene_list_path:
        full_genes = read_tokens(var_gene_list_path)
        if len(full_genes) != a.n_vars:
            raise ValueError(
                f"--var-gene-list length {len(full_genes)} != h5ad n_vars {a.n_vars}: {var_gene_list_path}"
            )
        full_pos = pd.Series(np.arange(len(full_genes)), index=pd.Index(full_genes).astype(str))
        keep = [g for g in gene_list if g in full_pos.index]
        missing = [g for g in gene_list if g not in full_pos.index]
        var_pos = full_pos
        mapping = "external_var_gene_list"

    if not keep:
        raise ValueError("No requested genes found in h5ad var_names or --var-gene-list mapping.")

    idx = var_pos.loc[keep].to_numpy(dtype=np.int64)
    return idx, keep, {
        "mapping": mapping,
        "n_requested_genes": int(len(gene_list)),
        "n_extracted_genes": int(len(keep)),
        "n_missing_genes": int(len(missing)),
        "missing_gene_examples": missing[:20],
        "gene_list_hash": hashlib.sha256("\n".join(keep).encode()).hexdigest()[:16],
    }


def read_x_columns(a: ad.AnnData, idx: np.ndarray) -> object:
    # h5py-backed dense datasets require increasing fancy indices. Reorder back to requested gene-list order after read.
    order = np.argsort(idx)
    idx_sorted = idx[order]
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    log(f"read X columns: n_obs={a.n_obs} n_vars={len(idx)}")
    t0 = time.time()
    x_sorted = a.X[:, idx_sorted]
    if hasattr(x_sorted, "to_memory"):
        x_sorted = x_sorted.to_memory()
    if not sparse.issparse(x_sorted):
        x_sorted = np.asarray(x_sorted)
    x = x_sorted[:, inv]
    if sparse.issparse(x):
        x = x.tocsr()
    else:
        x = np.ascontiguousarray(x, dtype=np.float32)
    log(f"read X done: matrix_gib={sizeof_gib(matrix_nbytes(x)):.2f}, elapsed_min={(time.time() - t0) / 60:.1f}")
    return x


def read_x_full_then_subset(a: ad.AnnData, idx: np.ndarray, max_memory_gb: float) -> object:
    dtype = x_dtype(a)
    full_gib = estimate_dense_gib(a.n_obs, a.n_vars, dtype)
    subset_source_gib = estimate_dense_gib(a.n_obs, len(idx), dtype)
    subset_float32_gib = estimate_dense_gib(a.n_obs, len(idx), np.dtype("float32"))
    peak_estimate_gib = full_gib + subset_source_gib + subset_float32_gib + max(8.0, subset_float32_gib * 0.5)
    check_memory_budget("full_x_then_subset", peak_estimate_gib, max_memory_gb)

    log(
        "read full X into memory then subset: "
        f"source_shape={a.shape} source_dtype={dtype} "
        f"estimated_full_gib={full_gib:.2f} estimated_subset_source_gib={subset_source_gib:.2f} "
        f"estimated_subset_float32_gib={subset_float32_gib:.2f} "
        f"estimated_peak_gib={peak_estimate_gib:.2f}"
    )
    t0 = time.time()
    x_full = a.X[:, :]
    if hasattr(x_full, "to_memory"):
        x_full = x_full.to_memory()
    if sparse.issparse(x_full):
        x = x_full[:, idx].tocsr()
    else:
        x_full = np.asarray(x_full)
        log(f"full X loaded: matrix_gib={sizeof_gib(matrix_nbytes(x_full)):.2f}, elapsed_min={(time.time() - t0) / 60:.1f}")
        x = np.ascontiguousarray(x_full[:, idx], dtype=np.float32)
    del x_full
    gc.collect()
    log(
        f"subset X done: matrix_gib={sizeof_gib(matrix_nbytes(x)):.2f}, "
        f"elapsed_min={(time.time() - t0) / 60:.1f}"
    )
    return x


def extract_one(
    input_path: str,
    output_path: str,
    gene_list: list[str],
    var_gene_list_path: str,
    compression: str,
    label: str,
    read_mode: str,
    max_memory_gb: float,
) -> dict:
    input_path = str(Path(input_path).resolve())
    output_path = str(Path(output_path).resolve())
    log(f"[{label}] read backed: {input_path}")
    a = ad.read_h5ad(input_path, backed="r")
    try:
        idx, genes, gene_info = resolve_gene_indices(a, gene_list, var_gene_list_path)
        raw_gib = a.n_obs * len(idx) * np.dtype("float32").itemsize / 1024**3
        log(
            f"[{label}] source_shape={a.shape} source_x_dtype={x_dtype(a)} "
            f"target_n_vars={len(idx)} estimated_float32_matrix_gib={raw_gib:.2f} "
            f"read_mode={read_mode} max_memory_gb={max_memory_gb:.1f} gene_info={gene_info}"
        )
        if read_mode == "backed_columns":
            x = read_x_columns(a, idx)
        elif read_mode == "full_x_then_subset":
            x = read_x_full_then_subset(a, idx, max_memory_gb)
        else:
            raise ValueError(f"Unsupported read_mode: {read_mode}")

        obs = a.obs.copy()
        var = pd.DataFrame(index=pd.Index(genes, name=a.var.index.name or None))
        for col in a.var.columns:
            vals = a.var.iloc[idx][col].to_numpy()
            var[col] = vals
        var.index = pd.Index(genes, name=a.var.index.name or None)
        dropped_layers = list(a.layers.keys())
        dropped_obsm = list(a.obsm.keys())
        dropped_varm = list(a.varm.keys())
        dropped_raw = a.raw is not None
        source_shape = [int(a.n_obs), int(a.n_vars)]
    finally:
        if getattr(a, "isbacked", False):
            a.file.close()

    out = ad.AnnData(X=x, obs=obs, var=var)
    out.uns["hvg2000_extraction"] = {
        "source": input_path,
        "label": label,
        "read_mode": read_mode,
        "max_memory_gb": max_memory_gb,
        **gene_info,
        "dropped_layers": dropped_layers,
        "dropped_obsm": dropped_obsm,
        "dropped_varm": dropped_varm,
        "dropped_raw": dropped_raw,
    }
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    tmp = output_path + ".tmp"
    if Path(tmp).exists():
        Path(tmp).unlink()
    log(f"[{label}] write: {tmp} compression={compression}")
    t0 = time.time()
    out.write_h5ad(tmp, compression=compression)
    Path(tmp).replace(output_path)
    size = Path(output_path).stat().st_size
    log(f"[{label}] wrote {output_path} size_gib={sizeof_gib(size):.2f} elapsed_min={(time.time() - t0) / 60:.1f}")
    return {
        "label": label,
        "input": input_path,
        "output": output_path,
        "source_shape": source_shape,
        "output_shape": [int(out.n_obs), int(out.n_vars)],
        "output_size_gib": sizeof_gib(size),
        "estimated_float32_matrix_gib": raw_gib,
        "read_mode": read_mode,
        "max_memory_gb": max_memory_gb,
        **gene_info,
    }


def main() -> None:
    p = argparse.ArgumentParser(description="Extract a clean h5ad pair to a fixed gene-list space, dropping nonessential layers/obsm/raw.")
    p.add_argument("--adata-pred", required=True)
    p.add_argument("--adata-real", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--gene-list", required=True)
    p.add_argument("--var-gene-list", default="")
    p.add_argument("--compression", default="lzf", choices=["lzf", "gzip", "none"])
    p.add_argument(
        "--read-mode",
        default="backed_columns",
        choices=["backed_columns", "full_x_then_subset"],
        help="backed_columns reads selected columns directly; full_x_then_subset reads full X into memory, then subsets columns.",
    )
    p.add_argument(
        "--max-memory-gb",
        type=float,
        default=0.0,
        help="Optional estimated peak-memory guard for full_x_then_subset. 0 disables the guard.",
    )
    p.add_argument("--force", action="store_true")
    args = p.parse_args()

    outdir = Path(args.outdir)
    pred_out = outdir / "adata_pred.h5ad"
    real_out = outdir / "adata_real.h5ad"
    if not args.force and pred_out.exists() and real_out.exists():
        log(f"reuse existing outputs: {pred_out}, {real_out}")
        return

    genes = read_tokens(args.gene_list)
    if not genes:
        raise ValueError(f"Empty --gene-list: {args.gene_list}")
    compression = None if args.compression == "none" else args.compression
    outdir.mkdir(parents=True, exist_ok=True)
    request = vars(args).copy()
    request["n_requested_genes"] = len(genes)
    (outdir / "extract_request.json").write_text(json.dumps(request, indent=2) + "\n")

    rows = []
    rows.append(
        extract_one(
            args.adata_pred,
            str(pred_out),
            genes,
            args.var_gene_list,
            compression,
            "pred",
            args.read_mode,
            args.max_memory_gb,
        )
    )
    gc.collect()
    rows.append(
        extract_one(
            args.adata_real,
            str(real_out),
            genes,
            args.var_gene_list,
            compression,
            "real",
            args.read_mode,
            args.max_memory_gb,
        )
    )
    pd.DataFrame(rows).to_csv(outdir / "extract_manifest.csv", index=False)
    log(f"done: {outdir}")


if __name__ == "__main__":
    main()
