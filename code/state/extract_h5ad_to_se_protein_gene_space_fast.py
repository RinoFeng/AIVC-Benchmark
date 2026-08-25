#!/usr/bin/env python3
"""Fast column filter for large CSR h5ad files using SE protein gene keys.

This script extracts genes whose var_names match keys in SE-600M
protein_embeddings.pt. It is intended for very large h5ad files and does not
load the full expression matrix into memory. It uses a two-pass CSR workflow:

1. Read X/indices in large row chunks to count retained nonzeros.
2. Allocate fixed-size output CSR arrays and write filtered data.

The output keeps all cells and copies obs/uns/layers/obsm/obsp/varm/varp while
filtering var and X columns.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import torch


def now() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def log(msg: str) -> None:
    print(f"[{now()}] {msg}", flush=True)


def decode_if_bytes(x: Any) -> str:
    if isinstance(x, bytes):
        return x.decode()
    return str(x)


def copy_attrs(src: Any, dst: Any) -> None:
    for k, v in src.attrs.items():
        dst.attrs[k] = v


def read_dataframe_index(group: h5py.Group) -> tuple[str, list[str]]:
    index_key = group.attrs.get("_index", "_index")
    if isinstance(index_key, bytes):
        index_key = index_key.decode()
    if index_key not in group:
        index_key = "_index" if "_index" in group else "index"
    vals = group[index_key][:]
    return index_key, [decode_if_bytes(v) for v in vals]


def copy_selected_dataframe_group(
    src: h5py.Group,
    dst_parent: h5py.Group,
    name: str,
    row_idx: np.ndarray,
) -> None:
    """Copy an AnnData dataframe-like group while subsetting rows."""
    dst = dst_parent.create_group(name)
    copy_attrs(src, dst)
    n_rows = len(src[read_dataframe_index(src)[0]])
    for key, obj in src.items():
        if isinstance(obj, h5py.Dataset):
            data = obj[row_idx]
            kwargs = {}
            if data.ndim > 0:
                kwargs["chunks"] = True
            dset = dst.create_dataset(key, data=data, dtype=obj.dtype, **kwargs)
            copy_attrs(obj, dset)
        elif isinstance(obj, h5py.Group):
            sub = dst.create_group(key)
            copy_attrs(obj, sub)
            for sk, sobj in obj.items():
                if isinstance(sobj, h5py.Dataset):
                    if sk == "codes" and sobj.shape and sobj.shape[0] == n_rows:
                        sdata = sobj[row_idx]
                    else:
                        sdata = sobj[:]
                    kwargs = {}
                    if getattr(sdata, "ndim", 0) > 0:
                        kwargs["chunks"] = True
                    sdset = sub.create_dataset(sk, data=sdata, dtype=sobj.dtype, **kwargs)
                    copy_attrs(sobj, sdset)
                elif isinstance(sobj, h5py.Group):
                    obj.file.copy(sobj, sub, name=sk)
        else:
            src.file.copy(obj, dst, name=key)


def copy_top_level_group(src: h5py.File, dst: h5py.File, key: str) -> None:
    if key in src:
        src.copy(src[key], dst, name=key)
    else:
        g = dst.create_group(key)
        g.attrs["encoding-type"] = "dict"
        g.attrs["encoding-version"] = "0.1.0"


def load_protein_gene_keys(path: Path) -> list[str]:
    log(f"loading protein embeddings: {path}")
    obj = torch.load(path, map_location="cpu", weights_only=False)
    if not isinstance(obj, dict):
        raise TypeError(f"Expected protein_embeddings.pt to be dict, got {type(obj)}")
    keys = [str(k) for k in obj.keys()]
    del obj
    log(f"protein embedding gene keys: {len(keys):,}")
    return keys


def make_keep_index(var_names: list[str], protein_keys: list[str]) -> tuple[np.ndarray, dict[str, Any]]:
    protein_set = set(protein_keys)
    keep_idx = np.array([i for i, g in enumerate(var_names) if g in protein_set], dtype=np.int64)
    matched = [var_names[i] for i in keep_idx]
    missing = sorted(protein_set - set(var_names))
    extra = sorted(set(var_names) - protein_set)
    summary = {
        "n_input_genes": len(var_names),
        "n_protein_embedding_keys": len(protein_keys),
        "n_matched_genes": len(matched),
        "n_protein_keys_missing_from_input": len(missing),
        "n_input_genes_not_in_protein_embeddings": len(extra),
        "first_20_matched_genes": matched[:20],
        "first_50_missing_protein_keys": missing[:50],
    }
    return keep_idx, summary


def count_kept_nnz(
    x: h5py.Group,
    col_map: np.ndarray,
    row_chunk: int,
    progress_every: int,
) -> tuple[np.ndarray, int]:
    src_indices = x["indices"]
    src_indptr = x["indptr"]
    n_obs = int(x.attrs["shape"][0])
    kept_counts = np.empty(n_obs, dtype=np.int64)
    total = 0
    t0 = time.time()
    for row_start in range(0, n_obs, row_chunk):
        row_end = min(n_obs, row_start + row_chunk)
        ptr = np.asarray(src_indptr[row_start : row_end + 1], dtype=np.int64)
        base = int(ptr[0])
        end = int(ptr[-1])
        indices = np.asarray(src_indices[base:end], dtype=np.int64)
        mapped = col_map[indices]
        mask = mapped >= 0
        local = ptr - base
        lengths = np.diff(local)
        counts = np.zeros(row_end - row_start, dtype=np.int64)
        nonempty = lengths > 0
        if mask.size and np.any(nonempty):
            counts[nonempty] = np.add.reduceat(mask.astype(np.int64, copy=False), local[:-1][nonempty])
        kept_counts[row_start:row_end] = counts
        total += int(counts.sum())

        chunk_i = row_start // row_chunk
        if chunk_i % progress_every == 0 or row_end == n_obs:
            elapsed = max(time.time() - t0, 1e-6)
            rate = row_end / elapsed
            log(f"count rows {row_end:,}/{n_obs:,} ({row_end/n_obs:.1%}); nnz_out={total:,}; {rate:,.0f} rows/s")
    return kept_counts, int(total)


def write_filtered_csr(
    src: h5py.File,
    dst: h5py.File,
    keep_idx: np.ndarray,
    kept_counts: np.ndarray,
    nnz_out: int,
    row_chunk: int,
    output_indices_dtype: str,
    progress_every: int,
) -> dict[str, Any]:
    x = src["X"]
    if x.attrs.get("encoding-type") != "csr_matrix":
        raise ValueError(f"Only CSR X is supported; X attrs={dict(x.attrs)}")

    n_obs, n_vars = [int(v) for v in x.attrs["shape"]]
    n_keep = int(len(keep_idx))
    col_map = np.full(n_vars, -1, dtype=np.int32)
    col_map[keep_idx] = np.arange(n_keep, dtype=np.int32)

    src_data = x["data"]
    src_indices = x["indices"]
    src_indptr = x["indptr"]

    if output_indices_dtype == "source":
        idx_dtype = src_indices.dtype
    elif output_indices_dtype == "int64":
        idx_dtype = np.int64
    elif output_indices_dtype == "int32":
        idx_dtype = np.int32
    else:
        raise ValueError(output_indices_dtype)

    out_x = dst.create_group("X")
    copy_attrs(x, out_x)
    out_x.attrs["shape"] = np.array([n_obs, n_keep], dtype=np.int64)

    data_chunk = (min(4_000_000, max(1024, nnz_out)),)
    indptr_chunk = (min(1_000_000, n_obs + 1),)
    out_data = out_x.create_dataset("data", shape=(nnz_out,), dtype=src_data.dtype, chunks=data_chunk)
    out_indices = out_x.create_dataset("indices", shape=(nnz_out,), dtype=idx_dtype, chunks=data_chunk)
    out_indptr = out_x.create_dataset("indptr", shape=(n_obs + 1,), dtype=np.int64, chunks=indptr_chunk)
    copy_attrs(src_data, out_data)
    copy_attrs(src_indices, out_indices)
    copy_attrs(src_indptr, out_indptr)

    out_indptr[0] = 0
    out_indptr[1:] = np.cumsum(kept_counts, dtype=np.int64)
    if int(out_indptr[-1]) != nnz_out:
        raise RuntimeError(f"indptr final {int(out_indptr[-1])} != nnz_out {nnz_out}")

    t0 = time.time()
    written = 0
    for row_start in range(0, n_obs, row_chunk):
        row_end = min(n_obs, row_start + row_chunk)
        ptr = np.asarray(src_indptr[row_start : row_end + 1], dtype=np.int64)
        base = int(ptr[0])
        end = int(ptr[-1])
        data = np.asarray(src_data[base:end])
        indices = np.asarray(src_indices[base:end], dtype=np.int64)
        mapped = col_map[indices]
        mask = mapped >= 0
        kept_n = int(mask.sum())
        if kept_n:
            write_start = int(out_indptr[row_start])
            write_end = write_start + kept_n
            out_data[write_start:write_end] = data[mask]
            out_indices[write_start:write_end] = mapped[mask].astype(idx_dtype, copy=False)
            written += kept_n

        chunk_i = row_start // row_chunk
        if chunk_i % progress_every == 0 or row_end == n_obs:
            elapsed = max(time.time() - t0, 1e-6)
            rate = row_end / elapsed
            log(f"write rows {row_end:,}/{n_obs:,} ({row_end/n_obs:.1%}); nnz_written={written:,}; {rate:,.0f} rows/s")

    return {
        "n_obs": n_obs,
        "n_vars_old": n_vars,
        "n_vars_new": n_keep,
        "nnz_old": int(src_data.shape[0]),
        "nnz_new": nnz_out,
        "output_indices_dtype": str(np.dtype(idx_dtype)),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="Raw/input h5ad path")
    ap.add_argument("--output", required=True, help="Output h5ad path")
    ap.add_argument("--protein-embeddings", required=True, help="SE protein_embeddings.pt")
    ap.add_argument("--row-chunk", type=int, default=300_000, help="Rows per CSR chunk; increase for speed if memory allows")
    ap.add_argument("--output-indices-dtype", default="int32", choices=["int32", "int64", "source"])
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--progress-every", type=int, default=1, help="Print progress every N chunks")
    args = ap.parse_args()

    input_path = Path(args.input)
    output_path = Path(args.output)
    protein_path = Path(args.protein_embeddings)
    if not input_path.exists():
        raise FileNotFoundError(input_path)
    if not protein_path.exists():
        raise FileNotFoundError(protein_path)
    if output_path.exists() and not args.overwrite:
        raise FileExistsError(f"Output exists: {output_path}. Use --overwrite to replace.")

    protein_keys = load_protein_gene_keys(protein_path)
    with h5py.File(input_path, "r") as src:
        if "X" not in src or src["X"].attrs.get("encoding-type") != "csr_matrix":
            raise ValueError(f"Only h5ad with CSR X is supported; got keys={list(src.keys())}")
        _, var_names = read_dataframe_index(src["var"])
        keep_idx, filter_summary = make_keep_index(var_names, protein_keys)
        n_obs, n_vars = [int(v) for v in src["X"].attrs["shape"]]
        col_map = np.full(n_vars, -1, dtype=np.int32)
        col_map[keep_idx] = np.arange(len(keep_idx), dtype=np.int32)
        summary = {
            "input": str(input_path),
            "output": str(output_path),
            "protein_embeddings": str(protein_path),
            "row_chunk": int(args.row_chunk),
            "dry_run": bool(args.dry_run),
            **filter_summary,
        }
        log(json.dumps(summary, indent=2))
        if args.dry_run:
            return

        output_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = output_path.with_suffix(output_path.suffix + ".partial")
        if tmp_path.exists():
            tmp_path.unlink()

        log("pass 1/2: count retained CSR nnz")
        kept_counts, nnz_out = count_kept_nnz(
            src["X"],
            col_map,
            row_chunk=args.row_chunk,
            progress_every=max(1, args.progress_every),
        )
        summary["nnz_new_estimated"] = nnz_out

        with h5py.File(tmp_path, "w") as dst:
            copy_attrs(src, dst)
            log("copy obs")
            copy_top_level_group(src, dst, "obs")
            log("copy uns/layers/obsm/obsp/varm/varp")
            for key in ["uns", "layers", "obsm", "obsp", "varm", "varp"]:
                copy_top_level_group(src, dst, key)
            log("copy filtered var")
            copy_selected_dataframe_group(src["var"], dst, "var", keep_idx)
            log("pass 2/2: write filtered CSR X")
            x_summary = write_filtered_csr(
                src,
                dst,
                keep_idx=keep_idx,
                kept_counts=kept_counts,
                nnz_out=nnz_out,
                row_chunk=args.row_chunk,
                output_indices_dtype=args.output_indices_dtype,
                progress_every=max(1, args.progress_every),
            )
            summary.update(x_summary)
            meta = dst.require_group("uns").require_group("se_protein_filter_summary")
            meta.attrs["encoding-type"] = "dict"
            meta.attrs["encoding-version"] = "0.1.0"
            meta.attrs["summary_json"] = json.dumps(summary)

        if output_path.exists():
            output_path.unlink()
        tmp_path.rename(output_path)

    summary_path = output_path.parent / "extract_to_se_protein_gene_space_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2))
    matched_path = output_path.parent / "matched_se_protein_genes.txt"
    matched_path.write_text("\\n".join([var_names[i] for i in keep_idx]) + "\\n")
    log(f"done output={output_path}")
    log(f"summary={summary_path}")
    log(f"matched genes={matched_path}")


if __name__ == "__main__":
    main()
