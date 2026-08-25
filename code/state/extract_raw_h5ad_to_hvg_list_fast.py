#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import h5py
import numpy as np


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Fast column-filter a raw-count h5ad CSR matrix to a gene list from another h5ad. "
            "This preserves raw counts in .X and does not normalize/log-transform."
        )
    )
    p.add_argument("--input", required=True, help="Input raw h5ad with CSR .X.")
    p.add_argument("--hvg-source", required=True, help="h5ad whose var_names define the output gene order.")
    p.add_argument("--output", required=True, help="Output h5ad containing only the selected genes.")
    p.add_argument("--chunk-rows", type=int, default=65536, help="Rows per CSR extraction chunk. Increase when RAM is available.")
    p.add_argument("--append-chunk-elems", type=int, default=8388608, help="HDF5 chunk length for X/data and X/indices.")
    p.add_argument("--indices-dtype", choices=["int32", "int64"], default="int32", help="Output CSR indices dtype.")
    p.add_argument("--compression", choices=["none", "lzf", "gzip"], default="none")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--summary", default="", help="Optional JSON summary path.")
    return p.parse_args()


def decode_array(values: np.ndarray) -> list[str]:
    out = []
    for value in values:
        if isinstance(value, bytes):
            out.append(value.decode("utf-8"))
        else:
            out.append(str(value))
    return out


def read_var_names(f: h5py.File) -> list[str]:
    if "var" not in f or "_index" not in f["var"]:
        raise KeyError("Expected h5ad var/_index dataset.")
    return decode_array(f["var"]["_index"][()])


def write_string_dataset(group: h5py.Group, name: str, values: list[str], attrs: dict | None = None) -> None:
    dtype = h5py.string_dtype(encoding="utf-8")
    ds = group.create_dataset(name, data=np.asarray(values, dtype=object), dtype=dtype)
    if attrs:
        for key, value in attrs.items():
            ds.attrs[key] = value


def copy_attrs(src: h5py.AttributeManager, dst: h5py.AttributeManager) -> None:
    for key, value in src.items():
        dst[key] = value


def make_empty_dict_group(parent: h5py.Group, name: str) -> h5py.Group:
    g = parent.create_group(name)
    g.attrs["encoding-type"] = "dict"
    g.attrs["encoding-version"] = "0.1.0"
    return g


def copy_or_empty_group(src: h5py.File, dst: h5py.File, name: str) -> None:
    if name in src:
        src.copy(src[name], dst, name=name)
    else:
        make_empty_dict_group(dst, name)


def subset_var(src_var: h5py.Group, dst: h5py.File, positions: np.ndarray, selected_genes: list[str]) -> None:
    dst_var = dst.create_group("var")
    copy_attrs(src_var.attrs, dst_var.attrs)
    if "_index" not in dst_var.attrs:
        dst_var.attrs["_index"] = "_index"

    for key, item in src_var.items():
        if key == "_index":
            attrs = dict(item.attrs)
            write_string_dataset(dst_var, "_index", selected_genes, attrs=attrs)
            continue

        if isinstance(item, h5py.Dataset):
            arr = item[()]
            if arr.shape and arr.shape[0] == len(src_var["_index"]):
                arr = arr[positions]
            ds = dst_var.create_dataset(key, data=arr)
            copy_attrs(item.attrs, ds.attrs)
        elif isinstance(item, h5py.Group):
            # Most var fields here are plain arrays. If a categorical field appears,
            # keep it only when its codes are gene-length.
            g = dst_var.create_group(key)
            copy_attrs(item.attrs, g.attrs)
            for subkey, subitem in item.items():
                if isinstance(subitem, h5py.Dataset):
                    arr = subitem[()]
                    if arr.shape and arr.shape[0] == len(src_var["_index"]):
                        arr = arr[positions]
                    ds = g.create_dataset(subkey, data=arr)
                    copy_attrs(subitem.attrs, ds.attrs)
                else:
                    item.copy(subitem, g, name=subkey)


def main() -> None:
    args = parse_args()
    in_path = Path(args.input)
    hvg_path = Path(args.hvg_source)
    out_path = Path(args.output)
    summary_path = Path(args.summary) if args.summary else out_path.with_suffix(out_path.suffix + ".summary.json")

    if not in_path.exists():
        raise FileNotFoundError(in_path)
    if not hvg_path.exists():
        raise FileNotFoundError(hvg_path)
    if out_path.exists() and not args.overwrite:
        raise FileExistsError(f"Output exists; pass --overwrite to replace: {out_path}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".tmp")
    if tmp_path.exists():
        tmp_path.unlink()

    compression = None if args.compression == "none" else args.compression
    out_indices_dtype = np.int32 if args.indices_dtype == "int32" else np.int64

    with h5py.File(hvg_path, "r") as f_hvg:
        selected_genes = read_var_names(f_hvg)

    with h5py.File(in_path, "r") as src:
        if "X" not in src or not isinstance(src["X"], h5py.Group):
            raise ValueError("Input .X must be a CSR matrix group.")
        x = src["X"]
        if x.attrs.get("encoding-type", "") != "csr_matrix":
            raise ValueError(f"Input .X encoding-type must be csr_matrix, got {x.attrs.get('encoding-type')!r}")

        shape = tuple(int(v) for v in x.attrs["shape"])
        n_obs, n_vars = shape
        raw_genes = read_var_names(src)
        gene_to_pos = {gene: i for i, gene in enumerate(raw_genes)}
        missing = [gene for gene in selected_genes if gene not in gene_to_pos]
        if missing:
            raise ValueError(f"{len(missing)} selected genes are missing from input. First few: {missing[:10]}")
        positions = np.asarray([gene_to_pos[gene] for gene in selected_genes], dtype=np.int64)

        lut = np.full(n_vars, -1, dtype=np.int32)
        lut[positions] = np.arange(len(selected_genes), dtype=np.int32)

        in_data = x["data"]
        in_indices = x["indices"]
        in_indptr = x["indptr"][()]
        if in_indptr.shape[0] != n_obs + 1:
            raise ValueError("CSR indptr length does not match X shape.")

        print(f"Input: {in_path}", flush=True)
        print(f"HVG source: {hvg_path}", flush=True)
        print(f"Output: {out_path}", flush=True)
        print(f"n_obs={n_obs:,}, input_n_vars={n_vars:,}, output_n_vars={len(selected_genes):,}", flush=True)
        print(f"input nnz={int(in_indptr[-1]):,}", flush=True)
        print(f"chunk_rows={args.chunk_rows:,}, compression={args.compression}", flush=True)

        with h5py.File(tmp_path, "w") as dst:
            copy_attrs(src.attrs, dst.attrs)
            dst.attrs["encoding-type"] = src.attrs.get("encoding-type", "anndata")
            dst.attrs["encoding-version"] = src.attrs.get("encoding-version", "0.1.0")

            src.copy(src["obs"], dst, name="obs")
            subset_var(src["var"], dst, positions, selected_genes)
            copy_or_empty_group(src, dst, "uns")
            make_empty_dict_group(dst, "layers")
            make_empty_dict_group(dst, "obsm")
            make_empty_dict_group(dst, "obsp")
            make_empty_dict_group(dst, "varm")
            make_empty_dict_group(dst, "varp")

            xout = dst.create_group("X")
            xout.attrs["encoding-type"] = "csr_matrix"
            xout.attrs["encoding-version"] = "0.1.0"
            xout.attrs["shape"] = np.asarray([n_obs, len(selected_genes)], dtype=np.int64)

            data_out = xout.create_dataset(
                "data",
                shape=(0,),
                maxshape=(None,),
                dtype=in_data.dtype,
                chunks=(args.append_chunk_elems,),
                compression=compression,
            )
            indices_out = xout.create_dataset(
                "indices",
                shape=(0,),
                maxshape=(None,),
                dtype=out_indices_dtype,
                chunks=(args.append_chunk_elems,),
                compression=compression,
            )
            indptr_out = xout.create_dataset(
                "indptr",
                shape=(n_obs + 1,),
                dtype=np.int64,
                chunks=(min(n_obs + 1, 1_000_000),),
                compression=compression,
            )

            indptr_out[0] = 0
            out_nnz = 0
            t0 = time.time()
            last_report = t0

            for row_start in range(0, n_obs, args.chunk_rows):
                row_end = min(n_obs, row_start + args.chunk_rows)
                nnz_start = int(in_indptr[row_start])
                nnz_end = int(in_indptr[row_end])
                rel_indptr = in_indptr[row_start : row_end + 1] - nnz_start

                data_chunk = in_data[nnz_start:nnz_end]
                idx_chunk = in_indices[nnz_start:nnz_end]
                mapped = lut[idx_chunk]
                keep = mapped >= 0

                out_data = data_chunk[keep]
                out_idx = mapped[keep].astype(out_indices_dtype, copy=False)

                # Compute output row counts using a prefix sum over kept input entries.
                prefix = np.empty(keep.size + 1, dtype=np.int64)
                prefix[0] = 0
                np.cumsum(keep, dtype=np.int64, out=prefix[1:])
                counts = prefix[rel_indptr[1:]] - prefix[rel_indptr[:-1]]
                chunk_indptr = np.empty(counts.size, dtype=np.int64)
                np.cumsum(counts, dtype=np.int64, out=chunk_indptr)
                chunk_indptr += out_nnz
                indptr_out[row_start + 1 : row_end + 1] = chunk_indptr

                new_nnz = out_nnz + out_data.size
                data_out.resize((new_nnz,))
                indices_out.resize((new_nnz,))
                data_out[out_nnz:new_nnz] = out_data
                indices_out[out_nnz:new_nnz] = out_idx
                out_nnz = new_nnz

                now = time.time()
                if row_end == n_obs or now - last_report >= 30:
                    rate = row_end / max(now - t0, 1e-9)
                    print(
                        f"[copy X] rows {row_end:,}/{n_obs:,} "
                        f"({row_end / n_obs * 100:.1f}%), out_nnz={out_nnz:,}, "
                        f"{rate:,.0f} rows/s",
                        flush=True,
                    )
                    last_report = now

            data_out.resize((out_nnz,))
            indices_out.resize((out_nnz,))
            indptr_out[n_obs] = out_nnz

    os.replace(tmp_path, out_path)
    summary = {
        "input_h5ad": str(in_path),
        "hvg_source_h5ad": str(hvg_path),
        "output_h5ad": str(out_path),
        "n_obs": int(n_obs),
        "input_n_vars": int(n_vars),
        "output_n_vars": int(len(selected_genes)),
        "input_nnz": int(in_indptr[-1]),
        "output_nnz": int(out_nnz),
        "x_encoding": "csr_matrix",
        "x_data_dtype": str(in_data.dtype),
        "x_indices_dtype": args.indices_dtype,
        "compression": None if args.compression == "none" else args.compression,
        "chunk_rows": int(args.chunk_rows),
        "note": "Output .X preserves raw counts for selected HVG genes; no normalization/log1p is applied.",
    }
    with summary_path.open("w") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")
    print(f"Wrote: {out_path}", flush=True)
    print(f"Wrote: {summary_path}", flush=True)


if __name__ == "__main__":
    main()
