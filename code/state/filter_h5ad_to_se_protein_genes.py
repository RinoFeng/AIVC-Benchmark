#!/usr/bin/env python3
"""Filter a large h5ad to genes present in State Encoder protein_embeddings.pt.

This script is designed for large AnnData files. It does not load the full X
matrix into memory. It copies obs/uns and selected obsm keys, filters var rows,
and rewrites X as CSR with only selected genes.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from typing import Iterable

import h5py
import numpy as np
import torch


def decode_if_bytes(x):
    if isinstance(x, bytes):
        return x.decode()
    return str(x)


def read_var_names(h5: h5py.File) -> list[str]:
    var = h5["var"]
    index_key = var.attrs.get("_index", "_index")
    if isinstance(index_key, bytes):
        index_key = index_key.decode()
    if index_key not in var:
        index_key = "_index"
    vals = var[index_key][:]
    return [decode_if_bytes(v) for v in vals]


def copy_attrs(src, dst) -> None:
    for k, v in src.attrs.items():
        dst.attrs[k] = v


def copy_selected_dataframe_group(src: h5py.Group, dst_parent: h5py.Group, name: str, row_idx: np.ndarray) -> None:
    dst = dst_parent.create_group(name)
    copy_attrs(src, dst)
    for key, obj in src.items():
        if isinstance(obj, h5py.Dataset):
            data = obj[row_idx]
            dset = dst.create_dataset(key, data=data, dtype=obj.dtype, compression=obj.compression, chunks=True if data.ndim > 0 else None)
            copy_attrs(obj, dset)
        elif isinstance(obj, h5py.Group):
            # Handles common AnnData categorical layout: group with categories + codes.
            sub = dst.create_group(key)
            copy_attrs(obj, sub)
            for sk, sobj in obj.items():
                if isinstance(sobj, h5py.Dataset):
                    if sk == "codes" and sobj.shape and sobj.shape[0] == len(src[src.attrs.get("_index", "_index")]):
                        sdata = sobj[row_idx]
                    else:
                        sdata = sobj[:]
                    sdset = sub.create_dataset(sk, data=sdata, dtype=sobj.dtype, compression=sobj.compression, chunks=True if getattr(sdata, 'ndim', 0) > 0 else None)
                    copy_attrs(sobj, sdset)
                elif isinstance(sobj, h5py.Group):
                    obj.file.copy(sobj, sub, name=sk)
        else:
            src.file.copy(obj, dst, name=key)


def copy_group_if_exists(src: h5py.File, dst: h5py.File, key: str) -> None:
    if key in src:
        src.copy(src[key], dst, name=key)


def copy_obsm_keys(src: h5py.File, dst: h5py.File, keys: Iterable[str]) -> None:
    obsm = dst.create_group("obsm")
    if "obsm" in src:
        copy_attrs(src["obsm"], obsm)
    for key in keys:
        if "obsm" not in src or key not in src["obsm"]:
            raise KeyError(f"obsm key {key!r} not found in input h5ad")
        src.copy(src["obsm"][key], obsm, name=key)


def create_empty_group_with_attrs(dst: h5py.File, key: str, src: h5py.File | None = None) -> None:
    g = dst.create_group(key)
    if src is not None and key in src:
        copy_attrs(src[key], g)
    else:
        g.attrs["encoding-type"] = "dict"
        g.attrs["encoding-version"] = "0.1.0"


def filter_csr_x(src: h5py.File, dst: h5py.File, keep_idx: np.ndarray, row_chunk: int) -> dict:
    x = src["X"]
    attrs = dict(x.attrs)
    if attrs.get("encoding-type") != "csr_matrix":
        raise ValueError(f"Only CSR X is supported by this script; got X attrs={attrs}")

    old_shape = tuple(int(v) for v in attrs["shape"])
    n_obs, n_vars = old_shape
    n_keep = int(len(keep_idx))

    col_map = np.full(n_vars, -1, dtype=np.int32)
    col_map[keep_idx] = np.arange(n_keep, dtype=np.int32)

    src_data = x["data"]
    src_indices = x["indices"]
    src_indptr = x["indptr"]

    out_x = dst.create_group("X")
    copy_attrs(x, out_x)
    out_x.attrs["shape"] = np.array([n_obs, n_keep], dtype=np.int64)

    data_chunks = (min(1_000_000, max(1024, len(src_data))),)
    out_data = out_x.create_dataset(
        "data",
        shape=(0,),
        maxshape=(None,),
        dtype=src_data.dtype,
        chunks=data_chunks,
    )
    out_indices = out_x.create_dataset(
        "indices",
        shape=(0,),
        maxshape=(None,),
        dtype=src_indices.dtype,
        chunks=data_chunks,
    )
    out_indptr = out_x.create_dataset(
        "indptr",
        shape=(n_obs + 1,),
        dtype=src_indptr.dtype,
        chunks=(min(1_000_000, n_obs + 1),),
    )
    copy_attrs(src_data, out_data)
    copy_attrs(src_indices, out_indices)
    copy_attrs(src_indptr, out_indptr)

    out_indptr[0] = 0
    nnz_out = 0

    for row_start in range(0, n_obs, row_chunk):
        row_end = min(n_obs, row_start + row_chunk)
        ptr = np.asarray(src_indptr[row_start : row_end + 1], dtype=np.int64)
        base = int(ptr[0])
        end = int(ptr[-1])
        data = np.asarray(src_data[base:end])
        indices = np.asarray(src_indices[base:end], dtype=np.int64)

        mapped = col_map[indices]
        mask = mapped >= 0
        kept_data = data[mask]
        kept_indices = mapped[mask].astype(src_indices.dtype, copy=False)

        # Count kept entries per row without materializing a row id for every nnz.
        local_indptr = np.empty(row_end - row_start + 1, dtype=np.int64)
        local_indptr[0] = 0
        write_pos = 0
        old_local = ptr - base
        for i in range(row_end - row_start):
            s = int(old_local[i])
            e = int(old_local[i + 1])
            write_pos += int(mask[s:e].sum())
            local_indptr[i + 1] = write_pos

        if kept_data.size:
            new_nnz = nnz_out + int(kept_data.size)
            out_data.resize((new_nnz,))
            out_indices.resize((new_nnz,))
            out_data[nnz_out:new_nnz] = kept_data
            out_indices[nnz_out:new_nnz] = kept_indices
            nnz_out = new_nnz

        # local_indptr is cumulative inside chunk; convert to absolute CSR indptr.
        out_indptr[row_start + 1 : row_end + 1] = (nnz_out - local_indptr[-1]) + local_indptr[1:]

        if row_start == 0 or row_end == n_obs or (row_start // row_chunk) % 10 == 0:
            print(f"[X] rows {row_start:,}-{row_end:,} / {n_obs:,}; nnz_out={nnz_out:,}", flush=True)

    return {"n_obs": n_obs, "n_vars_old": n_vars, "n_vars_new": n_keep, "nnz_new": int(nnz_out)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="Input h5ad path")
    ap.add_argument("--output", required=True, help="Output filtered h5ad path")
    ap.add_argument("--protein-embeddings", required=True, help="SE protein_embeddings.pt")
    ap.add_argument("--obsm-keys", default="X_state", help="Comma-separated obsm keys to copy")
    ap.add_argument("--row-chunk", type=int, default=20000, help="Number of rows per CSR filtering chunk")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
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

    print(f"[load] protein embeddings: {protein_path}", flush=True)
    protein_obj = torch.load(protein_path, map_location="cpu", weights_only=False)
    if not isinstance(protein_obj, dict):
        raise TypeError("Expected protein_embeddings.pt to be a dict keyed by gene symbol")
    protein_genes = set(map(str, protein_obj.keys()))
    del protein_obj
    print(f"[load] protein genes: {len(protein_genes):,}", flush=True)

    with h5py.File(input_path, "r") as src:
        var_names = read_var_names(src)
        keep_idx = np.array([i for i, g in enumerate(var_names) if g in protein_genes], dtype=np.int64)
        keep_genes = [var_names[i] for i in keep_idx]
        summary = {
            "input": str(input_path),
            "output": str(output_path),
            "protein_embeddings": str(protein_path),
            "n_input_genes": len(var_names),
            "n_protein_embedding_genes": len(protein_genes),
            "n_matched_genes": len(keep_idx),
            "first_10_matched_genes": keep_genes[:10],
            "obsm_keys": [x.strip() for x in args.obsm_keys.split(",") if x.strip()],
        }
        print(json.dumps(summary, indent=2), flush=True)
        if args.dry_run:
            return

        output_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = output_path.with_suffix(output_path.suffix + ".partial")
        if tmp_path.exists():
            tmp_path.unlink()

        with h5py.File(tmp_path, "w") as dst:
            copy_attrs(src, dst)
            print("[copy] obs", flush=True)
            copy_group_if_exists(src, dst, "obs")
            print("[copy] uns", flush=True)
            copy_group_if_exists(src, dst, "uns")
            print("[copy] obsm selected keys", flush=True)
            copy_obsm_keys(src, dst, summary["obsm_keys"])
            print("[copy] var filtered", flush=True)
            copy_selected_dataframe_group(src["var"], dst, "var", keep_idx)
            create_empty_group_with_attrs(dst, "layers", src)
            create_empty_group_with_attrs(dst, "obsp", src)
            create_empty_group_with_attrs(dst, "varm", src)
            create_empty_group_with_attrs(dst, "varp", src)
            print("[filter] X CSR", flush=True)
            x_summary = filter_csr_x(src, dst, keep_idx, args.row_chunk)
            summary.update(x_summary)
            meta = dst.require_group("uns").require_group("se_protein_filter_summary")
            meta.attrs["encoding-type"] = "dict"
            meta.attrs["encoding-version"] = "0.1.0"
            meta.attrs["summary_json"] = json.dumps(summary)

        if output_path.exists():
            output_path.unlink()
        tmp_path.rename(output_path)

    summary_path = output_path.parent / "filter_to_se_protein_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2))
    print(f"[done] wrote {output_path}", flush=True)
    print(f"[done] summary {summary_path}", flush=True)


if __name__ == "__main__":
    main()
