#!/usr/bin/env python3
"""Split a sparse CSR h5ad by a categorical obs column without loading X fully."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import h5py
import numpy as np


def log(msg: str) -> None:
    from datetime import datetime

    print(f"[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def safe_name(value: str) -> str:
    value = value.strip().replace("/", "_")
    value = re.sub(r"[^A-Za-z0-9._+-]+", "_", value)
    value = re.sub(r"_+", "_", value).strip("_")
    return value or "empty"


def decode_array(values) -> list[str]:
    out = []
    for x in values:
        if isinstance(x, bytes):
            out.append(x.decode())
        else:
            out.append(str(x))
    return out


def contiguous_runs(mask: np.ndarray) -> list[tuple[int, int]]:
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    breaks = np.flatnonzero(idx[1:] != idx[:-1] + 1) + 1
    starts = np.r_[idx[0], idx[breaks]]
    ends = np.r_[idx[breaks - 1] + 1, idx[-1] + 1]
    return list(zip(starts.astype(np.int64), ends.astype(np.int64)))


def make_chunks(src: h5py.Dataset, shape: tuple[int, ...]) -> tuple[int, ...] | None:
    if src.chunks is None:
        return None
    chunks = []
    for c, s in zip(src.chunks, shape):
        chunks.append(max(1, min(int(c), int(s))))
    return tuple(chunks)


def create_like_dataset(
    dst_parent: h5py.Group,
    name: str,
    src: h5py.Dataset,
    shape: tuple[int, ...],
) -> h5py.Dataset:
    kwargs = {}
    chunks = make_chunks(src, shape)
    if chunks is not None:
        kwargs["chunks"] = chunks
    if src.compression is not None:
        kwargs["compression"] = src.compression
        kwargs["compression_opts"] = src.compression_opts
    if src.shuffle:
        kwargs["shuffle"] = src.shuffle
    if src.fletcher32:
        kwargs["fletcher32"] = src.fletcher32
    ds = dst_parent.create_dataset(name, shape=shape, dtype=src.dtype, **kwargs)
    for k, v in src.attrs.items():
        ds.attrs[k] = v
    return ds


def copy_attrs(src, dst) -> None:
    for k, v in src.attrs.items():
        dst.attrs[k] = v


def write_1d_subset(src: h5py.Dataset, dst: h5py.Dataset, runs: list[tuple[int, int]]) -> None:
    pos = 0
    for start, end in runs:
        n = end - start
        dst[pos : pos + n] = src[start:end]
        pos += n


def copy_dataset_subset_first_axis(
    src: h5py.Dataset,
    dst_parent: h5py.Group,
    name: str,
    runs: list[tuple[int, int]],
    n_out: int,
) -> None:
    if len(src.shape) == 0:
        ds = dst_parent.create_dataset(name, data=src[()])
        copy_attrs(src, ds)
        return

    out_shape = (n_out,) + tuple(src.shape[1:])
    dst = create_like_dataset(dst_parent, name, src, out_shape)
    pos = 0
    for start, end in runs:
        n = end - start
        dst[pos : pos + n, ...] = src[start:end, ...]
        pos += n


def copy_node(
    src_obj,
    dst_parent: h5py.Group,
    name: str,
    runs: list[tuple[int, int]] | None,
    n_obs: int,
    n_out: int,
) -> None:
    if isinstance(src_obj, h5py.Dataset):
        if runs is not None and len(src_obj.shape) >= 1 and src_obj.shape[0] == n_obs:
            copy_dataset_subset_first_axis(src_obj, dst_parent, name, runs, n_out)
        else:
            src_obj.file.copy(src_obj, dst_parent, name=name)
        return

    dst_grp = dst_parent.create_group(name)
    copy_attrs(src_obj, dst_grp)

    is_categorical = src_obj.attrs.get("encoding-type") == "categorical"
    if is_categorical and "codes" in src_obj and "categories" in src_obj:
        src_obj.file.copy(src_obj["categories"], dst_grp, name="categories")
        copy_dataset_subset_first_axis(src_obj["codes"], dst_grp, "codes", runs, n_out)
        for child in src_obj.keys():
            if child not in {"categories", "codes"}:
                copy_node(src_obj[child], dst_grp, child, runs, n_obs, n_out)
        return

    for child in src_obj.keys():
        copy_node(src_obj[child], dst_grp, child, runs, n_obs, n_out)


def copy_csr_x(
    src_f: h5py.File,
    dst_f: h5py.File,
    runs: list[tuple[int, int]],
    n_out: int,
    preload_csr: bool = False,
) -> int:
    src_x = src_f["X"]
    if not isinstance(src_x, h5py.Group) or src_x.attrs.get("encoding-type") != "csr_matrix":
        raise ValueError("Only CSR-encoded X is supported by this splitter.")

    src_indptr = src_x["indptr"]
    src_data = src_x["data"]
    src_indices = src_x["indices"]
    n_vars = int(src_x.attrs["shape"][1])

    if preload_csr:
        estimated_gib = (
            src_data.size * src_data.dtype.itemsize
            + src_indices.size * src_indices.dtype.itemsize
            + src_indptr.size * src_indptr.dtype.itemsize
        ) / (1024**3)
        log(f"preload CSR arrays start estimated_gib={estimated_gib:.2f}")
        data_arr = src_data[:]
        indices_arr = src_indices[:]
        indptr_arr = src_indptr[:]
        log("preload CSR arrays done")
    else:
        data_arr = indices_arr = indptr_arr = None

    total_nnz = 0
    for start, end in runs:
        if preload_csr:
            total_nnz += int(indptr_arr[end]) - int(indptr_arr[start])
        else:
            total_nnz += int(src_indptr[end]) - int(src_indptr[start])

    dst_x = dst_f.create_group("X")
    copy_attrs(src_x, dst_x)
    dst_x.attrs["shape"] = np.array([n_out, n_vars], dtype=np.int64)

    dst_data = create_like_dataset(dst_x, "data", src_data, (total_nnz,))
    dst_indices = create_like_dataset(dst_x, "indices", src_indices, (total_nnz,))
    dst_indptr = create_like_dataset(dst_x, "indptr", src_indptr, (n_out + 1,))

    dst_indptr[0] = 0
    out_row = 0
    out_nnz = 0
    for start, end in runs:
        if preload_csr:
            local_indptr = indptr_arr[start : end + 1]
        else:
            local_indptr = src_indptr[start : end + 1]
        src_nnz_start = int(local_indptr[0])
        src_nnz_end = int(local_indptr[-1])
        run_nnz = src_nnz_end - src_nnz_start
        run_rows = end - start

        if run_nnz:
            if preload_csr:
                dst_data[out_nnz : out_nnz + run_nnz] = data_arr[src_nnz_start:src_nnz_end]
                dst_indices[out_nnz : out_nnz + run_nnz] = indices_arr[src_nnz_start:src_nnz_end]
            else:
                dst_data[out_nnz : out_nnz + run_nnz] = src_data[src_nnz_start:src_nnz_end]
                dst_indices[out_nnz : out_nnz + run_nnz] = src_indices[src_nnz_start:src_nnz_end]
        dst_indptr[out_row + 1 : out_row + run_rows + 1] = (
            local_indptr[1:] - src_nnz_start + out_nnz
        )

        out_row += run_rows
        out_nnz += run_nnz

    return total_nnz


def split_one(
    input_path: Path,
    out_root: Path,
    split_col: str,
    output_name: str,
    values: list[str] | None,
    preload_csr: bool = False,
) -> list[dict]:
    rows = []
    log(f"open source: {input_path}")
    with h5py.File(input_path, "r") as src:
        n_obs = int(src["X"].attrs["shape"][0])
        cat_node = src[f"obs/{split_col}"]
        if cat_node.attrs.get("encoding-type") != "categorical":
            raise ValueError(f"obs/{split_col} is not categorical")
        categories = decode_array(cat_node["categories"][:])
        codes = cat_node["codes"][:]
        selected_values = values or categories

        for value in selected_values:
            if value not in categories:
                raise ValueError(f"value {value!r} not found in {split_col}; available={categories}")

        for value in selected_values:
            code = categories.index(value)
            mask = codes == code
            runs = contiguous_runs(mask)
            n_out = int(mask.sum())
            out_dir = out_root / safe_name(value)
            out_path = out_dir / output_name
            tmp_path = out_dir / f"{output_name}.part"
            out_dir.mkdir(parents=True, exist_ok=True)
            if out_path.exists():
                raise FileExistsError(f"destination already exists: {out_path}")
            if tmp_path.exists():
                tmp_path.unlink()

            log(f"split value={value!r} rows={n_out} runs={len(runs)} output={out_path}")
            with h5py.File(tmp_path, "w") as dst:
                copy_attrs(src, dst)
                total_nnz = copy_csr_x(src, dst, runs, n_out, preload_csr=preload_csr)
                for key in src.keys():
                    if key == "X":
                        continue
                    if key == "obs":
                        copy_node(src[key], dst, key, runs, n_obs, n_out)
                    elif key == "obsm":
                        copy_node(src[key], dst, key, runs, n_obs, n_out)
                    else:
                        src.copy(src[key], dst, name=key)

            tmp_path.rename(out_path)
            size = out_path.stat().st_size
            row = {
                "value": value,
                "safe_name": safe_name(value),
                "output": str(out_path),
                "rows": n_out,
                "runs": len(runs),
                "nnz": total_nnz,
                "size_bytes": size,
            }
            rows.append(row)
            log(f"done value={value!r} size_gib={size / (1024**3):.2f} nnz={total_nnz}")

    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--out-root", required=True, type=Path)
    parser.add_argument("--split-col", default="cell_type")
    parser.add_argument("--output-name", required=True)
    parser.add_argument("--values", nargs="*", default=None)
    parser.add_argument("--manifest-name", default=None)
    parser.add_argument(
        "--preload-csr",
        action="store_true",
        help="Preload X/data, X/indices, and X/indptr into memory before writing splits. Faster but uses much more RAM.",
    )
    args = parser.parse_args()

    rows = split_one(
        args.input,
        args.out_root,
        args.split_col,
        args.output_name,
        args.values,
        preload_csr=args.preload_csr,
    )
    manifest = args.out_root / (args.manifest_name or f"{Path(args.output_name).stem}_split_manifest.json")
    manifest.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    log(f"manifest={manifest}")


if __name__ == "__main__":
    main()
