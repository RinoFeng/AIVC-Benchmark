#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import shutil
import time
from pathlib import Path

os.environ.setdefault("TMPDIR", "/data/zyfeng/State/tmp")
os.environ.setdefault("MPLCONFIGDIR", "/data/zyfeng/State/tmp/matplotlib_cache")
os.environ.setdefault("NUMBA_CACHE_DIR", "/data/zyfeng/State/tmp/numba_cache")
for _p in (os.environ["TMPDIR"], os.environ["MPLCONFIGDIR"], os.environ["NUMBA_CACHE_DIR"]):
    os.makedirs(_p, exist_ok=True)

import anndata as ad
import h5py
import numpy as np
from anndata._io.specs import write_elem


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stream-sort a large h5ad by obs columns without materializing X/obsm.")
    p.add_argument("--input", required=True, help="Input h5ad")
    p.add_argument("--output", required=True, help="Output sorted h5ad")
    p.add_argument("--sort-cols", default="donor,cytokine", help="Comma-separated obs columns")
    p.add_argument("--obsm-keys", default="X_state", help="Comma-separated obsm keys to reorder. Empty disables obsm copy.")
    p.add_argument("--row-chunk", type=int, default=20000, help="Rows per chunk for obsm/X streaming")
    p.add_argument("--csr-row-chunk", type=int, default=50000, help="Rows per CSR append chunk")
    p.add_argument("--data-chunk", type=int, default=1000000, help="HDF5 chunk length for CSR data/indices")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--dry-run", action="store_true", help="Only compute sort summary")
    return p.parse_args()


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def compute_order(adata: ad.AnnData, sort_cols: list[str]) -> np.ndarray:
    obs = adata.obs
    missing = [c for c in sort_cols if c not in obs.columns]
    if missing:
        raise KeyError(f"Missing obs sort columns: {missing}")
    keys = [np.arange(adata.n_obs, dtype=np.int64)]
    for col in reversed(sort_cols):
        codes, _ = obs[col].astype(str).factorize(sort=True)
        keys.append(codes.astype(np.int64, copy=False))
    # np.lexsort uses last key as primary. keys = row_idx tie-breaker, reversed sort cols.
    return np.lexsort(tuple(keys))


def copy_root_attrs(src: h5py.File, dst: h5py.File, n_obs: int, n_vars: int) -> None:
    for k, v in src.attrs.items():
        dst.attrs[k] = v
    dst.attrs["encoding-type"] = src.attrs.get("encoding-type", "anndata")
    dst.attrs["encoding-version"] = src.attrs.get("encoding-version", "0.1.0")


def write_metadata(src_adata: ad.AnnData, dst: h5py.File, order: np.ndarray) -> None:
    log("writing obs/var/uns metadata")
    write_elem(dst, "obs", src_adata.obs.iloc[order].copy())
    write_elem(dst, "var", src_adata.var.copy())
    write_elem(dst, "uns", src_adata.uns.copy())
    # Preserve raw only if present and small enough to be represented by normal writer.
    if src_adata.raw is not None:
        write_elem(dst, "raw", src_adata.raw.to_adata())


def append_dataset(ds: h5py.Dataset, values: np.ndarray, cursor: int) -> int:
    if values.size == 0:
        return cursor
    new_cursor = cursor + values.shape[0]
    ds.resize((new_cursor,))
    ds[cursor:new_cursor] = values
    return new_cursor


def contiguous_runs(rows: np.ndarray):
    if rows.size == 0:
        return
    start = int(rows[0])
    prev = start
    for x in rows[1:]:
        x = int(x)
        if x == prev + 1:
            prev = x
            continue
        yield start, prev + 1
        start = prev = x
    yield start, prev + 1


def write_csr_x(src: h5py.File, dst: h5py.File, order: np.ndarray, csr_row_chunk: int, data_chunk: int) -> None:
    if "X" not in src:
        raise KeyError("Input h5ad has no X")
    x = src["X"]
    if not isinstance(x, h5py.Group) or x.attrs.get("encoding-type") not in {"csr_matrix", b"csr_matrix"}:
        raise NotImplementedError("This sorter currently supports CSR X only")

    n_obs = int(x.attrs["shape"][0])
    n_vars = int(x.attrs["shape"][1])
    log(f"streaming X CSR n_obs={n_obs} n_vars={n_vars}")

    out = dst.create_group("X")
    for k, v in x.attrs.items():
        out.attrs[k] = v
    out.attrs["shape"] = np.array([n_obs, n_vars], dtype=np.int64)

    src_data = x["data"]
    src_indices = x["indices"]
    src_indptr = x["indptr"]

    out_data = out.create_dataset(
        "data", shape=(0,), maxshape=(None,), dtype=src_data.dtype,
        chunks=(data_chunk,), compression=None,
    )
    out_indices = out.create_dataset(
        "indices", shape=(0,), maxshape=(None,), dtype=src_indices.dtype,
        chunks=(data_chunk,), compression=None,
    )
    out_indptr = out.create_dataset("indptr", shape=(n_obs + 1,), dtype=src_indptr.dtype, chunks=(min(1000000, n_obs + 1),))
    out_indptr[0] = 0

    data_cursor = 0
    indptr_cursor = 1
    t0 = time.time()
    for start in range(0, n_obs, csr_row_chunk):
        end = min(start + csr_row_chunk, n_obs)
        rows = order[start:end]
        counts_parts = []
        data_parts = []
        indices_parts = []
        for r0, r1 in contiguous_runs(rows):
            ptr = src_indptr[r0:r1 + 1]
            counts_parts.append(np.diff(ptr))
            p0 = int(ptr[0])
            p1 = int(ptr[-1])
            if p1 > p0:
                data_parts.append(src_data[p0:p1])
                indices_parts.append(src_indices[p0:p1])
        counts = np.concatenate(counts_parts).astype(src_indptr.dtype, copy=False) if counts_parts else np.zeros((0,), dtype=src_indptr.dtype)
        if data_parts:
            data = np.concatenate(data_parts)
            indices = np.concatenate(indices_parts)
            data_cursor = append_dataset(out_data, data, data_cursor)
            _ = append_dataset(out_indices, indices, data_cursor - data.shape[0])
        csum = np.cumsum(counts, dtype=src_indptr.dtype) + out_indptr[indptr_cursor - 1]
        out_indptr[indptr_cursor:indptr_cursor + counts.shape[0]] = csum
        indptr_cursor += counts.shape[0]
        if (start // csr_row_chunk) % 10 == 0 or end == n_obs:
            elapsed = time.time() - t0
            log(f"X rows {end}/{n_obs} nnz_written={data_cursor} elapsed={elapsed/60:.1f} min")

    if indptr_cursor != n_obs + 1:
        raise RuntimeError(f"indptr length mismatch: cursor={indptr_cursor}, expected={n_obs + 1}")
    log(f"finished X CSR nnz={data_cursor}")


def write_dense_array(
    src: h5py.File,
    dst_parent: h5py.Group | h5py.File,
    src_name: str,
    dst_name: str,
    order: np.ndarray,
    row_chunk: int,
) -> None:
    s = src[src_name]
    if not isinstance(s, h5py.Dataset):
        raise TypeError(f"{src_name} is not a dense HDF5 dataset")
    if len(s.shape) != 2:
        raise NotImplementedError(f"{src_name} dense writer expects 2D array, got shape={s.shape}")
    log(f"streaming dense {src_name} -> {dst_name} shape={s.shape} dtype={s.dtype}")
    d = dst_parent.create_dataset(
        dst_name,
        shape=s.shape,
        dtype=s.dtype,
        chunks=(min(row_chunk, s.shape[0]), s.shape[1]),
        compression=None,
    )
    for k, v in s.attrs.items():
        d.attrs[k] = v
    n = s.shape[0]
    t0 = time.time()
    for start in range(0, n, row_chunk):
        end = min(start + row_chunk, n)
        rows = order[start:end]
        read_sort = np.argsort(rows)
        rows_sorted = rows[read_sort]
        block_sorted = s[rows_sorted, :]
        inv = np.empty_like(read_sort)
        inv[read_sort] = np.arange(read_sort.shape[0])
        d[start:end, :] = block_sorted[inv, :]
        if (start // row_chunk) % 20 == 0 or end == n:
            log(f"{src_name} rows {end}/{n} elapsed={(time.time()-t0)/60:.1f} min")


def write_x(src: h5py.File, dst: h5py.File, order: np.ndarray, row_chunk: int, csr_row_chunk: int, data_chunk: int) -> None:
    if "X" not in src:
        raise KeyError("Input h5ad has no X")
    x = src["X"]
    if isinstance(x, h5py.Group) and x.attrs.get("encoding-type") in {"csr_matrix", b"csr_matrix"}:
        write_csr_x(src, dst, order, csr_row_chunk, data_chunk)
        return
    if isinstance(x, h5py.Dataset) and x.attrs.get("encoding-type") in {"array", b"array"}:
        write_dense_array(src, dst, "X", "X", order, row_chunk)
        return
    raise NotImplementedError(f"Unsupported X encoding/type: {type(x).__name__}, attrs={dict(x.attrs)}")


def write_obsm(src: h5py.File, dst: h5py.File, order: np.ndarray, obsm_keys: list[str], row_chunk: int) -> None:
    out_obsm = dst.create_group("obsm")
    if "obsm" in src:
        for k, v in src["obsm"].attrs.items():
            out_obsm.attrs[k] = v
    else:
        out_obsm.attrs["encoding-type"] = "dict"
        out_obsm.attrs["encoding-version"] = "0.1.0"
    if not obsm_keys:
        return
    for key in obsm_keys:
        src_path = f"obsm/{key}"
        if src_path not in src:
            log(f"skip missing obsm key: {key}")
            continue
        s = src[src_path]
        if not isinstance(s, h5py.Dataset):
            log(f"skip non-dataset obsm key: {key}")
            continue
        write_dense_array(src, out_obsm, f"obsm/{key}", key, order, row_chunk)


def write_layers(src: h5py.File, dst: h5py.File) -> None:
    if "layers" in src:
        # This dataset is not expected for current processed files. Refuse rather than silently corrupting row order.
        if len(src["layers"].keys()) > 0:
            raise NotImplementedError("Input has layers; row-sorted layer streaming is not implemented.")
        dst.copy(src["layers"], "layers")


def main() -> None:
    args = parse_args()
    inp = Path(args.input)
    out = Path(args.output)
    sort_cols = [x.strip() for x in args.sort_cols.split(",") if x.strip()]
    obsm_keys = [x.strip() for x in args.obsm_keys.split(",") if x.strip()]
    if not inp.exists():
        raise FileNotFoundError(inp)
    if out.exists():
        if not args.overwrite:
            raise FileExistsError(f"Output exists: {out}. Pass --overwrite to replace.")
        out.unlink()
    out.parent.mkdir(parents=True, exist_ok=True)

    log(f"input={inp}")
    log(f"output={out}")
    log(f"sort_cols={sort_cols} obsm_keys={obsm_keys}")

    src_adata = ad.read_h5ad(inp, backed="r")
    order = compute_order(src_adata, sort_cols)
    summary = {
        "input": str(inp),
        "output": str(out),
        "n_obs": int(src_adata.n_obs),
        "n_vars": int(src_adata.n_vars),
        "sort_cols": sort_cols,
        "obsm_keys": obsm_keys,
        "first_sorted_obs": src_adata.obs.iloc[order[:10]][sort_cols].astype(str).to_dict("records"),
    }
    log(json.dumps(summary, indent=2))
    if args.dry_run:
        src_adata.file.close()
        return

    tmp_out = out.with_suffix(out.suffix + ".partial")
    if tmp_out.exists():
        tmp_out.unlink()
    with h5py.File(inp, "r") as src, h5py.File(tmp_out, "w") as dst:
        copy_root_attrs(src, dst, src_adata.n_obs, src_adata.n_vars)
        write_metadata(src_adata, dst, order)
        write_x(src, dst, order, args.row_chunk, args.csr_row_chunk, args.data_chunk)
        write_obsm(src, dst, order, obsm_keys, args.row_chunk)
        write_layers(src, dst)
    src_adata.file.close()
    shutil.move(str(tmp_out), str(out))
    summary_path = out.with_suffix(".sort_summary.json")
    summary["completed_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with summary_path.open("w") as f:
        json.dump(summary, f, indent=2)
    log(f"done output={out}")
    log(f"summary={summary_path}")


if __name__ == "__main__":
    main()
