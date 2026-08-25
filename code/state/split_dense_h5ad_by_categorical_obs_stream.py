#!/usr/bin/env python3
"""Stream-split a dense H5AD by a categorical obs column.

This is for very large dense H5AD files where AnnData backed slicing is too
slow and loading the full matrix into RAM is unnecessary. The script scans X
sequentially once and writes one output H5AD per selected category.
"""

from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

import h5py
import numpy as np


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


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


def parse_values(values: list[str] | None) -> list[str] | None:
    if not values:
        return None
    out: list[str] = []
    for item in values:
        for part in item.split(","):
            part = part.strip()
            if part:
                out.append(part)
    seen = set()
    dedup = []
    for value in out:
        if value not in seen:
            dedup.append(value)
            seen.add(value)
    return dedup


def copy_attrs(src, dst) -> None:
    for key, value in src.attrs.items():
        dst.attrs[key] = value


def create_like_dataset(dst_parent: h5py.Group, name: str, src: h5py.Dataset, shape: tuple[int, ...]) -> h5py.Dataset:
    kwargs = {}
    if src.compression is not None:
        kwargs["compression"] = src.compression
        kwargs["compression_opts"] = src.compression_opts
    if src.shuffle:
        kwargs["shuffle"] = src.shuffle
    if src.fletcher32:
        kwargs["fletcher32"] = src.fletcher32
    if src.chunks is not None:
        kwargs["chunks"] = tuple(max(1, min(int(c), int(s))) for c, s in zip(src.chunks, shape))
    ds = dst_parent.create_dataset(name, shape=shape, dtype=src.dtype, **kwargs)
    copy_attrs(src, ds)
    return ds


def contiguous_runs(mask: np.ndarray) -> list[tuple[int, int]]:
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    breaks = np.flatnonzero(idx[1:] != idx[:-1] + 1) + 1
    starts = np.r_[idx[0], idx[breaks]]
    ends = np.r_[idx[breaks - 1], idx[-1]] + 1
    return [(int(s), int(e)) for s, e in zip(starts, ends)]


def copy_dataset_by_runs(src: h5py.Dataset, dst_parent: h5py.Group, name: str, runs: list[tuple[int, int]], n_out: int) -> None:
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


def copy_node(src_obj, dst_parent: h5py.Group, name: str, runs: list[tuple[int, int]] | None, n_obs: int, n_out: int) -> None:
    if isinstance(src_obj, h5py.Dataset):
        if runs is not None and len(src_obj.shape) >= 1 and src_obj.shape[0] == n_obs:
            copy_dataset_by_runs(src_obj, dst_parent, name, runs, n_out)
        elif len(src_obj.shape) >= 2 and src_obj.shape[0] == n_obs and src_obj.shape[1] == n_obs:
            log(f"skip pairwise obs dataset {src_obj.name}; not valid after row split")
        else:
            src_obj.file.copy(src_obj, dst_parent, name=name)
        return

    dst_grp = dst_parent.create_group(name)
    copy_attrs(src_obj, dst_grp)

    is_categorical = src_obj.attrs.get("encoding-type") == "categorical"
    if is_categorical and "codes" in src_obj and "categories" in src_obj:
        src_obj.file.copy(src_obj["categories"], dst_grp, name="categories")
        copy_dataset_by_runs(src_obj["codes"], dst_grp, "codes", runs or [], n_out)
        for child in src_obj.keys():
            if child not in {"categories", "codes"}:
                copy_node(src_obj[child], dst_grp, child, runs, n_obs, n_out)
        return

    for child in src_obj.keys():
        copy_node(src_obj[child], dst_grp, child, runs, n_obs, n_out)


def prepare_outputs(
    src: h5py.File,
    out_root: Path,
    output_name: str,
    split_col: str,
    selected_values: list[str],
    codes: np.ndarray,
    categories: list[str],
    overwrite: bool,
) -> tuple[dict[str, h5py.File], dict[str, h5py.Dataset], dict[str, int], list[dict]]:
    n_obs, n_vars = src["X"].shape
    files: dict[str, h5py.File] = {}
    x_dsets: dict[str, h5py.Dataset] = {}
    offsets: dict[str, int] = {}
    records: list[dict] = []

    for value in selected_values:
        code = categories.index(value)
        mask = codes == code
        runs = contiguous_runs(mask)
        n_out = int(mask.sum())
        label = safe_name(value)
        out_dir = out_root / label
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / output_name
        tmp_path = out_dir / f"{output_name}.part"
        if out_path.exists() and not overwrite:
            raise FileExistsError(f"destination exists: {out_path}; use --overwrite")
        if tmp_path.exists():
            tmp_path.unlink()

        log(f"prepare value={value!r} rows={n_out} runs={len(runs)} out={out_path}")
        dst = h5py.File(tmp_path, "w")
        copy_attrs(src, dst)
        for key in src.keys():
            if key == "X":
                continue
            if key == "obs":
                copy_node(src[key], dst, key, runs, n_obs, n_out)
            elif key in {"layers", "obsm"}:
                copy_node(src[key], dst, key, runs, n_obs, n_out)
            elif key == "obsp":
                # Copy group attrs/empty structure, but never copy full obs x obs matrices.
                grp = dst.create_group(key)
                copy_attrs(src[key], grp)
            else:
                src.copy(src[key], dst, name=key)

        x_src = src["X"]
        x_dst = dst.create_dataset("X", shape=(n_out, n_vars), dtype=x_src.dtype)
        copy_attrs(x_src, x_dst)
        files[value] = dst
        x_dsets[value] = x_dst
        offsets[value] = 0
        records.append(
            {
                "value": value,
                "safe_name": label,
                "rows": n_out,
                "runs": len(runs),
                "tmp_output": str(tmp_path),
                "output": str(out_path),
            }
        )

    return files, x_dsets, offsets, records


def finalize_outputs(files: dict[str, h5py.File], records: list[dict]) -> None:
    for dst in files.values():
        dst.flush()
        dst.close()
    for rec in records:
        tmp = Path(rec["tmp_output"])
        out = Path(rec["output"])
        tmp.replace(out)
        rec["size_bytes"] = out.stat().st_size
        rec["size_gib"] = out.stat().st_size / 1024**3
        log(f"finalized value={rec['value']!r} size_gib={rec['size_gib']:.2f} out={out}")


def verify_outputs(records: list[dict], output_name: str, split_col: str, expected_n_vars: int) -> None:
    for rec in records:
        out = Path(rec["output"])
        with h5py.File(out, "r") as f:
            shape = tuple(f["X"].shape)
            ok = shape == (rec["rows"], expected_n_vars) and f"obs/{split_col}" in f
            log(f"verify value={rec['value']!r} shape={shape} ok={ok}")
            if not ok:
                raise RuntimeError(f"verification failed: {out}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, type=Path)
    ap.add_argument("--out-root", required=True, type=Path)
    ap.add_argument("--split-col", default="cell_type")
    ap.add_argument("--values", nargs="*", default=None)
    ap.add_argument("--output-name", required=True)
    ap.add_argument("--x-chunk-rows", type=int, default=8192)
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--manifest-name", default="")
    args = ap.parse_args()

    if args.x_chunk_rows <= 0:
        raise ValueError("--x-chunk-rows must be positive")
    if not args.input.exists():
        raise FileNotFoundError(args.input)

    args.out_root.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log(f"open source={args.input}")
    with h5py.File(args.input, "r") as src:
        if not isinstance(src["X"], h5py.Dataset):
            raise ValueError("This splitter requires dense H5AD X encoded as an HDF5 dataset.")
        n_obs, n_vars = src["X"].shape
        if f"obs/{args.split_col}" not in src:
            raise KeyError(f"missing obs/{args.split_col}")
        split_node = src[f"obs/{args.split_col}"]
        if split_node.attrs.get("encoding-type") != "categorical":
            raise ValueError(f"obs/{args.split_col} must be categorical")
        categories = decode_array(split_node["categories"][:])
        codes = split_node["codes"][:]
        selected = parse_values(args.values) or categories
        missing = [v for v in selected if v not in categories]
        if missing:
            raise ValueError(f"selected values not present in {args.split_col}: {missing}; categories={categories}")

        log(f"source_shape={(n_obs, n_vars)} dtype={src['X'].dtype} selected_values={selected}")
        files, x_dsets, offsets, records = prepare_outputs(
            src, args.out_root, args.output_name, args.split_col, selected, codes, categories, args.overwrite
        )
        try:
            x_src = src["X"]
            for start in range(0, n_obs, args.x_chunk_rows):
                end = min(start + args.x_chunk_rows, n_obs)
                x_block = x_src[start:end, :]
                code_block = codes[start:end]
                for value in selected:
                    code = categories.index(value)
                    local = np.flatnonzero(code_block == code)
                    if local.size == 0:
                        continue
                    pos = offsets[value]
                    x_dsets[value][pos : pos + local.size, :] = x_block[local, :]
                    offsets[value] = pos + int(local.size)
                if end == n_obs or end % (args.x_chunk_rows * 20) == 0:
                    done_gib = end * n_vars * np.dtype(x_src.dtype).itemsize / 1024**3
                    log(f"streamed rows {end}/{n_obs}; dense_bytes_read_gib={done_gib:.1f}")
        except Exception:
            for dst in files.values():
                try:
                    dst.close()
                except Exception:
                    pass
            raise

    for rec in records:
        if offsets[rec["value"]] != rec["rows"]:
            raise RuntimeError(f"row count mismatch for {rec['value']!r}: wrote={offsets[rec['value']]} expected={rec['rows']}")
    finalize_outputs(files, records)
    verify_outputs(records, args.output_name, args.split_col, n_vars)

    manifest = {
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "strategy": "dense_h5_stream_one_pass",
        "source": str(args.input.resolve()),
        "source_size_bytes": args.input.stat().st_size,
        "out_root": str(args.out_root.resolve()),
        "output_name": args.output_name,
        "split_col": args.split_col,
        "values": selected,
        "n_obs": int(n_obs),
        "n_vars": int(n_vars),
        "x_chunk_rows": int(args.x_chunk_rows),
        "elapsed_sec": float(time.time() - t0),
        "records": records,
    }
    manifest_name = args.manifest_name or f"split_dense_manifest_{Path(args.output_name).stem}_{time.strftime('%Y%m%d_%H%M%S')}.json"
    manifest_path = args.out_root / manifest_name
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    log(f"manifest={manifest_path}")
    log(f"done elapsed_min={(time.time() - t0) / 60:.1f}")


if __name__ == "__main__":
    main()
