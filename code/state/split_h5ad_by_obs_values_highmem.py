#!/usr/bin/env python
"""High-memory splitter for a large h5ad.

This loads the whole source AnnData into memory once, then writes one subset per
obs value. It is intended for machines with large RAM and avoids repeated HDF5
backed slicing. Use for one source file at a time, e.g. real first, then pred.
"""
from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


def ts() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def log(msg: str) -> None:
    print(f"[{ts()}] {msg}", flush=True)


def safe_label(value: str) -> str:
    value = value.strip().replace("/", "_")
    value = re.sub(r"[^A-Za-z0-9._+-]+", "_", value)
    value = re.sub(r"_+", "_", value).strip("_")
    return value or "empty"


def parse_values(values: list[str]) -> list[str]:
    out: list[str] = []
    for item in values:
        for part in item.split(","):
            part = part.strip()
            if part:
                out.append(part)
    dedup=[]; seen=set()
    for v in out:
        if v not in seen:
            seen.add(v); dedup.append(v)
    return dedup


def matrix_nbytes(x) -> int:
    if hasattr(x, "data") and hasattr(x, "indices") and hasattr(x, "indptr"):
        return int(x.data.nbytes + x.indices.nbytes + x.indptr.nbytes)
    if hasattr(x, "nbytes"):
        return int(x.nbytes)
    return 0


def anndata_matrix_nbytes(a: ad.AnnData, drop_layers: bool) -> int:
    total = matrix_nbytes(a.X)
    if not drop_layers:
        for key in a.layers.keys():
            total += matrix_nbytes(a.layers[key])
    for key in a.obsm.keys():
        total += matrix_nbytes(a.obsm[key])
    return total


def contiguous_selector(obs_array: np.ndarray, value: str):
    mask = obs_array == value
    idx = np.flatnonzero(mask)
    if len(idx) == 0:
        return mask, False, 0, None, None
    start = int(idx[0]); stop = int(idx[-1]) + 1
    is_contiguous = (stop - start) == len(idx)
    if is_contiguous:
        return slice(start, stop), True, len(idx), start, stop
    return mask, False, len(idx), start, stop


def write_h5ad(a: ad.AnnData, path: Path, compression: str | None) -> None:
    kwargs = {}
    if compression and compression.lower() not in {"none", "null"}:
        kwargs["compression"] = compression
    a.write_h5ad(path, **kwargs)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--split-col", default="cell_type")
    ap.add_argument("--values", nargs="+", required=True)
    ap.add_argument("--output-name", default=None)
    ap.add_argument("--compression", default=None)
    ap.add_argument("--drop-layers", action="store_true")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--require-contiguous", action="store_true", default=True)
    ap.add_argument("--allow-noncontiguous", action="store_true")
    ap.add_argument("--max-memory-gb", type=float, default=600.0)
    ap.add_argument("--file-size-factor", type=float, default=1.65, help="Pre-read memory estimate = file_size * factor.")
    args = ap.parse_args()

    src = Path(args.input).resolve()
    out_root = Path(args.out_root).resolve()
    output_name = args.output_name or src.name
    values = parse_values(args.values)
    if not src.exists():
        raise SystemExit(f"missing input: {src}")
    if not values:
        raise SystemExit("no split values")

    src_size_gb = src.stat().st_size / (1024**3)
    estimated_pre_read_gb = src_size_gb * args.file_size_factor
    log(f"source={src}")
    log(f"source_size_gib={src_size_gb:.1f} estimated_pre_read_peak_gib={estimated_pre_read_gb:.1f} max_memory_gib={args.max_memory_gb:.1f}")
    if estimated_pre_read_gb > args.max_memory_gb:
        raise SystemExit(
            f"Refusing highmem read: estimated_pre_read_peak_gib={estimated_pre_read_gb:.1f} > max_memory_gib={args.max_memory_gb:.1f}. "
            "Raise --max-memory-gb only if you intentionally accept the risk."
        )

    out_root.mkdir(parents=True, exist_ok=True)
    log("read_h5ad full into memory: start")
    t0 = time.time()
    a = ad.read_h5ad(src)
    log(f"read_h5ad full into memory: done elapsed_sec={time.time()-t0:.1f} shape={a.shape}")

    if args.split_col not in a.obs.columns:
        raise SystemExit(f"split column {args.split_col!r} missing; columns={list(a.obs.columns)}")
    if args.drop_layers:
        log(f"drop_layers enabled; dropping layers={list(a.layers.keys())}")
        a.layers.clear()

    actual_matrix_gb = anndata_matrix_nbytes(a, drop_layers=False) / (1024**3)
    log(f"actual_matrix_arrays_gib={actual_matrix_gb:.1f}; obs/var/python overhead not included")
    if actual_matrix_gb * 1.25 > args.max_memory_gb:
        raise SystemExit(
            f"Loaded data matrix estimate too high: {actual_matrix_gb:.1f}GiB * 1.25 > {args.max_memory_gb:.1f}GiB. "
            "Stop before writing subsets."
        )

    obs_array = a.obs[args.split_col].astype(str).to_numpy()
    counts = pd.Series(obs_array).value_counts(dropna=False).to_dict()
    missing = [v for v in values if v not in counts]
    if missing:
        raise SystemExit(f"requested values not present: {missing}")
    selected_total = int(sum(counts[v] for v in values))
    log(f"selected_total={selected_total} n_obs={a.n_obs} covers_all={selected_total == a.n_obs}")

    records=[]
    for value in values:
        label = safe_label(value)
        out_dir = out_root / label
        out_path = out_dir / output_name
        selector, is_contig, n_rows, start, stop = contiguous_selector(obs_array, value)
        if args.require_contiguous and not args.allow_noncontiguous and not is_contig:
            raise SystemExit(f"{value!r} is not contiguous; refusing noncontiguous highmem split")
        log(f"plan value={value!r} rows={n_rows} mode={'contiguous_slice' if is_contig else 'boolean_mask'} range={start}:{stop}")
        if out_path.exists() and not args.overwrite:
            log(f"skip existing {out_path}")
        else:
            out_dir.mkdir(parents=True, exist_ok=True)
            t1=time.time()
            sub = a[selector, :].copy()
            sub.uns.setdefault("split_source", {})
            sub.uns["split_source"].update({
                "source_h5ad": str(src),
                "split_col": args.split_col,
                "split_value": value,
                "strategy": "highmem_full_read",
                "created_at": ts(),
            })
            tmp = out_path.with_suffix(out_path.suffix + ".tmp")
            if tmp.exists():
                tmp.unlink()
            log(f"write value={value!r} tmp={tmp}")
            write_h5ad(sub, tmp, args.compression)
            tmp.replace(out_path)
            del sub
            log(f"done value={value!r} elapsed_sec={time.time()-t1:.1f} size_gib={out_path.stat().st_size/(1024**3):.1f}")
        b = ad.read_h5ad(out_path, backed="r")
        try:
            verified = b.n_obs == n_rows and b.n_vars == a.n_vars and args.split_col in b.obs.columns
            log(f"verify value={value!r} shape={b.shape} ok={verified}")
            if not verified:
                raise SystemExit(f"verification failed for {out_path}")
        finally:
            b.file.close()
        records.append({
            "value": value,
            "label": label,
            "rows": int(n_rows),
            "row_start": start,
            "row_stop": stop,
            "is_contiguous": bool(is_contig),
            "output": str(out_path),
            "size_bytes": out_path.stat().st_size,
        })

    manifest = {
        "created_at": ts(),
        "strategy": "highmem_full_read",
        "source": str(src),
        "source_size_bytes": src.stat().st_size,
        "source_size_gib": src_size_gb,
        "out_root": str(out_root),
        "output_name": output_name,
        "split_col": args.split_col,
        "values": values,
        "n_obs": int(a.n_obs),
        "n_vars": int(a.n_vars),
        "selected_total": selected_total,
        "covers_all_rows": bool(selected_total == a.n_obs),
        "max_memory_gb": args.max_memory_gb,
        "file_size_factor": args.file_size_factor,
        "actual_matrix_arrays_gib": actual_matrix_gb,
        "records": records,
    }
    manifest_path = out_root / f"split_highmem_manifest_{src.stem}_{time.strftime('%Y%m%d_%H%M%S')}.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False))
    pd.DataFrame(records).to_csv(out_root / f"split_highmem_manifest_{src.stem}.tsv", sep="\t", index=False)
    log(f"manifest={manifest_path}")
    log("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
