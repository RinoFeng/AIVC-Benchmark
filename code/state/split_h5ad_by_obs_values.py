#!/usr/bin/env python
"""Split a large h5ad into one file per obs-column value.

Designed for large prediction/real AnnData files. It reads the source in backed
mode, loads one subset at a time into memory, writes it, verifies row counts, and
optionally deletes the source only after all selected rows cover the whole file.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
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
    value = value.strip()
    value = value.replace("/", "_")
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
    seen = set()
    dedup = []
    for value in out:
        if value not in seen:
            seen.add(value)
            dedup.append(value)
    return dedup


def write_h5ad(subset: ad.AnnData, out_path: Path, compression: str | None) -> None:
    kwargs = {}
    if compression and compression.lower() not in {"none", "null"}:
        kwargs["compression"] = compression
    subset.write_h5ad(out_path, **kwargs)


def get_matrix_itemsize(a: ad.AnnData) -> int:
    dtype = getattr(a.X, "dtype", None)
    if dtype is None:
        return np.dtype("float32").itemsize
    return np.dtype(dtype).itemsize


def estimate_subset_memory_gb(a: ad.AnnData, n_rows: int, drop_layers: bool) -> float:
    """Conservative dense-memory estimate for one materialized subset."""
    x_itemsize = get_matrix_itemsize(a)
    n_matrices = 1
    if not drop_layers:
        try:
            n_matrices += len(list(a.layers.keys()))
        except Exception:
            pass
    # Pandas obs, var, temporary arrays, and writer buffers add overhead. Use a
    # conservative multiplier to fail before risky >600GB materialization.
    return (n_rows * a.n_vars * x_itemsize * n_matrices * 1.75) / (1024**3)


def contiguous_slice_for_value(obs_array: np.ndarray, value: str) -> tuple[slice | np.ndarray, bool, int, int | None, int | None]:
    mask = obs_array == value
    n = int(mask.sum())
    if n == 0:
        return mask, False, 0, None, None
    idx = np.flatnonzero(mask)
    start = int(idx[0])
    stop = int(idx[-1]) + 1
    is_contiguous = (stop - start) == n
    if is_contiguous:
        return slice(start, stop), True, n, start, stop
    return mask, False, n, start, stop


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="Source h5ad, e.g. adata_pred.h5ad")
    ap.add_argument("--out-root", required=True, help="Output root; each value gets one subdirectory")
    ap.add_argument("--split-col", default="cell_type")
    ap.add_argument("--values", nargs="+", required=True, help="Values to split. Comma separated or repeated args both work.")
    ap.add_argument("--output-name", default=None, help="Output filename. Default: source basename, e.g. adata_pred.h5ad")
    ap.add_argument("--compression", default=None, help="h5ad compression: lzf/gzip/none. Default keeps AnnData default.")
    ap.add_argument("--drop-layers", action="store_true", help="Drop all layers in output. Keep off unless you are sure cell-eval only needs .X.")
    ap.add_argument("--max-memory-gb", type=float, default=600.0, help="Refuse to materialize a subset if conservative estimate exceeds this.")
    ap.add_argument("--no-fast-contiguous", action="store_true", help="Disable contiguous slice optimization and always use boolean masks.")
    ap.add_argument("--require-contiguous", action="store_true", help="Abort if a requested value is not stored as one consecutive row block.")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--delete-source-after-verify", action="store_true", help="Delete source only if all rows are selected and all outputs verify.")
    ap.add_argument("--allow-partial-delete", action="store_true", help="Dangerous: allow deleting source even if selected rows do not cover all rows.")
    args = ap.parse_args()

    src = Path(args.input).resolve()
    out_root = Path(args.out_root).resolve()
    output_name = args.output_name or src.name
    values = parse_values(args.values)
    if not values:
        raise SystemExit("No split values provided")
    if not src.exists():
        raise SystemExit(f"Missing input: {src}")

    if not args.dry_run:
        out_root.mkdir(parents=True, exist_ok=True)
    manifest_path = out_root / f"split_manifest_{src.stem}_{time.strftime('%Y%m%d_%H%M%S')}.json"

    log(f"open backed input={src}")
    a = ad.read_h5ad(src, backed="r")
    try:
        n_obs, n_vars = a.shape
        if args.split_col not in a.obs.columns:
            raise SystemExit(f"split column {args.split_col!r} not found. Available columns: {list(a.obs.columns)}")
        obs_values = a.obs[args.split_col].astype(str)
        obs_array = obs_values.to_numpy()
        counts = obs_values.value_counts(dropna=False).to_dict()
        log(f"shape={a.shape} split_col={args.split_col} unique_values={len(counts)}")
        for k, v in sorted(counts.items(), key=lambda kv: str(kv[0])):
            if k in values:
                log(f"selected value={k!r} rows={v}")
        missing = [v for v in values if v not in counts]
        if missing:
            raise SystemExit(f"Requested values not present in {args.split_col}: {missing}")

        selected_total = int(sum(counts[v] for v in values))
        log(f"selected_total={selected_total} n_obs={n_obs} covers_all={selected_total == n_obs}")

        records = []
        ok_all = True
        for value in values:
            label = safe_label(value)
            out_dir = out_root / label
            out_path = out_dir / output_name
            n_value = int(counts[value])
            selector, is_contiguous, n_selector, start, stop = contiguous_slice_for_value(obs_array, value)
            if n_selector != n_value:
                raise SystemExit(f"Internal count mismatch for {value!r}: value_counts={n_value} selector={n_selector}")
            if args.require_contiguous and not is_contiguous:
                raise SystemExit(
                    f"Requested value {value!r} is not a consecutive row block; "
                    "refusing slow boolean slicing because --require-contiguous was set."
                )
            if args.no_fast_contiguous or not is_contiguous:
                selector_mode = "boolean_mask"
                selector = (obs_array == value)
            else:
                selector_mode = "contiguous_slice"
            est_gb = estimate_subset_memory_gb(a, n_value, args.drop_layers)
            log(
                f"plan value={value!r} rows={n_value} mode={selector_mode} "
                f"range={start}:{stop} estimated_peak_gb={est_gb:.1f}"
            )
            if est_gb > args.max_memory_gb:
                raise SystemExit(
                    f"Refusing value={value!r}: estimated_peak_gb={est_gb:.1f} "
                    f"> max_memory_gb={args.max_memory_gb:.1f}."
                )
            if not args.dry_run:
                out_dir.mkdir(parents=True, exist_ok=True)
            if out_path.exists() and not args.overwrite:
                log(f"skip existing value={value!r} out={out_path}")
            elif args.dry_run:
                log(f"dry-run would write value={value!r} rows={n_value} out={out_path}")
            else:
                log(f"load subset value={value!r} rows={n_value}")
                sub = a[selector, :].to_memory()
                if args.drop_layers:
                    sub.layers.clear()
                sub.uns.setdefault("split_source", {})
                sub.uns["split_source"].update({
                    "source_h5ad": str(src),
                    "split_col": args.split_col,
                    "split_value": value,
                    "created_at": ts(),
                })
                tmp_path = out_path.with_suffix(out_path.suffix + ".tmp")
                if tmp_path.exists():
                    tmp_path.unlink()
                log(f"write value={value!r} out={tmp_path}")
                write_h5ad(sub, tmp_path, args.compression)
                del sub
                tmp_path.replace(out_path)
                log(f"wrote value={value!r} out={out_path} size={out_path.stat().st_size}")

            verified = False
            if out_path.exists() and not args.dry_run:
                b = ad.read_h5ad(out_path, backed="r")
                try:
                    verified = (b.n_obs == n_value and b.n_vars == n_vars and args.split_col in b.obs.columns)
                    log(f"verify value={value!r} shape={b.shape} ok={verified}")
                finally:
                    b.file.close()
            elif args.dry_run:
                verified = True
            ok_all = ok_all and verified
            records.append({
                "value": value,
                "label": label,
                "rows": n_value,
                "output": str(out_path),
                "exists": out_path.exists(),
                "verified": bool(verified),
                "size_bytes": out_path.stat().st_size if out_path.exists() else None,
                "selector_mode": selector_mode,
                "is_contiguous": bool(is_contiguous),
                "row_start": start,
                "row_stop": stop,
                "estimated_peak_gb": est_gb,
            })

        manifest = {
            "created_at": ts(),
            "source": str(src),
            "source_size_bytes": src.stat().st_size,
            "out_root": str(out_root),
            "output_name": output_name,
            "split_col": args.split_col,
            "values": values,
            "n_obs": int(n_obs),
            "n_vars": int(n_vars),
            "selected_total": selected_total,
            "covers_all_rows": bool(selected_total == n_obs),
            "drop_layers": bool(args.drop_layers),
            "max_memory_gb": args.max_memory_gb,
            "compression": args.compression,
            "records": records,
        }
        if args.dry_run:
            log("dry-run skip writing manifest")
        else:
            manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False))
            pd.DataFrame(records).to_csv(out_root / f"split_manifest_{src.stem}.tsv", sep="\t", index=False)
            log(f"manifest={manifest_path}")

        if args.delete_source_after_verify:
            if not ok_all:
                raise SystemExit("Refusing to delete source: at least one output failed verification")
            if selected_total != n_obs and not args.allow_partial_delete:
                raise SystemExit("Refusing to delete source: selected rows do not cover all source rows. Use --allow-partial-delete only if intentional.")
            if args.dry_run:
                log(f"dry-run would delete source={src}")
            else:
                log(f"delete verified source={src}")
                src.unlink()
        log("done")
        return 0
    finally:
        a.file.close()


if __name__ == "__main__":
    raise SystemExit(main())
