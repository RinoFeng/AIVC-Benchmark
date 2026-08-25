#!/usr/bin/env python3
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import os
import shutil
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("TMPDIR", "/data/zyfeng/State/tmp")
os.environ.setdefault("MPLCONFIGDIR", "/data/zyfeng/State/tmp/matplotlib_cache")
os.environ.setdefault("NUMBA_CACHE_DIR", "/data/zyfeng/State/tmp/numba_cache")
for _p in (os.environ["TMPDIR"], os.environ["MPLCONFIGDIR"], os.environ["NUMBA_CACHE_DIR"]):
    os.makedirs(_p, exist_ok=True)

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Sort a directory of h5ad shards by obs columns so State/cell_load "
            "can use use_consecutive_loading=true. Each input file is sorted "
            "independently; files are not merged."
        )
    )
    p.add_argument("--input-dir", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--sort-cols", required=True, help="Comma-separated obs columns, e.g. cell_name,drugname_drugconc,plate")
    p.add_argument("--pattern", default="*.h5ad")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--compression", default="", choices=["", "gzip", "lzf"])
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def compute_order(obs: pd.DataFrame, sort_cols: list[str]) -> np.ndarray:
    missing = [c for c in sort_cols if c not in obs.columns]
    if missing:
        raise KeyError(f"Missing obs columns: {missing}")

    keys: list[np.ndarray] = [np.arange(obs.shape[0], dtype=np.int64)]
    for col in reversed(sort_cols):
        codes, _ = obs[col].astype(str).factorize(sort=True)
        keys.append(codes.astype(np.int64, copy=False))
    return np.lexsort(tuple(keys))


def is_csr_or_csc(x) -> bool:
    return sparse.isspmatrix_csr(x) or sparse.isspmatrix_csc(x)


def summarize_matrix(x) -> dict:
    out = {"type": type(x).__name__, "shape": [int(x.shape[0]), int(x.shape[1])], "dtype": str(x.dtype)}
    if sparse.issparse(x):
        out["nnz"] = int(x.nnz)
        out["format"] = x.getformat()
    else:
        out["nbytes_gib"] = float(x.nbytes / 1024**3)
    return out


def sort_one(job: tuple[str, str, list[str], str, bool, bool]) -> dict:
    in_path_s, out_path_s, sort_cols, compression, overwrite, dry_run = job
    in_path = Path(in_path_s)
    out_path = Path(out_path_s)
    t0 = time.time()

    if out_path.exists() and not overwrite:
        return {
            "input": str(in_path),
            "output": str(out_path),
            "status": "skipped_exists",
            "elapsed_min": 0.0,
        }

    log(f"[read] {in_path}")
    adata = ad.read_h5ad(in_path)
    order = compute_order(adata.obs, sort_cols)
    already_sorted = bool(np.all(order == np.arange(adata.n_obs)))

    summary = {
        "input": str(in_path),
        "output": str(out_path),
        "status": "dry_run" if dry_run else "pending",
        "n_obs": int(adata.n_obs),
        "n_vars": int(adata.n_vars),
        "sort_cols": sort_cols,
        "already_sorted": already_sorted,
        "X": summarize_matrix(adata.X),
        "layers": {k: summarize_matrix(v) for k, v in adata.layers.items()},
        "first_rows_after_sort": adata.obs.iloc[order[:10]][sort_cols].astype(str).to_dict("records"),
    }
    if dry_run:
        adata.file.close() if getattr(adata, "isbacked", False) else None
        summary["elapsed_min"] = (time.time() - t0) / 60
        return summary

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".partial")
    if tmp_path.exists():
        tmp_path.unlink()
    if out_path.exists() and overwrite:
        out_path.unlink()

    log(f"[sort] {in_path.name} rows={adata.n_obs} already_sorted={already_sorted}")
    if not already_sorted:
        adata = adata[order, :].copy()

    adata.uns["sorted_for_consecutive_loading"] = {
        "source_file": str(in_path),
        "sort_cols": sort_cols,
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "note": "Rows were reordered only. .X, layers, obs, var and uns were preserved by AnnData slicing.",
    }

    log(f"[write] {tmp_path}")
    write_kwargs = {}
    if compression:
        write_kwargs["compression"] = compression
    adata.write_h5ad(tmp_path, **write_kwargs)
    shutil.move(str(tmp_path), str(out_path))

    summary["status"] = "written"
    summary["elapsed_min"] = (time.time() - t0) / 60
    summary["output_size_gib"] = out_path.stat().st_size / 1024**3
    log(f"[done] {in_path.name} -> {out_path.name}; elapsed={summary['elapsed_min']:.1f} min")
    return summary


def main() -> None:
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    sort_cols = [x.strip() for x in args.sort_cols.split(",") if x.strip()]
    if not input_dir.is_dir():
        raise NotADirectoryError(input_dir)
    paths = sorted(input_dir.glob(args.pattern))
    if not paths:
        raise FileNotFoundError(f"No files matched {args.pattern!r} under {input_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)

    log(f"input_dir={input_dir}")
    log(f"output_dir={output_dir}")
    log(f"files={len(paths)} sort_cols={sort_cols} workers={args.workers} compression={args.compression or 'none'}")

    jobs = [
        (str(p), str(output_dir / p.name), sort_cols, args.compression, args.overwrite, args.dry_run)
        for p in paths
    ]
    results = []
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(sort_one, job) for job in jobs]
        for fut in cf.as_completed(futs):
            result = fut.result()
            results.append(result)
            log(json.dumps({k: result[k] for k in ("status", "input", "output", "elapsed_min") if k in result}, ensure_ascii=False))

    results = sorted(results, key=lambda x: x["input"])
    manifest = {
        "input_dir": str(input_dir),
        "output_dir": str(output_dir),
        "pattern": args.pattern,
        "sort_cols": sort_cols,
        "workers": args.workers,
        "compression": args.compression or None,
        "dry_run": args.dry_run,
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "files": results,
    }
    manifest_path = output_dir / "sort_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    log(f"manifest={manifest_path}")
    log("done")


if __name__ == "__main__":
    main()
