#!/usr/bin/env python3
"""Split paired cell-eval AnnData files by an obs column.

This is intended for very large Parse-PBMC prediction outputs. It reads the
input h5ad files in backed mode and materializes one requested group at a time,
so peak memory is roughly one group's pred+real subset rather than the full
dataset.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


def log(msg: str) -> None:
    print(f"[{time.strftime('%F %T')}] {msg}", flush=True)


def safe_name(value: str) -> str:
    out = str(value).replace("/", "-").replace(" ", "_")
    out = out.replace("(", "").replace(")", "").replace("[", "").replace("]", "")
    return out


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Split adata_pred/adata_real h5ad files by an obs column."
    )
    p.add_argument("--adata-pred", required=True)
    p.add_argument("--adata-real", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--group-col", required=True)
    p.add_argument(
        "--groups",
        default="",
        help="Comma-separated groups to write. Empty means all groups present in real.",
    )
    p.add_argument("--force", action="store_true")
    p.add_argument(
        "--compression",
        default=None,
        choices=[None, "lzf", "gzip"],
        help="Optional h5ad compression. lzf is a reasonable speed/space tradeoff.",
    )
    return p.parse_args()


def validate_pair(real: ad.AnnData, pred: ad.AnnData, group_col: str) -> None:
    if real.n_obs != pred.n_obs:
        raise ValueError(f"n_obs mismatch: real={real.n_obs} pred={pred.n_obs}")
    if real.n_vars != pred.n_vars:
        raise ValueError(f"n_vars mismatch: real={real.n_vars} pred={pred.n_vars}")
    if group_col not in real.obs:
        raise KeyError(f"{group_col!r} missing from real.obs")
    if group_col not in pred.obs:
        raise KeyError(f"{group_col!r} missing from pred.obs")
    if not np.array_equal(real.obs_names.to_numpy(), pred.obs_names.to_numpy()):
        raise ValueError("obs_names mismatch between real and pred")
    if not np.array_equal(real.var_names.to_numpy(), pred.var_names.to_numpy()):
        raise ValueError("var_names mismatch between real and pred")


def write_one(
    real: ad.AnnData,
    pred: ad.AnnData,
    group_col: str,
    group: str,
    outdir: Path,
    force: bool,
    compression: str | None,
) -> dict:
    group_dir = outdir / safe_name(group)
    pred_path = group_dir / "adata_pred.h5ad"
    real_path = group_dir / "adata_real.h5ad"
    meta_path = group_dir / "split_metadata.json"
    if pred_path.exists() and real_path.exists() and not force:
        log(f"[skip] {group}: existing split files")
        return {
            "group": group,
            "group_dir": str(group_dir),
            "status": "skipped_existing",
            "adata_pred": str(pred_path),
            "adata_real": str(real_path),
        }

    group_dir.mkdir(parents=True, exist_ok=True)
    real_values = real.obs[group_col].astype(str).to_numpy()
    pred_values = pred.obs[group_col].astype(str).to_numpy()
    real_mask = real_values == str(group)
    pred_mask = pred_values == str(group)
    if int(real_mask.sum()) != int(pred_mask.sum()):
        raise ValueError(
            f"{group}: real/pred group size mismatch "
            f"{int(real_mask.sum())} != {int(pred_mask.sum())}"
        )
    if int(real_mask.sum()) == 0:
        raise ValueError(f"{group}: no rows found")

    log(f"[split] {group}: n_obs={int(real_mask.sum()):,}")
    t0 = time.time()
    real_sub = real[real_mask].to_memory()
    pred_sub = pred[pred_mask].to_memory()

    # Remove unused categories to reduce obs overhead and avoid confusing reports.
    for obj in (real_sub, pred_sub):
        for col in obj.obs.columns:
            if isinstance(obj.obs[col].dtype, pd.CategoricalDtype):
                obj.obs[col] = obj.obs[col].cat.remove_unused_categories()

    pred_sub.write_h5ad(pred_path, compression=compression)
    real_sub.write_h5ad(real_path, compression=compression)
    elapsed = time.time() - t0
    meta = {
        "group": group,
        "group_col": group_col,
        "n_obs": int(real_mask.sum()),
        "n_vars": int(real.n_vars),
        "source_pred": str(Path(str(pred.filename)).resolve())
        if getattr(pred, "filename", None)
        else None,
        "source_real": str(Path(str(real.filename)).resolve())
        if getattr(real, "filename", None)
        else None,
        "adata_pred": str(pred_path),
        "adata_real": str(real_path),
        "compression": compression,
        "elapsed_sec": elapsed,
        "pred_size_bytes": pred_path.stat().st_size,
        "real_size_bytes": real_path.stat().st_size,
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    log(
        f"[done] {group}: elapsed_sec={elapsed:.1f}, "
        f"pred={pred_path.stat().st_size / 1e9:.2f}GB, "
        f"real={real_path.stat().st_size / 1e9:.2f}GB"
    )
    return meta


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    log(f"[read backed] real={args.adata_real}")
    real = ad.read_h5ad(args.adata_real, backed="r")
    log(f"[read backed] pred={args.adata_pred}")
    pred = ad.read_h5ad(args.adata_pred, backed="r")
    validate_pair(real, pred, args.group_col)

    if args.groups:
        groups = [x.strip() for x in args.groups.split(",") if x.strip()]
    else:
        groups = list(pd.Series(real.obs[args.group_col].astype(str)).drop_duplicates())
    log(f"[groups] {groups}")

    summary = []
    try:
        for group in groups:
            summary.append(
                write_one(
                    real=real,
                    pred=pred,
                    group_col=args.group_col,
                    group=group,
                    outdir=outdir,
                    force=args.force,
                    compression=args.compression,
                )
            )
    finally:
        real.file.close()
        pred.file.close()

    summary_path = outdir / "split_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    log(f"[summary] {summary_path}")


if __name__ == "__main__":
    main()
