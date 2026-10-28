#!/usr/bin/env python3
"""Build a balanced sparse Parse-PBMC dataset for latent response retention tests."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


DEFAULT_CELL_TYPES = (
    "B Naive,CD14 Mono,CD16 Mono,CD4 Naive,CD4 Memory,NK"
)
DEFAULT_TRAIN = "Donor2,Donor5,Donor7,Donor8,Donor9,Donor10,Donor11,Donor12"
DEFAULT_VAL = "Donor1"
DEFAULT_TEST = "Donor3,Donor4,Donor6"


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def csv_list(value: str) -> list[str]:
    return [item.strip() for item in value.split(",") if item.strip()]


def stable_rng(seed: int, values: tuple[str, ...]) -> np.random.Generator:
    digest = hashlib.sha256((str(seed) + "\t" + "\t".join(values)).encode()).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], "little"))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        default="/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_hvg2000_only/train_data.h5ad",
    )
    parser.add_argument("--output", required=True)
    parser.add_argument("--train-donors", default=DEFAULT_TRAIN)
    parser.add_argument("--val-donors", default=DEFAULT_VAL)
    parser.add_argument("--test-donors", default=DEFAULT_TEST)
    parser.add_argument("--cell-types", default=DEFAULT_CELL_TYPES)
    parser.add_argument("--cytokines", default="", help="Empty means all cytokines in the source.")
    parser.add_argument("--control", default="PBS")
    parser.add_argument("--train-cap", type=int, default=32)
    parser.add_argument("--eval-cap", type=int, default=64)
    parser.add_argument("--control-cap", type=int, default=256)
    parser.add_argument("--min-cells", type=int, default=16)
    parser.add_argument("--block-rows", type=int, default=100_000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--compression", choices=("lzf", "gzip", "none"), default="lzf")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    source = Path(args.input)
    output = Path(args.output)
    if output.exists() and not args.force:
        raise FileExistsError(f"Output exists; pass --force to replace it: {output}")

    train = csv_list(args.train_donors)
    val = csv_list(args.val_donors)
    test = csv_list(args.test_donors)
    overlap = (set(train) & set(val)) | (set(train) & set(test)) | (set(val) & set(test))
    if overlap:
        raise ValueError(f"Donor splits overlap: {sorted(overlap)}")
    split_map = {d: "train" for d in train} | {d: "val" for d in val} | {d: "test" for d in test}
    cell_types = set(csv_list(args.cell_types))

    log(f"Open source in backed mode: {source}")
    adata = ad.read_h5ad(source, backed="r")
    required = {"donor", "cell_type", "cytokine"}
    missing = required - set(adata.obs.columns)
    if missing:
        raise KeyError(f"Missing obs columns: {sorted(missing)}")

    obs = adata.obs[["donor", "cell_type", "cytokine"]].copy()
    for col in obs.columns:
        obs[col] = obs[col].astype(str)
    obs["source_row"] = np.arange(adata.n_obs, dtype=np.int64)
    obs["split"] = obs["donor"].map(split_map)
    cytokines = set(csv_list(args.cytokines)) if args.cytokines else set(obs["cytokine"].unique())
    eligible = (
        obs["split"].notna()
        & obs["cell_type"].isin(cell_types)
        & obs["cytokine"].isin(cytokines)
    )
    work = obs.loc[eligible].reset_index(drop=True)
    log(f"Eligible source rows={len(work):,}; strata grouping starts")

    selected_parts: list[np.ndarray] = []
    manifest_rows: list[dict[str, object]] = []
    for key, labels in work.groupby(["split", "donor", "cell_type", "cytokine"], observed=True, sort=True).groups.items():
        split, donor, cell_type, cytokine = map(str, key)
        source_idx = work.iloc[np.asarray(labels, dtype=np.int64)]["source_row"].to_numpy(dtype=np.int64)
        n_source = len(source_idx)
        if n_source < args.min_cells:
            manifest_rows.append(
                dict(split=split, donor=donor, cell_type=cell_type, cytokine=cytokine,
                     n_source=n_source, n_selected=0, status="below_min_cells")
            )
            continue
        cap = args.control_cap if cytokine == args.control else (
            args.train_cap if split == "train" else args.eval_cap
        )
        n_take = min(n_source, cap) if cap > 0 else n_source
        rng = stable_rng(args.seed, (split, donor, cell_type, cytokine))
        chosen = source_idx if n_take == n_source else rng.choice(source_idx, n_take, replace=False)
        selected_parts.append(np.sort(chosen))
        manifest_rows.append(
            dict(split=split, donor=donor, cell_type=cell_type, cytokine=cytokine,
                 n_source=n_source, n_selected=n_take, status="selected")
        )

    manifest = pd.DataFrame(manifest_rows)
    selected = np.sort(np.concatenate(selected_parts))
    if len(np.unique(selected)) != len(selected):
        raise RuntimeError("Sampling produced duplicate source rows")
    output.parent.mkdir(parents=True, exist_ok=True)
    manifest_path = output.with_suffix(".sampling_manifest.tsv")
    manifest.to_csv(manifest_path, sep="\t", index=False)
    log(f"Selected rows={len(selected):,}; manifest={manifest_path}")
    if args.dry_run:
        log("Dry run complete; expression matrix was not read")
        return

    # Read the source CSR sequentially. Random backed slicing causes many small HDF5 reads.
    chunks: list[sparse.csr_matrix] = []
    pointer = 0
    n_rows = adata.n_obs
    started = time.time()
    for start in range(0, n_rows, args.block_rows):
        end = min(start + args.block_rows, n_rows)
        right = np.searchsorted(selected, end, side="left")
        if right > pointer:
            local = selected[pointer:right] - start
            source_block = sparse.csr_matrix(adata.X[start:end])
            chunks.append(source_block[local].astype(np.float32, copy=False))
            pointer = right
        if start == 0 or end == n_rows or (start // args.block_rows) % 10 == 0:
            log(f"Matrix scan {end:,}/{n_rows:,} rows; extracted={pointer:,}; elapsed={time.time()-started:.1f}s")
    if pointer != len(selected):
        raise RuntimeError(f"Only extracted {pointer} of {len(selected)} selected rows")
    matrix = sparse.vstack(chunks, format="csr", dtype=np.float32)
    matrix.sort_indices()
    sampled_obs = obs.iloc[selected].copy()
    sampled_obs.index = adata.obs_names[selected].astype(str)
    sampled_obs["source_row"] = selected
    sampled_obs["reference_batch"] = "Parse"
    sampled_obs["scanvi_label"] = pd.Categorical(sampled_obs["cell_type"])
    out = ad.AnnData(X=matrix, obs=sampled_obs, var=adata.var.copy())
    out.uns["sampling_contract"] = {
        "source": str(source), "seed": args.seed, "train_donors": train,
        "val_donors": val, "test_donors": test, "cell_types": sorted(cell_types),
        "n_cytokines": len(cytokines), "control": args.control,
        "train_cap": args.train_cap, "eval_cap": args.eval_cap,
        "control_cap": args.control_cap, "min_cells": args.min_cells,
    }
    compression = None if args.compression == "none" else args.compression
    log(f"Write {out.shape}, nnz={out.X.nnz:,}, compression={compression}: {output}")
    out.write_h5ad(output, compression=compression)
    summary = {
        "output": str(output), "shape": list(out.shape), "nnz": int(out.X.nnz),
        "n_train": int((out.obs["split"] == "train").sum()),
        "n_val": int((out.obs["split"] == "val").sum()),
        "n_test": int((out.obs["split"] == "test").sum()),
        "manifest": str(manifest_path), "sampling_contract": out.uns["sampling_contract"],
    }
    output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    log("Preparation complete")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
