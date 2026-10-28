#!/usr/bin/env python3
"""Extract a balanced compact Parse X_state reference without re-encoding."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from prepare_sle_state_hvg_pilot import DEFAULT_CELL_TYPES, DEFAULT_CYTOKINES
from sle_validation_utils import read_column


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-h5ad", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--embed-key", default="X_state")
    parser.add_argument("--cell-types", default=DEFAULT_CELL_TYPES)
    parser.add_argument("--cytokines", default=DEFAULT_CYTOKINES)
    parser.add_argument("--control-pert", default="PBS")
    parser.add_argument("--max-cells-per-donor-celltype-condition", type=int, default=64)
    parser.add_argument("--min-cells-per-group", type=int, default=10)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s %(message)s")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists() and not args.force:
        logging.info("output exists; use --force to rebuild")
        return
    cell_types = [x.strip() for x in args.cell_types.split(",") if x.strip()]
    cytokines = [args.control_pert] + [x.strip() for x in args.cytokines.split(",") if x.strip() and x.strip() != args.control_pert]
    rng = np.random.default_rng(args.seed)
    with h5py.File(args.parse_h5ad, "r") as handle:
        full_obs = pd.DataFrame({key: read_column(handle["obs"], key) for key in ("donor", "cell_type", "cytokine")})
        full_obs.index = np.arange(len(full_obs), dtype=np.int64)
        obs = full_obs[full_obs.cell_type.isin(cell_types) & full_obs.cytokine.isin(cytokines)].copy()
        selected = []
        manifest = []
        for key, frame in obs.groupby(["donor", "cell_type", "cytokine"], observed=True):
            if len(frame) < args.min_cells_per_group:
                continue
            take = min(len(frame), args.max_cells_per_donor_celltype_condition)
            rows = np.sort(rng.choice(frame.index.to_numpy(int), size=take, replace=False))
            selected.extend(rows.tolist())
            manifest.append({"donor": key[0], "cell_type": key[1], "cytokine": key[2], "n_available": len(frame), "n_selected": take})
        selected = np.asarray(sorted(selected), dtype=np.int64)
        logging.info("reading %d selected X_state rows", len(selected))
        dataset = handle["obsm"][args.embed_key]
        blocks = []
        for start in range(0, len(selected), 10000):
            rows = selected[start : start + 10000]
            blocks.append(np.asarray(dataset[rows], dtype=np.float32))
            logging.info("X_state rows=%d/%d", min(start + 10000, len(selected)), len(selected))
        embeddings = np.concatenate(blocks, axis=0)
        selected_obs = full_obs.loc[selected].copy()
    selected_obs["source_row"] = selected
    selected_obs["analysis_state"] = np.where(selected_obs.cytokine.eq(args.control_pert), "PBS", "cytokine")
    selected_obs["domain"] = "Parse"
    selected_obs["Processing_Cohort"] = "Parse"
    selected_obs.index = [f"Parse_{idx}" for idx in selected]
    compact = ad.AnnData(X=embeddings, obs=selected_obs, var=pd.DataFrame(index=[f"X_state_{i}" for i in range(embeddings.shape[1])]))
    compact.uns["source_h5ad"] = str(args.parse_h5ad)
    compact.uns["embed_key"] = args.embed_key
    compact.write_h5ad(args.output, compression="lzf")
    pd.DataFrame(manifest).to_csv(args.output.with_suffix(".sampling_manifest.tsv"), sep="\t", index=False)
    args.output.with_suffix(".summary.json").write_text(json.dumps({
        "source_h5ad": str(args.parse_h5ad), "n_cells": int(compact.n_obs), "embedding_dim": int(compact.n_vars),
        "cell_types": cell_types, "conditions": cytokines,
    }, indent=2, ensure_ascii=False) + "\n")
    logging.info("complete: %s", args.output)


if __name__ == "__main__":
    main()
