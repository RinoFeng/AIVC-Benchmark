#!/usr/bin/env python3
"""Create a balanced normalized SLE input for the frozen SE-600M encoder."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from prepare_sle_state_hvg_pilot import DEFAULT_CELL_TYPES, build_projection, extract_normalized_rows, map_cell_types
from sle_validation_utils import gene_symbols, read_column


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-h5ad", type=Path, required=True)
    parser.add_argument("--gene-reference-h5ad", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cell-types", default=DEFAULT_CELL_TYPES)
    parser.add_argument("--cohorts", default="2.0,4.0")
    parser.add_argument(
        "--states",
        default="healthy,managed",
        help="Comma-separated analysis states to retain before SE encoding.",
    )
    parser.add_argument("--max-cells-per-donor-celltype-state", type=int, default=64)
    parser.add_argument("--min-cells-per-donor-celltype-state", type=int, default=10)
    parser.add_argument("--row-block-size", type=int, default=10000)
    parser.add_argument("--target-sum", type=float, default=10000.0)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s %(message)s")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists() and not args.force:
        logging.info("output exists; use --force to rebuild: %s", args.output)
        return
    cell_types = [x.strip() for x in args.cell_types.split(",") if x.strip()]
    cohorts = [x.strip() for x in args.cohorts.split(",") if x.strip()]
    states = [x.strip() for x in args.states.split(",") if x.strip()]
    with h5py.File(args.gene_reference_h5ad, "r") as handle:
        genes = list(map(str, gene_symbols(handle, "var")))

    with h5py.File(args.sle_h5ad, "r") as handle:
        keys = [
            "donor_id", "disease", "disease_state", "Processing_Cohort", "cell_type", "ct_cov",
            "sex", "self_reported_ethnicity", "development_stage", "sample_uuid",
        ]
        obs = pd.DataFrame({key: read_column(handle["obs"], key) for key in keys})
        obs.index = np.arange(len(obs), dtype=np.int64)
        obs["mapped_cell_type"] = map_cell_types(obs["cell_type"].to_numpy(), obs["ct_cov"].to_numpy())
        obs["analysis_state"] = np.where(obs["disease"].eq("normal"), "healthy", obs["disease_state"])
        obs = obs[
            obs["Processing_Cohort"].astype(str).isin(cohorts)
            & obs["mapped_cell_type"].isin(cell_types)
            & obs["analysis_state"].isin(states)
        ].copy()
        rng = np.random.default_rng(args.seed)
        selected_list = []
        manifest_rows = []
        for key, frame in obs.groupby(
            ["Processing_Cohort", "analysis_state", "donor_id", "mapped_cell_type"], observed=True
        ):
            if len(frame) < args.min_cells_per_donor_celltype_state:
                continue
            take = min(len(frame), args.max_cells_per_donor_celltype_state)
            rows = np.sort(rng.choice(frame.index.to_numpy(int), size=take, replace=False))
            selected_list.extend(rows.tolist())
            manifest_rows.append({
                "Processing_Cohort": key[0], "analysis_state": key[1], "donor_id": key[2],
                "mapped_cell_type": key[3], "n_available": len(frame), "n_selected": take,
            })
        selected_rows = np.asarray(sorted(selected_list), dtype=np.int64)
        manifest = pd.DataFrame(manifest_rows)
        source_genes = gene_symbols(handle, "raw/var")
        projection, gene_mapping = build_projection(source_genes, genes, {})
        observed_indices = np.flatnonzero(gene_mapping["observed"].to_numpy(bool))
        normalized = extract_normalized_rows(
            handle,
            selected_rows,
            projection,
            args.row_block_size,
            args.target_sum,
            library_gene_indices=np.asarray([
                idx for idx, gene in enumerate(map(str, source_genes)) if gene in set(genes)
            ], dtype=np.int64),
        )

    selected_obs = obs.loc[selected_rows].copy()
    selected_obs["source_row"] = selected_rows
    selected_obs["domain"] = "SLE"
    selected_obs["dataset"] = "Science_SLE"
    selected_obs.index = [f"SLE_{idx}" for idx in selected_rows]
    output = ad.AnnData(
        X=normalized,
        obs=selected_obs,
        var=pd.DataFrame(index=pd.Index(genes, name="gene")),
    )
    output.uns["normalization"] = {
        "method": "normalize_total_then_log1p",
        "target_sum": args.target_sum,
        "library_gene_universe": "SE-600M 18,308 protein genes",
        "n_observed_genes": int(len(observed_indices)),
    }
    output.write_h5ad(args.output, compression="lzf")
    manifest.to_csv(args.output.with_suffix(".sampling_manifest.tsv"), sep="\t", index=False)
    gene_mapping.to_csv(args.output.with_suffix(".gene_mapping.tsv"), sep="\t", index=False)
    summary = {
        "source_h5ad": str(args.sle_h5ad),
        "output_h5ad": str(args.output),
        "n_cells": int(output.n_obs),
        "n_genes": int(output.n_vars),
        "n_observed_genes": int(len(observed_indices)),
        "cohorts": cohorts,
        "states": states,
        "cell_types": cell_types,
        "max_cells_per_donor_celltype_state": args.max_cells_per_donor_celltype_state,
        "gene_list_sha256": hashlib.sha256(("\n".join(genes) + "\n").encode()).hexdigest(),
    }
    args.output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    logging.info("complete: %s", args.output)


if __name__ == "__main__":
    main()
