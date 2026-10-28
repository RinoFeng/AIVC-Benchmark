#!/usr/bin/env python3
"""Cache donor-balanced Parse cells for quantile mapping and stress tests."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from assess_sle_parse_control_compatibility import dense_rows_by_blocks
from sle_validation_utils import read_column, read_gene_list


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-h5ad", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--cell-types", required=True)
    parser.add_argument("--conditions", default="PBS")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--exclude-donors", default="")
    parser.add_argument("--include-donors", default="")
    parser.add_argument("--max-cells-per-donor-celltype", type=int, default=256)
    parser.add_argument("--row-block-size", type=int, default=32768)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)

    genes = read_gene_list(args.gene_list)
    requested = [x.strip() for x in args.cell_types.split(",") if x.strip()]
    conditions = [x.strip() for x in args.conditions.split(",") if x.strip()]
    excluded = {x.strip() for x in args.exclude_donors.split(",") if x.strip()}
    included = {x.strip() for x in args.include_donors.split(",") if x.strip()}
    rng = np.random.default_rng(args.seed)

    selected_rows: list[int] = []
    selected_donors: list[str] = []
    selected_cell_types: list[str] = []
    selected_conditions: list[str] = []
    selection_rows: list[dict] = []
    with h5py.File(args.parse_h5ad, "r") as handle:
        cytokine = read_column(handle["obs"], "cytokine").astype(str)
        cell_type = read_column(handle["obs"], "cell_type").astype(str)
        donor = read_column(handle["obs"], "donor").astype(str)
        matrix = handle["obsm/X_hvg"]
        if not isinstance(matrix, h5py.Dataset) or matrix.shape[1] != len(genes):
            raise ValueError("Parse obsm/X_hvg must be dense and match gene list")
        for current_cell_type in requested:
            donors_to_use = set(donor) - excluded
            if included:
                donors_to_use &= included
            for current_donor in sorted(donors_to_use):
                for condition in conditions:
                    candidates = np.flatnonzero(
                        (cytokine == condition)
                        & (cell_type == current_cell_type)
                        & (donor == current_donor)
                    )
                    if len(candidates) == 0:
                        continue
                    take = min(len(candidates), args.max_cells_per_donor_celltype)
                    chosen = np.sort(rng.choice(candidates, size=take, replace=False))
                    selected_rows.extend(chosen.tolist())
                    selected_donors.extend([current_donor] * take)
                    selected_cell_types.extend([current_cell_type] * take)
                    selected_conditions.extend([condition] * take)
                    selection_rows.append({
                        "cell_type": current_cell_type,
                        "donor": current_donor,
                        "condition": condition,
                        "n_available": int(len(candidates)),
                        "n_selected": int(take),
                    })

        order = np.argsort(np.asarray(selected_rows, dtype=np.int64))
        rows = np.asarray(selected_rows, dtype=np.int64)[order]
        values = dense_rows_by_blocks(matrix, rows, args.row_block_size)
        donors = np.asarray(selected_donors, dtype=str)[order]
        cell_types = np.asarray(selected_cell_types, dtype=str)[order]
        selected_cytokines = np.asarray(selected_conditions, dtype=str)[order]

    np.savez_compressed(
        args.output,
        source_h5ad=np.asarray(str(args.parse_h5ad)),
        genes=np.asarray(genes, dtype=str),
        values=values.astype(np.float32),
        donor=donors,
        cell_type=cell_types,
        cytokine=selected_cytokines,
        source_row=rows,
        excluded_donors=np.asarray(sorted(excluded), dtype=str),
        included_donors=np.asarray(sorted(included), dtype=str),
        seed=np.asarray(args.seed),
        max_cells_per_donor_celltype=np.asarray(args.max_cells_per_donor_celltype),
    )
    import pandas as pd

    pd.DataFrame(selection_rows).to_csv(
        args.output.with_suffix(".selection.tsv"), sep="\t", index=False
    )
    print(json.dumps({
        "output": str(args.output),
        "n_cells": int(len(values)),
        "n_genes": int(values.shape[1]),
        "n_donors": int(len(np.unique(donors))),
        "n_cell_types": int(len(np.unique(cell_types))),
        "n_conditions": int(len(np.unique(selected_cytokines))),
        "memory_mib": float(values.nbytes / 2**20),
        "excluded_donors": sorted(excluded),
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
