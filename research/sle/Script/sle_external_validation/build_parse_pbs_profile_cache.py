#!/usr/bin/env python3
"""Cache donor-balanced Parse PBS profiles for repeated external-domain audits."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from assess_sle_parse_control_compatibility import (
    dense_rows_by_blocks,
    donor_balanced_profile,
    donor_balanced_rows,
)
from sle_validation_utils import read_column, read_gene_list


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-h5ad", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--cell-types", required=True, help="Comma-separated mapped cell types")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-donors-per-celltype", type=int, default=0)
    parser.add_argument("--max-cells-per-donor-celltype", type=int, default=128)
    parser.add_argument(
        "--exclude-donors",
        default="",
        help="Comma-separated Parse donors excluded from the checkpoint training domain.",
    )
    parser.add_argument("--row-block-size", type=int, default=4096)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    genes = read_gene_list(args.gene_list)
    requested = [value.strip() for value in args.cell_types.split(",") if value.strip()]
    excluded = {value.strip() for value in args.exclude_donors.split(",") if value.strip()}
    rng = np.random.default_rng(args.seed)
    keys: list[str] = []
    means: list[np.ndarray] = []
    sds: list[np.ndarray] = []
    detection_rates: list[np.ndarray] = []
    n_donors: list[int] = []
    n_cells: list[int] = []
    with h5py.File(args.parse_h5ad, "r") as handle:
        cytokine = read_column(handle["obs"], "cytokine").astype(str)
        cell_type = read_column(handle["obs"], "cell_type").astype(str)
        donor = read_column(handle["obs"], "donor").astype(str)
        matrix = handle["obsm/X_hvg"]
        if not isinstance(matrix, h5py.Dataset) or matrix.shape[1] != len(genes):
            raise ValueError("Parse obsm/X_hvg must be dense and match the supplied gene list")
        for current in requested:
            candidates = np.flatnonzero(
                (cytokine == "PBS") & (cell_type == current) & ~np.isin(donor, list(excluded))
            )
            selected, _ = donor_balanced_rows(
                candidates,
                donor,
                args.max_donors_per_celltype,
                args.max_cells_per_donor_celltype,
                rng,
            )
            if len(selected) == 0:
                raise RuntimeError(f"no Parse PBS cells found for {current}")
            values = dense_rows_by_blocks(matrix, selected, args.row_block_size)
            mean, sd, count = donor_balanced_profile(values, donor[selected])
            selected_donors = donor[selected].astype(str)
            donor_detection = np.stack([
                (values[selected_donors == current_donor] > 0).mean(axis=0)
                for current_donor in sorted(np.unique(selected_donors))
            ])
            keys.append(current)
            means.append(mean)
            sds.append(sd)
            detection_rates.append(donor_detection.mean(axis=0))
            n_donors.append(count)
            n_cells.append(len(selected))
            print(f"cached cell_type={current} donors={count} cells={len(selected)}", flush=True)
    np.savez_compressed(
        args.output,
        source_h5ad=np.asarray(str(args.parse_h5ad)),
        genes=np.asarray(genes, dtype=str),
        cell_type=np.asarray(keys, dtype=str),
        mean=np.stack(means).astype(np.float32),
        sd=np.stack(sds).astype(np.float32),
        detection_rate=np.stack(detection_rates).astype(np.float32),
        n_donors=np.asarray(n_donors, dtype=np.int32),
        n_cells=np.asarray(n_cells, dtype=np.int32),
        seed=np.asarray(args.seed),
        max_cells_per_donor_celltype=np.asarray(args.max_cells_per_donor_celltype),
        excluded_donors=np.asarray(sorted(excluded), dtype=str),
    )
    print(json.dumps({
        "output": str(args.output),
        "n_cell_types": len(keys),
        "n_genes": len(genes),
        "source_h5ad": str(args.parse_h5ad),
        "excluded_donors": sorted(excluded),
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
