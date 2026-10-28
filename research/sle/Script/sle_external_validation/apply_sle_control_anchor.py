#!/usr/bin/env python3
"""Apply a fitted healthy/PBS anchor to a State input H5AD without overwriting it."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp


def load_anchor(path: Path) -> tuple[dict[tuple[str, str], tuple[np.ndarray, np.ndarray]], dict]:
    data = np.load(path, allow_pickle=False)
    lookup = {
        (str(cohort), str(cell_type)): (data["shift"][idx], data["scale"][idx])
        for idx, (cohort, cell_type) in enumerate(zip(data["processing_cohort"], data["cell_type"]))
    }
    metadata = {
        "method": str(data["method"]),
        "genes": data["genes"].astype(str),
        "observed": data["observed"].astype(bool),
    }
    return lookup, metadata


def transform_matrix(
    matrix,
    obs: pd.DataFrame,
    lookup: dict[tuple[str, str], tuple[np.ndarray, np.ndarray]],
    cohort_col: str,
    celltype_col: str,
    block_size: int,
) -> tuple[np.ndarray, pd.DataFrame]:
    result = np.empty(matrix.shape, dtype=np.float32)
    audit: dict[tuple[str, str], list[int]] = {}
    cohorts = obs[cohort_col].astype(str).to_numpy()
    cell_types = obs[celltype_col].astype(str).to_numpy()
    for start in range(0, matrix.shape[0], block_size):
        end = min(start + block_size, matrix.shape[0])
        block = matrix[start:end]
        block = block.toarray() if sp.issparse(block) else np.asarray(block)
        block = block.astype(np.float32, copy=False)
        transformed = np.empty_like(block)
        block_cohorts = cohorts[start:end]
        block_cell_types = cell_types[start:end]
        for cohort, cell_type in sorted(set(zip(block_cohorts, block_cell_types))):
            key = (cohort, cell_type)
            if key not in lookup:
                raise KeyError(f"no anchor parameters for cohort={cohort}, cell_type={cell_type}")
            local = (block_cohorts == cohort) & (block_cell_types == cell_type)
            shift, scale = lookup[key]
            raw = block[local] * scale + shift
            clipped = np.clip(raw, 0.0, 14.0)
            transformed[local] = clipped
            counts = audit.setdefault(key, [0, 0])
            counts[0] += int(np.count_nonzero(raw != clipped))
            counts[1] += int(raw.size)
        result[start:end] = transformed
    rows = [
        {
            "processing_cohort": key[0],
            "cell_type": key[1],
            "n_values": counts[1],
            "n_values_clipped": counts[0],
            "fraction_values_clipped": counts[0] / max(counts[1], 1),
        }
        for key, counts in sorted(audit.items())
    ]
    return result, pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-h5ad", type=Path, required=True)
    parser.add_argument("--anchor", type=Path, required=True)
    parser.add_argument("--output-h5ad", type=Path, required=True)
    parser.add_argument("--audit-tsv", type=Path, required=True)
    parser.add_argument("--cohort-col", default="Processing_Cohort")
    parser.add_argument("--celltype-col", default="mapped_cell_type")
    parser.add_argument("--block-size", type=int, default=4096)
    parser.add_argument("--compression", choices=("gzip", "lzf"), default="lzf")
    args = parser.parse_args()
    if args.input_h5ad.resolve() == args.output_h5ad.resolve():
        raise ValueError("output must differ from input; in-place anchor application is forbidden")
    args.output_h5ad.parent.mkdir(parents=True, exist_ok=True)
    args.audit_tsv.parent.mkdir(parents=True, exist_ok=True)

    lookup, metadata = load_anchor(args.anchor)
    adata = ad.read_h5ad(args.input_h5ad)
    for column in (args.cohort_col, args.celltype_col):
        if column not in adata.obs:
            raise KeyError(f"input H5AD is missing obs column {column!r}")
    if adata.n_vars != len(metadata["genes"]):
        raise ValueError("input gene dimension does not match anchor")
    if not np.array_equal(adata.var_names.astype(str).to_numpy(), metadata["genes"]):
        raise ValueError("input var_names/order does not match anchor genes")

    anchored_x, audit = transform_matrix(
        adata.X,
        adata.obs,
        lookup,
        args.cohort_col,
        args.celltype_col,
        args.block_size,
    )
    adata.X = anchored_x
    if "X_hvg" in adata.obsm:
        anchored_hvg, audit_hvg = transform_matrix(
            adata.obsm["X_hvg"],
            adata.obs,
            lookup,
            args.cohort_col,
            args.celltype_col,
            args.block_size,
        )
        adata.obsm["X_hvg"] = anchored_hvg
        audit_hvg["matrix"] = "obsm/X_hvg"
    else:
        audit_hvg = pd.DataFrame()
    audit["matrix"] = "X"
    audit = pd.concat([audit, audit_hvg], ignore_index=True)
    audit.to_csv(args.audit_tsv, sep="\t", index=False)
    adata.uns["sle_parse_control_anchor"] = {
        "anchor_file": str(args.anchor),
        "method": metadata["method"],
        "fit_labels": "SLE healthy and Parse PBS only",
        "requires_inverse_transform_for_absolute-expression_evaluation": True,
    }
    adata.write_h5ad(args.output_h5ad, compression=args.compression)
    summary = {
        "input_h5ad": str(args.input_h5ad),
        "output_h5ad": str(args.output_h5ad),
        "method": metadata["method"],
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
        "max_fraction_values_clipped": float(audit["fraction_values_clipped"].max()),
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
