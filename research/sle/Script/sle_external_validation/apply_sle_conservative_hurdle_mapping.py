#!/usr/bin/env python3
"""Apply deterministic positive-to-zero thinning without positive imputation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp


MASK64 = np.uint64(0xFFFFFFFFFFFFFFFF)


def splitmix64(values: np.ndarray) -> np.ndarray:
    z = (values + np.uint64(0x9E3779B97F4A7C15)) & MASK64
    z = ((z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)) & MASK64
    z = ((z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)) & MASK64
    return z ^ (z >> np.uint64(31))


def deterministic_uniform(source_rows: np.ndarray, gene_indices: np.ndarray, seed: int) -> np.ndarray:
    keys = (
        source_rows.astype(np.uint64) * np.uint64(0xD6E8FEB86659FD93)
        ^ gene_indices.astype(np.uint64) * np.uint64(0xA5A3564E27F8862D)
        ^ np.uint64(seed)
    )
    return (splitmix64(keys) >> np.uint64(11)).astype(np.float64) / float(1 << 53)


def load_anchor(path: Path):
    data = np.load(path, allow_pickle=False)
    lookup = {
        (str(cohort), str(cell_type)): data["keep_probability"][idx]
        for idx, (cohort, cell_type) in enumerate(
            zip(data["processing_cohort"], data["cell_type"])
        )
    }
    return lookup, data["genes"].astype(str), int(data["seed"])


def thin_csr(
    matrix: sp.csr_matrix,
    obs: pd.DataFrame,
    lookup: dict,
    source_row_col: str,
    cohort_col: str,
    celltype_col: str,
    seed: int,
) -> tuple[sp.csr_matrix, pd.DataFrame]:
    result = matrix.copy().tocsr()
    source_rows = obs[source_row_col].astype(np.int64).to_numpy()
    cohorts = obs[cohort_col].astype(str).to_numpy()
    cell_types = obs[celltype_col].astype(str).to_numpy()
    audit: dict[tuple[str, str], list[int]] = {}
    for row in range(result.shape[0]):
        start, end = result.indptr[row], result.indptr[row + 1]
        if start == end:
            continue
        key = (cohorts[row], cell_types[row])
        if key not in lookup:
            raise KeyError(f"no hurdle parameters for cohort={key[0]}, cell_type={key[1]}")
        genes = result.indices[start:end]
        probabilities = lookup[key][genes]
        uniforms = deterministic_uniform(
            np.full(len(genes), source_rows[row], dtype=np.int64), genes, seed
        )
        drop = uniforms >= probabilities
        result.data[start:end][drop] = 0
        counts = audit.setdefault(key, [0, 0])
        counts[0] += int(drop.sum())
        counts[1] += int(len(drop))
    result.eliminate_zeros()
    rows = [{
        "processing_cohort": key[0], "cell_type": key[1],
        "n_original_nonzero": counts[1], "n_positive_values_thinned": counts[0],
        "fraction_positive_values_thinned": counts[0] / max(counts[1], 1),
    } for key, counts in sorted(audit.items())]
    return result, pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-h5ad", type=Path, required=True)
    parser.add_argument("--anchor", type=Path, required=True)
    parser.add_argument("--output-h5ad", type=Path, required=True)
    parser.add_argument("--audit-tsv", type=Path, required=True)
    parser.add_argument("--source-row-col", default="source_row")
    parser.add_argument("--cohort-col", default="Processing_Cohort")
    parser.add_argument("--celltype-col", default="mapped_cell_type")
    parser.add_argument("--seed", type=int)
    args = parser.parse_args()
    if args.input_h5ad.resolve() == args.output_h5ad.resolve():
        raise ValueError("in-place hurdle mapping is forbidden")
    args.output_h5ad.parent.mkdir(parents=True, exist_ok=True)
    args.audit_tsv.parent.mkdir(parents=True, exist_ok=True)
    lookup, genes, fitted_seed = load_anchor(args.anchor)
    seed = fitted_seed if args.seed is None else args.seed
    adata = ad.read_h5ad(args.input_h5ad)
    for column in (args.source_row_col, args.cohort_col, args.celltype_col):
        if column not in adata.obs:
            raise KeyError(f"input is missing obs column {column!r}")
    if not np.array_equal(adata.var_names.astype(str).to_numpy(), genes):
        raise ValueError("input gene order does not match hurdle anchor")
    matrix = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    mapped, audit = thin_csr(
        matrix, adata.obs, lookup, args.source_row_col,
        args.cohort_col, args.celltype_col, seed,
    )
    adata.X = mapped
    if "X_hvg" in adata.obsm:
        adata.obsm["X_hvg"] = mapped.copy()
    adata.uns["sle_parse_conservative_hurdle"] = {
        "anchor_file": str(args.anchor), "seed": seed,
        "rule": "positive-to-zero thinning only; no zero-to-positive imputation",
        "same_source_row_same_gene_same_mask": True,
    }
    audit.to_csv(args.audit_tsv, sep="\t", index=False)
    adata.write_h5ad(args.output_h5ad, compression="lzf")
    print(json.dumps({
        "input": str(args.input_h5ad), "output": str(args.output_h5ad),
        "n_rows": adata.n_obs, "n_genes": adata.n_vars, "seed": seed,
        "max_fraction_positive_values_thinned": float(
            audit["fraction_positive_values_thinned"].max()
        ),
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
