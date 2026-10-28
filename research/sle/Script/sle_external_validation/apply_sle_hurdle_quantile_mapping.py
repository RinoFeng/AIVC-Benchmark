#!/usr/bin/env python3
"""Apply deterministic hurdle thinning followed by positive-only quantile mapping."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp

from apply_sle_conservative_hurdle_mapping import thin_csr
from sle_hurdle_quantile_utils import map_positive_csr_by_stratum


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-h5ad", type=Path, required=True)
    parser.add_argument("--anchor", type=Path, required=True)
    parser.add_argument("--output-h5ad", type=Path, required=True)
    parser.add_argument("--audit-tsv", type=Path, required=True)
    parser.add_argument("--source-row-col", default="source_row")
    parser.add_argument("--cohort-col", default="Processing_Cohort")
    parser.add_argument("--celltype-col", default="mapped_cell_type")
    args = parser.parse_args()
    if args.input_h5ad.resolve() == args.output_h5ad.resolve():
        raise ValueError("in-place mapping is forbidden")
    args.output_h5ad.parent.mkdir(parents=True, exist_ok=True)
    args.audit_tsv.parent.mkdir(parents=True, exist_ok=True)

    anchor = np.load(args.anchor, allow_pickle=False)
    genes = anchor["genes"].astype(str)
    seed = int(anchor["seed"])
    keys = list(zip(anchor["processing_cohort"].astype(str), anchor["cell_type"].astype(str)))
    keep_lookup = {key: anchor["keep_probability"][idx] for idx, key in enumerate(keys)}
    quantile_lookup = {
        key: (
            anchor["source_knots"][idx], anchor["target_knots"][idx],
            anchor["valid_quantile_gene"][idx], float(anchor["mapping_strength"][idx]),
        )
        for idx, key in enumerate(keys)
    }

    adata = ad.read_h5ad(args.input_h5ad)
    if not np.array_equal(adata.var_names.astype(str).to_numpy(), genes):
        raise ValueError("input gene order does not match anchor")
    for column in (args.source_row_col, args.cohort_col, args.celltype_col):
        if column not in adata.obs:
            raise KeyError(f"input is missing obs column {column!r}")
    matrix = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    thinned, hurdle_audit = thin_csr(
        matrix, adata.obs, keep_lookup, args.source_row_col,
        args.cohort_col, args.celltype_col, seed,
    )
    mapped, quantile_audit = map_positive_csr_by_stratum(
        thinned, adata.obs, quantile_lookup, args.cohort_col, args.celltype_col
    )
    audit = hurdle_audit.merge(
        quantile_audit, on=["processing_cohort", "cell_type"], how="outer"
    )
    audit.to_csv(args.audit_tsv, sep="\t", index=False)
    adata.X = mapped
    if "X_hvg" in adata.obsm:
        adata.obsm["X_hvg"] = mapped.copy()
    adata.uns["sle_parse_hurdle_quantile"] = {
        "anchor_file": str(args.anchor),
        "seed": seed,
        "rule": "positive-to-zero thinning then monotonic positive-only quantile mapping",
        "zero_to_positive_forbidden": True,
        "same_source_row_same_gene_same_thinning_mask": True,
    }
    adata.write_h5ad(args.output_h5ad, compression="lzf")
    print(json.dumps({
        "input": str(args.input_h5ad), "output": str(args.output_h5ad),
        "n_rows": adata.n_obs, "n_genes": adata.n_vars,
        "max_thinned_positive_fraction": float(audit["fraction_positive_values_thinned"].max()),
        "max_saturation_fraction": float(audit["saturation_fraction"].max()),
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
