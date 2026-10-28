#!/usr/bin/env python3
"""Split a compact AnnData reference into disjoint donor subsets."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad


def parse_csv(value: str) -> list[str]:
    return [item.strip() for item in value.split(",") if item.strip()]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--donor-col", default="donor")
    parser.add_argument("--validation-donors", required=True)
    parser.add_argument("--fit-out", type=Path, required=True)
    parser.add_argument("--validation-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    args = parser.parse_args()

    data = ad.read_h5ad(args.input)
    if args.donor_col not in data.obs:
        raise KeyError(f"missing donor column {args.donor_col!r}")
    validation_donors = set(parse_csv(args.validation_donors))
    available = set(data.obs[args.donor_col].astype(str))
    missing = validation_donors - available
    if missing:
        raise ValueError(f"validation donors absent from input: {sorted(missing)}")

    validation_mask = data.obs[args.donor_col].astype(str).isin(validation_donors).to_numpy()
    fit = data[~validation_mask].copy()
    validation = data[validation_mask].copy()
    if not fit.n_obs or not validation.n_obs:
        raise ValueError("both fit and validation subsets must contain cells")
    if set(fit.obs[args.donor_col].astype(str)) & set(validation.obs[args.donor_col].astype(str)):
        raise RuntimeError("donor leakage detected after split")

    args.fit_out.parent.mkdir(parents=True, exist_ok=True)
    args.validation_out.parent.mkdir(parents=True, exist_ok=True)
    fit.write_h5ad(args.fit_out, compression="gzip")
    validation.write_h5ad(args.validation_out, compression="gzip")
    summary = {
        "input": str(args.input),
        "donor_column": args.donor_col,
        "fit_donors": sorted(set(fit.obs[args.donor_col].astype(str))),
        "validation_donors": sorted(set(validation.obs[args.donor_col].astype(str))),
        "fit_shape": list(fit.shape),
        "validation_shape": list(validation.shape),
        "donor_overlap": [],
    }
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    args.summary_out.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
