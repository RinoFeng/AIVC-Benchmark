#!/usr/bin/env python3
"""Subset an AnnData matrix to an ordered gene list without changing cell metadata."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--compression", choices=("gzip", "lzf", "none"), default="lzf")
    args = parser.parse_args()

    genes = [line.strip() for line in args.gene_list.read_text().splitlines() if line.strip()]
    if len(genes) != len(set(genes)):
        raise ValueError("gene list contains duplicate names")
    source = ad.read_h5ad(args.input, backed="r")
    source_genes = pd.Index(source.var_names.astype(str))
    missing = sorted(set(genes) - set(source_genes))
    if missing:
        raise ValueError(f"input is missing {len(missing)} requested genes; examples={missing[:10]}")

    result = source[:, genes].to_memory()
    if result.var_names.astype(str).tolist() != genes:
        raise RuntimeError("output gene order does not match requested gene list")
    result.uns["ordered_gene_subset"] = {
        "source": str(args.input.resolve()),
        "gene_list": str(args.gene_list.resolve()),
        "gene_list_sha256": hashlib.sha256(("\n".join(genes) + "\n").encode()).hexdigest(),
        "n_genes": len(genes),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    compression = None if args.compression == "none" else args.compression
    result.write_h5ad(args.output, compression=compression)
    summary = {
        "input": str(args.input.resolve()),
        "output": str(args.output.resolve()),
        "n_cells": int(result.n_obs),
        "n_genes": int(result.n_vars),
        "gene_order_verified": True,
        "analysis_state_counts": (
            result.obs["analysis_state"].astype(str).value_counts().to_dict()
            if "analysis_state" in result.obs else {}
        ),
    }
    args.output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
