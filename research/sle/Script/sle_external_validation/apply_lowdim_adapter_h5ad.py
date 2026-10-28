#!/usr/bin/env python3
"""Apply a frozen low-dimensional adapter to an AnnData matrix in bounded blocks."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp

from lowdim_adapter_utils import load_adapter, transform_values


def dense_block(matrix, start: int, end: int) -> np.ndarray:
    block = matrix[start:end]
    return block.toarray() if sp.issparse(block) else np.asarray(block)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-h5ad", type=Path, required=True)
    parser.add_argument("--adapter", type=Path, required=True)
    parser.add_argument("--output-h5ad", type=Path, required=True)
    parser.add_argument("--matrix-key", default="X")
    parser.add_argument("--celltype-col", required=True)
    parser.add_argument("--donors", default="")
    parser.add_argument("--donor-col", default="donor_id")
    parser.add_argument("--row-block-size", type=int, default=4096)
    parser.add_argument("--compression", choices=("gzip", "lzf"), default="lzf")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    args.output_h5ad.parent.mkdir(parents=True, exist_ok=True)
    if args.output_h5ad.exists() and not args.force:
        raise FileExistsError(f"{args.output_h5ad} exists; use --force to overwrite")

    adata = ad.read_h5ad(args.input_h5ad)
    if args.celltype_col not in adata.obs:
        raise KeyError(f"missing obs column {args.celltype_col!r}")
    requested = [value.strip() for value in args.donors.split(",") if value.strip()]
    if requested:
        if args.donor_col not in adata.obs:
            raise KeyError(f"missing donor column {args.donor_col!r}")
        keep = adata.obs[args.donor_col].astype(str).isin(requested).to_numpy()
        missing = sorted(set(requested) - set(adata.obs.loc[keep, args.donor_col].astype(str)))
        if missing:
            raise ValueError(f"requested donors absent from input: {missing}")
        adata = adata[keep].copy()

    if args.matrix_key == "X":
        matrix = adata.X
    elif args.matrix_key in adata.obsm:
        matrix = adata.obsm[args.matrix_key]
    else:
        raise KeyError(f"missing matrix key {args.matrix_key!r}")
    adapter = load_adapter(args.adapter)
    labels = adata.obs[args.celltype_col].astype(str).to_numpy()
    output_blocks = []
    audits = []
    for start in range(0, adata.n_obs, args.row_block_size):
        end = min(start + args.row_block_size, adata.n_obs)
        transformed, local = transform_values(
            dense_block(matrix, start, end).astype(np.float32), labels[start:end], adapter
        )
        output_blocks.append(sp.csr_matrix(transformed) if args.matrix_key == "X" else transformed)
        for item in local:
            audits.append({"row_start": start, "row_end": end, **item})
        print(f"mapped_rows={end}/{adata.n_obs}", flush=True)
    if args.matrix_key == "X":
        mapped = sp.vstack(output_blocks, format="csr", dtype=np.float32)
        adata.X = mapped
        if "X_hvg" in adata.obsm and adata.obsm["X_hvg"].shape == mapped.shape:
            adata.obsm["X_hvg"] = mapped.copy()
    else:
        adata.obsm[args.matrix_key] = np.concatenate(output_blocks, axis=0).astype(np.float32)
    adata.uns["sle_parse_lowdim_adapter"] = {
        "adapter": str(args.adapter.resolve()),
        "method": str(adapter["method"]),
        "n_components": int(adapter["n_components"]),
        "strength": float(adapter["strength"]),
        "fit_used_disease_labels": False,
    }
    adata.write_h5ad(args.output_h5ad, compression=args.compression)
    audit = pd.DataFrame(audits)
    if not audit.empty:
        audit.groupby("cell_type", observed=True).agg(
            n_rows=("n_rows", "sum"),
            max_fraction_values_clipped=("fraction_values_clipped", "max"),
            mean_abs_change=("mean_abs_change", "mean"),
        ).reset_index().to_csv(args.output_h5ad.with_suffix(".mapping_audit.tsv"), sep="\t", index=False)
    summary = {
        "input": str(args.input_h5ad), "output": str(args.output_h5ad),
        "adapter": str(args.adapter), "matrix_key": args.matrix_key,
        "n_rows": int(adata.n_obs), "n_vars": int(adata.n_vars),
        "selected_donors": requested,
    }
    args.output_h5ad.with_suffix(".summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
