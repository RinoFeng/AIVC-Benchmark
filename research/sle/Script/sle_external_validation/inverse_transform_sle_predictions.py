#!/usr/bin/env python3
"""Return anchored State predictions to the original SLE expression coordinates."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp

from apply_sle_control_anchor import load_anchor


CONTEXT_PATTERN = re.compile(r"SLEEXT_C(?P<cohort>[^_]+)_(?:healthy|managed|flare)_.+")


def clean_context(value: str) -> str:
    value = str(value)
    return value.split(".", 1)[-1]


def cohort_from_context(value: str) -> str | None:
    match = CONTEXT_PATTERN.search(clean_context(value))
    return f"{match.group('cohort')}.0" if match else None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata-pred", type=Path, required=True)
    parser.add_argument("--anchor", type=Path, required=True)
    parser.add_argument("--output-h5ad", type=Path, required=True)
    parser.add_argument("--audit-tsv", type=Path, required=True)
    parser.add_argument("--context-col", default="donor")
    parser.add_argument("--celltype-col", default="cell_type")
    parser.add_argument("--block-size", type=int, default=4096)
    args = parser.parse_args()
    if args.adata_pred.resolve() == args.output_h5ad.resolve():
        raise ValueError("output must differ from input; in-place inverse transformation is forbidden")
    args.output_h5ad.parent.mkdir(parents=True, exist_ok=True)
    args.audit_tsv.parent.mkdir(parents=True, exist_ok=True)

    lookup, metadata = load_anchor(args.anchor)
    pred = ad.read_h5ad(args.adata_pred)
    for column in (args.context_col, args.celltype_col):
        if column not in pred.obs:
            raise KeyError(f"prediction H5AD is missing obs column {column!r}")
    if pred.n_vars != len(metadata["genes"]):
        raise ValueError("prediction gene dimension does not match anchor")

    contexts = pred.obs[args.context_col].astype(str).to_numpy()
    cohorts = np.asarray([cohort_from_context(value) for value in contexts], dtype=object)
    if any(value is None for value in cohorts):
        examples = contexts[[value is None for value in cohorts]][:3].tolist()
        raise ValueError(f"could not infer processing cohort from contexts such as {examples}")
    cell_types = pred.obs[args.celltype_col].astype(str).to_numpy()
    result = np.empty(pred.X.shape, dtype=np.float32)
    audit: dict[tuple[str, str], list[int]] = {}
    for start in range(0, pred.n_obs, args.block_size):
        end = min(start + args.block_size, pred.n_obs)
        block = pred.X[start:end]
        block = block.toarray() if sp.issparse(block) else np.asarray(block)
        block = block.astype(np.float32, copy=False)
        restored = np.empty_like(block)
        for cohort, cell_type in sorted(set(zip(cohorts[start:end], cell_types[start:end]))):
            key = (str(cohort), str(cell_type))
            if key not in lookup:
                raise KeyError(f"no anchor parameters for cohort={key[0]}, cell_type={key[1]}")
            local = (cohorts[start:end] == cohort) & (cell_types[start:end] == cell_type)
            shift, scale = lookup[key]
            raw = (block[local] - shift) / np.maximum(scale, 1e-6)
            clipped = np.clip(raw, 0.0, 14.0)
            restored[local] = clipped
            counts = audit.setdefault(key, [0, 0])
            counts[0] += int(np.count_nonzero(raw != clipped))
            counts[1] += int(raw.size)
        result[start:end] = restored
    pred.X = result
    pred.var_names = metadata["genes"]
    pred.uns["sle_parse_control_anchor_inverse"] = {
        "anchor_file": str(args.anchor),
        "method": metadata["method"],
        "coordinate_system": "SLE normalize_total_log1p",
    }
    pred.write_h5ad(args.output_h5ad, compression="lzf")
    audit_frame = pd.DataFrame([
        {
            "processing_cohort": key[0],
            "cell_type": key[1],
            "n_values": counts[1],
            "n_values_clipped": counts[0],
            "fraction_values_clipped": counts[0] / max(counts[1], 1),
        }
        for key, counts in sorted(audit.items())
    ])
    audit_frame.to_csv(args.audit_tsv, sep="\t", index=False)
    print(json.dumps({
        "input": str(args.adata_pred),
        "output": str(args.output_h5ad),
        "n_rows": pred.n_obs,
        "method": metadata["method"],
        "max_fraction_values_clipped": float(audit_frame["fraction_values_clipped"].max()),
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
