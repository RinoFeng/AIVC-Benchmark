#!/usr/bin/env python3
"""Build paired original/recovered Parse inputs for frozen ST+HVG stress testing."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp

from sle_hurdle_quantile_utils import map_positive_dense, thin_dense
from stress_test_parse_hurdle_quantile_mapping import synthesize_shift


def write_variant(
    values: np.ndarray,
    donors: np.ndarray,
    cell_types: np.ndarray,
    source_rows: np.ndarray,
    genes: np.ndarray,
    conditions: list[str],
    all_cytokines: list[str],
    all_cell_types: list[str],
    variant: str,
    outdir: Path,
) -> dict:
    blocks = []
    obs_blocks = []
    base_obs = pd.DataFrame({
        "external_donor": donors,
        "source_row": source_rows,
        "cell_type": cell_types,
    })
    base_obs["donor"] = (
        "PARSE_STRESS_" + base_obs["external_donor"].astype(str) + "__"
        + base_obs["cell_type"].astype(str).str.replace(" ", "_", regex=False)
    )
    for condition in conditions:
        blocks.append(sp.csr_matrix(values))
        frame = base_obs.copy()
        frame["cytokine"] = condition
        frame["stress_variant"] = variant
        frame.index = [
            f"parse_{row}__{variant}__{condition}" for row in source_rows
        ]
        obs_blocks.append(frame)
    matrix = sp.vstack(blocks, format="csr", dtype=np.float32)
    obs = pd.concat(obs_blocks)
    order = pd.DataFrame({
        "context": obs["donor"].astype(str).to_numpy(),
        "cytokine": obs["cytokine"].astype(str).to_numpy(),
        "source_row": obs["source_row"].to_numpy(),
        "position": np.arange(len(obs)),
    }).sort_values(["context", "cytokine", "source_row", "position"], kind="mergesort")[
        "position"
    ].to_numpy()
    matrix = matrix[order]
    obs = obs.iloc[order].copy()
    obs["cell_type"] = pd.Categorical(obs["cell_type"].astype(str), categories=all_cell_types)
    obs["cytokine"] = pd.Categorical(obs["cytokine"].astype(str), categories=all_cytokines)
    adata = ad.AnnData(
        X=matrix,
        obs=obs,
        var=pd.DataFrame(index=pd.Index(genes.astype(str), name="gene")),
    )
    adata.var_names.name = None
    adata.var["gene_name"] = adata.var_names.astype(str)
    adata.obsm["X_hvg"] = matrix.copy()
    adata.uns["log1p"] = {"base": None}
    adata.uns["stress_test"] = {
        "variant": variant,
        "source": "held-out Parse donor PBS cells",
        "synthetic_non_pbs_rows": True,
    }
    dataset_dir = outdir / variant / "state_input"
    dataset_dir.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(dataset_dir / "train_data.h5ad", compression="lzf")
    dataset_name = f"parse_hurdle_quantile_stress_{variant}"
    contexts = sorted(obs["donor"].astype(str).unique())
    lines = [
        "[datasets]", f'{dataset_name} = "{dataset_dir}"', "",
        "[training]", f'{dataset_name} = "train"', "", "[zeroshot]",
        *[f'"{dataset_name}.{context}" = "test"' for context in contexts],
        "", "[fewshot]", "",
    ]
    (outdir / variant / "stress_state.toml").write_text("\n".join(lines))
    return {
        "variant": variant, "h5ad": str(dataset_dir / "train_data.h5ad"),
        "toml": str(outdir / variant / "stress_state.toml"),
        "n_rows": adata.n_obs, "n_contexts": len(contexts),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-stress-cache", type=Path, required=True)
    parser.add_argument("--anchor", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--all-cytokines", type=Path, required=True)
    parser.add_argument("--all-cell-types", type=Path, required=True)
    parser.add_argument(
        "--conditions",
        default=(
            "PBS,IFN-alpha1,IFN-beta,IFN-omega,IFN-gamma,BAFF,APRIL,"
            "IL-6,IL-10,IL-21,TNF-alpha,GM-CSF,EGF"
        ),
    )
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    cache = np.load(args.parse_stress_cache, allow_pickle=False)
    anchor = np.load(args.anchor, allow_pickle=False)
    if not np.array_equal(cache["genes"].astype(str), anchor["genes"].astype(str)):
        raise ValueError("cache and anchor gene order differ")
    pbs = cache["cytokine"].astype(str) == "PBS"
    original = cache["values"][pbs].astype(np.float32)
    donors = cache["donor"][pbs].astype(str)
    cell_types = cache["cell_type"][pbs].astype(str)
    source_rows = cache["source_row"][pbs].astype(np.int64)
    recovered = np.zeros_like(original)
    audit_rows = []
    seed = int(anchor["seed"])
    for idx, cell_type in enumerate(anchor["cell_type"].astype(str)):
        rows = np.flatnonzero(cell_types == cell_type)
        keep = anchor["keep_probability"][idx]
        source_knots = anchor["source_knots"][idx]
        target_knots = anchor["target_knots"][idx]
        valid = anchor["valid_quantile_gene"][idx]
        strength = float(anchor["mapping_strength"][idx])
        stressed, inverse_audit = synthesize_shift(
            original[rows], source_rows[rows], keep, source_knots, target_knots,
            valid, strength, anchor["quantiles"], seed,
        )
        thinned = thin_dense(stressed, source_rows[rows], keep, seed)
        mapped, forward_audit = map_positive_dense(
            thinned, source_knots, target_knots, valid, strength
        )
        recovered[rows] = mapped
        audit_rows.append({
            "cell_type": cell_type, "n_pbs_cells": len(rows),
            **inverse_audit, **{f"forward_{k}": v for k, v in forward_audit.items()},
        })
    pd.DataFrame(audit_rows).to_csv(
        args.outdir / "model_stress_input_mapping_audit.tsv", sep="\t", index=False
    )
    conditions = [x.strip() for x in args.conditions.split(",") if x.strip()]
    all_cytokines = [x.strip() for x in args.all_cytokines.read_text().splitlines() if x.strip()]
    all_cell_types = [x.strip() for x in args.all_cell_types.read_text().splitlines() if x.strip()]
    if not set(conditions).issubset(all_cytokines):
        raise ValueError("stress conditions are not a subset of the model cytokine vocabulary")
    if not set(cell_types).issubset(all_cell_types):
        raise ValueError("stress cell types are not a subset of the model cell-type vocabulary")
    manifests = [
        write_variant(
            matrix, donors, cell_types, source_rows, anchor["genes"],
            conditions, all_cytokines, all_cell_types, variant, args.outdir,
        )
        for matrix, variant in ((original, "original"), (recovered, "recovered"))
    ]
    summary = {
        "design": "paired frozen ST+HVG prediction from original and recovered held-out Parse PBS",
        "held_out_donors": sorted(np.unique(donors).tolist()),
        "conditions": conditions,
        "variants": manifests,
    }
    (args.outdir / "model_stress_input_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
