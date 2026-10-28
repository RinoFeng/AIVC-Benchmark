#!/usr/bin/env python3
"""Evaluate frozen ST+SE latent adapters on an untouched external healthy cohort."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from fit_sle_parse_lowdim_adapter import load_table, sample_groups
from fit_stse_advanced_latent_adapters import evaluate_adapter
from stse_latent_adapter_utils import apply_adapter, load_adapter


def parse_csv(value: str) -> list[str]:
    return [item.strip() for item in value.split(",") if item.strip()]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-h5ad", type=Path, required=True)
    parser.add_argument("--target-fit", type=Path, required=True)
    parser.add_argument("--target-validation", type=Path, required=True)
    parser.add_argument("--adapter-root", type=Path, required=True)
    parser.add_argument("--donors", required=True)
    parser.add_argument("--cell-types", required=True)
    parser.add_argument("--source-cohort", default="4.0")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--max-cells-per-donor-celltype", type=int, default=64)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    donors, cell_types = parse_csv(args.donors), parse_csv(args.cell_types)

    source, obs = load_table(args.source_h5ad, "X_state")
    keep = (
        obs.Processing_Cohort.astype(str).eq(args.source_cohort)
        & obs.analysis_state.astype(str).eq("healthy")
        & obs.donor_id.astype(str).isin(donors)
        & obs.mapped_cell_type.astype(str).isin(cell_types)
    )
    source, obs = source[keep], obs.loc[keep].copy()
    obs.index = np.arange(len(obs))
    source, obs = sample_groups(
        source, obs, "donor_id", "mapped_cell_type", set(donors), cell_types,
        args.max_cells_per_donor_celltype, args.seed,
    )
    observed = obs[["donor_id", "mapped_cell_type"]].astype(str).drop_duplicates()
    counts = observed.groupby("donor_id", observed=True).mapped_cell_type.nunique()
    if not counts.reindex(donors).fillna(0).eq(len(cell_types)).all():
        raise RuntimeError(f"incomplete external donor strata: {counts.to_dict()}")

    target_fit, fit_obs = load_table(args.target_fit, "X")
    target_val, val_obs = load_table(args.target_validation, "X")
    fit_keep = fit_obs.cytokine.astype(str).eq("PBS") & fit_obs.cell_type.astype(str).isin(cell_types)
    val_keep = val_obs.cytokine.astype(str).eq("PBS") & val_obs.cell_type.astype(str).isin(cell_types)
    target_fit, fit_obs = target_fit[fit_keep], fit_obs.loc[fit_keep].copy()
    target_val, val_obs = target_val[val_keep], val_obs.loc[val_keep].copy()
    fit_obs.index = np.arange(len(fit_obs)); val_obs.index = np.arange(len(val_obs))
    target_fit, fit_obs = sample_groups(target_fit, fit_obs, "donor", "cell_type",
                                         set(fit_obs.donor.astype(str)), cell_types, 64, args.seed + 1)
    target_val, val_obs = sample_groups(target_val, val_obs, "donor", "cell_type",
                                         set(val_obs.donor.astype(str)), cell_types, 64, args.seed + 2)
    residual = load_adapter(args.adapter_root / "residual_mlp/adapter.npz")
    eval_pca = PCA(n_components=residual["components"].shape[0])
    eval_pca.mean_ = residual["pca_mean"].astype(np.float32)
    eval_pca.components_ = residual["components"].astype(np.float32)

    summaries = []
    for variant in ("raw", "dataset_only", "diagonal", "residual_mlp"):
        adapter = load_adapter(args.adapter_root / variant / "adapter.npz")
        mapped = apply_adapter(source, obs.mapped_cell_type.astype(str).to_numpy(), adapter)
        summary, strata = evaluate_adapter(
            source, mapped, obs, target_fit, fit_obs, target_val, val_obs,
            np.arange(2048, dtype=np.int64), eval_pca,
        )
        summary.update({
            "variant": variant, "external_cohort": args.source_cohort,
            "external_donors": donors, "frozen_without_refit": True,
            "disease_labels_used": False,
        })
        strata.to_csv(args.outdir / f"{variant}.gate_by_celltype.tsv", sep="\t", index=False)
        (args.outdir / f"{variant}.gate_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        summaries.append(summary)
    pd.DataFrame(summaries).to_csv(args.outdir / "external_cohort_gate_summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(summaries)[[
        "variant", "median_after_profile_pearson", "median_after_norm_ratio",
        "domain_separability_auc", "full2058_domain_separability_auc", "gate_pass",
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
