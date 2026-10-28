#!/usr/bin/env python3
"""Fit positive-only monotonic quantile maps after conservative hurdle thinning."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.spatial.distance import pdist

from assess_sle_parse_control_compatibility import safe_corr
from fit_sle_parse_control_anchor import donor_means, profile_metrics
from fit_sle_parse_detection_aware_anchor import donor_detection, parse_grid
from sle_hurdle_quantile_utils import (
    fit_positive_quantile_knots,
    map_positive_dense,
    thin_dense,
)
from sle_validation_utils import read_gene_list


def donor_balanced_parse(values: np.ndarray, donors: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    donor_means_values = []
    donor_detection_values = []
    for donor in sorted(np.unique(donors.astype(str))):
        block = values[donors.astype(str) == donor]
        donor_means_values.append(block.mean(axis=0))
        donor_detection_values.append((block > 0).mean(axis=0))
    return np.stack(donor_means_values).mean(axis=0), np.stack(donor_detection_values).mean(axis=0)


def empirical_metrics(
    before_values: np.ndarray,
    after_values: np.ndarray,
    donor_labels: np.ndarray,
    parse_mean: np.ndarray,
    parse_detection: np.ndarray,
    observed: np.ndarray,
) -> dict[str, float]:
    before_means, before_donors = donor_means(before_values, donor_labels)
    after_means, after_donors = donor_means(after_values, donor_labels)
    after_detection, detection_donors = donor_detection(after_values, donor_labels)
    if before_donors != after_donors or after_donors != detection_donors:
        raise RuntimeError("donor ordering differs across metrics")
    metrics = profile_metrics(after_means.mean(axis=0)[observed], parse_mean[observed])
    metrics["detection_mae"] = float(np.mean(np.abs(
        after_detection.mean(axis=0)[observed] - parse_detection[observed]
    )))
    metrics["distance_preservation"] = safe_corr(
        pdist(before_means[:, observed], metric="euclidean"),
        pdist(after_means[:, observed], metric="euclidean"),
        "pearson",
    )
    return metrics


def select_rows(obs: pd.DataFrame, cohort: str, cell_type: str, donors: set[str]) -> np.ndarray:
    return np.flatnonzero(
        obs["analysis_state"].astype(str).eq("healthy").to_numpy()
        & obs["Processing_Cohort"].astype(str).eq(cohort).to_numpy()
        & obs["mapped_cell_type"].astype(str).eq(cell_type).to_numpy()
        & obs["donor_id"].astype(str).isin(donors).to_numpy()
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-reference", type=Path, required=True)
    parser.add_argument("--parse-cell-cache", type=Path, required=True)
    parser.add_argument("--hurdle-anchor", type=Path, required=True)
    parser.add_argument("--donor-split", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--gene-mapping", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument(
        "--quantiles",
        default="0.001,0.005,0.01,0.05,0.10,0.25,0.50,0.75,0.90,0.95,0.99,0.995,0.999",
    )
    parser.add_argument("--strength-grid", default="0.25,0.50,0.75,1.0")
    parser.add_argument("--min-positive-cells", type=int, default=16)
    parser.add_argument("--min-mapped-gene-fraction", type=float, default=0.10)
    parser.add_argument("--max-tuning-saturation", type=float, default=0.05)
    parser.add_argument("--min-tuning-distance-preservation", type=float, default=0.70)
    parser.add_argument("--min-after-pearson", type=float, default=0.80)
    parser.add_argument("--min-after-spearman", type=float, default=0.75)
    parser.add_argument("--min-after-norm-ratio", type=float, default=0.75)
    parser.add_argument("--max-after-norm-ratio", type=float, default=1.25)
    parser.add_argument("--min-distance-preservation", type=float, default=0.90)
    parser.add_argument("--max-detection-mae", type=float, default=0.10)
    parser.add_argument("--max-validation-saturation", type=float, default=0.05)
    parser.add_argument("--min-stratum-pass-fraction", type=float, default=1.0)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    genes = np.asarray(read_gene_list(args.gene_list), dtype=str)
    observed = pd.read_csv(args.gene_mapping, sep="\t")["observed"].astype(bool).to_numpy()
    quantiles = np.asarray(parse_grid(args.quantiles), dtype=np.float32)
    strengths = parse_grid(args.strength_grid)

    hurdle = np.load(args.hurdle_anchor, allow_pickle=False)
    parse = np.load(args.parse_cell_cache, allow_pickle=False)
    for current in (hurdle["genes"].astype(str), parse["genes"].astype(str)):
        if not np.array_equal(current, genes):
            raise ValueError("gene list/order mismatch")
    hurdle_lookup = {
        (str(c), str(t)): hurdle["keep_probability"][idx].astype(np.float32)
        for idx, (c, t) in enumerate(zip(hurdle["processing_cohort"], hurdle["cell_type"]))
    }
    seed = int(hurdle["seed"])
    split = pd.read_csv(args.donor_split, sep="\t", dtype=str)

    sle = ad.read_h5ad(args.sle_reference)
    x = sle.X.toarray() if sp.issparse(sle.X) else np.asarray(sle.X)
    x = x.astype(np.float32, copy=False)
    obs = sle.obs.copy()
    source_rows = obs["source_row"].astype(np.int64).to_numpy()

    cohort_keys: list[str] = []
    celltype_keys: list[str] = []
    source_knots_all: list[np.ndarray] = []
    target_knots_all: list[np.ndarray] = []
    valid_all: list[np.ndarray] = []
    strengths_all: list[float] = []
    candidate_rows: list[dict] = []
    validation_rows: list[dict] = []
    manifest_rows: list[dict] = []

    for key, keep in sorted(hurdle_lookup.items()):
        cohort, cell_type = key
        key_split = split[
            split["processing_cohort"].eq(cohort) & split["cell_type"].eq(cell_type)
        ]
        split_donors = {
            name: set(key_split.loc[key_split["anchor_split"].eq(name), "donor_id"])
            for name in ("calibration", "tuning", "validation")
        }
        parse_mask = parse["cell_type"].astype(str) == cell_type
        parse_values = parse["values"][parse_mask].astype(np.float32)
        parse_donors = parse["donor"][parse_mask].astype(str)
        if len(parse_values) == 0:
            raise RuntimeError(f"no Parse PBS cached cells for {cell_type}")
        parse_mean, parse_detection = donor_balanced_parse(parse_values, parse_donors)

        rows_by_split = {
            name: select_rows(obs, cohort, cell_type, donors)
            for name, donors in split_donors.items()
        }
        calibration_rows = rows_by_split["calibration"]
        calibration_thinned = thin_dense(
            x[calibration_rows], source_rows[calibration_rows], keep, seed
        )
        source_knots, target_knots, valid = fit_positive_quantile_knots(
            calibration_thinned, parse_values, quantiles, observed,
            args.min_positive_cells,
        )
        mapped_gene_fraction = float(valid.sum() / max(observed.sum(), 1))

        tuning_rows = rows_by_split["tuning"]
        tuning_before = x[tuning_rows]
        tuning_hurdle = thin_dense(
            tuning_before, source_rows[tuning_rows], keep, seed
        )
        before_metrics = empirical_metrics(
            tuning_before, tuning_before, obs.iloc[tuning_rows]["donor_id"].astype(str).to_numpy(),
            parse_mean, parse_detection, observed,
        )
        hurdle_metrics = empirical_metrics(
            tuning_before, tuning_hurdle, obs.iloc[tuning_rows]["donor_id"].astype(str).to_numpy(),
            parse_mean, parse_detection, observed,
        )
        local_candidates: list[dict] = []
        for strength in strengths:
            mapped, audit = map_positive_dense(
                tuning_hurdle, source_knots, target_knots, valid, strength
            )
            metrics = empirical_metrics(
                tuning_before, mapped,
                obs.iloc[tuning_rows]["donor_id"].astype(str).to_numpy(),
                parse_mean, parse_detection, observed,
            )
            eligible = bool(
                mapped_gene_fraction >= args.min_mapped_gene_fraction
                and audit["saturation_fraction"] <= args.max_tuning_saturation
                and metrics["distance_preservation"] >= args.min_tuning_distance_preservation
                and 0.75 <= metrics["norm_ratio"] <= 1.25
            )
            objective = (
                metrics["pearson"] + 0.10 * metrics["spearman"]
                - 0.10 * abs(np.log2(max(metrics["norm_ratio"], 1e-8)))
                - 0.10 * metrics["detection_mae"]
                - 0.05 * audit["saturation_fraction"]
            )
            row = {
                "processing_cohort": cohort, "cell_type": cell_type,
                "mapping_strength": strength,
                "n_quantile_mapped_genes": int(valid.sum()),
                "mapped_gene_fraction": mapped_gene_fraction,
                **{f"tuning_{k}": v for k, v in metrics.items()},
                **{f"tuning_{k}": v for k, v in audit.items()},
                "eligible": eligible, "objective": objective,
            }
            local_candidates.append(row)
        eligible = [row for row in local_candidates if row["eligible"]]
        if not eligible:
            diagnostic = pd.DataFrame(local_candidates)
            diagnostic.to_csv(
                args.outdir / f"failed_candidates.{cohort}.{cell_type.replace(' ', '_')}.tsv",
                sep="\t", index=False,
            )
            print(diagnostic.to_string(index=False), flush=True)
            raise RuntimeError(
                f"no eligible positive quantile candidate for {key}; "
                f"diagnostics saved under {args.outdir}"
            )
        selected = max(eligible, key=lambda row: row["objective"])
        for row in local_candidates:
            row["selected"] = row is selected
            candidate_rows.append(row)

        validation_idx = rows_by_split["validation"]
        validation_before = x[validation_idx]
        validation_hurdle = thin_dense(
            validation_before, source_rows[validation_idx], keep, seed
        )
        validation_mapped, validation_audit = map_positive_dense(
            validation_hurdle, source_knots, target_knots, valid,
            float(selected["mapping_strength"]),
        )
        labels = obs.iloc[validation_idx]["donor_id"].astype(str).to_numpy()
        before = empirical_metrics(
            validation_before, validation_before, labels,
            parse_mean, parse_detection, observed,
        )
        hurdle_only = empirical_metrics(
            validation_before, validation_hurdle, labels,
            parse_mean, parse_detection, observed,
        )
        after = empirical_metrics(
            validation_before, validation_mapped, labels,
            parse_mean, parse_detection, observed,
        )
        stratum_pass = bool(
            after["pearson"] >= args.min_after_pearson
            and after["spearman"] >= args.min_after_spearman
            and args.min_after_norm_ratio <= after["norm_ratio"] <= args.max_after_norm_ratio
            and after["distance_preservation"] >= args.min_distance_preservation
            and after["detection_mae"] <= args.max_detection_mae
            and validation_audit["saturation_fraction"] <= args.max_validation_saturation
        )
        validation_rows.append({
            "processing_cohort": cohort, "cell_type": cell_type,
            **{f"before_{k}": v for k, v in before.items()},
            **{f"hurdle_{k}": v for k, v in hurdle_only.items()},
            **{f"after_{k}": v for k, v in after.items()},
            **{f"after_{k}": v for k, v in validation_audit.items()},
            "n_quantile_mapped_genes": int(valid.sum()),
            "mapped_gene_fraction": mapped_gene_fraction,
            "selected_mapping_strength": selected["mapping_strength"],
            "stratum_pass": stratum_pass,
        })
        manifest_rows.append({
            "processing_cohort": cohort, "cell_type": cell_type, "status": "fitted",
            "n_calibration_donors": len(split_donors["calibration"]),
            "n_tuning_donors": len(split_donors["tuning"]),
            "n_validation_donors": len(split_donors["validation"]),
            "n_parse_donors": int(len(np.unique(parse_donors))),
            "n_parse_cells": int(len(parse_values)),
            "selected_mapping_strength": selected["mapping_strength"],
            "n_quantile_mapped_genes": int(valid.sum()),
            "mapped_gene_fraction": mapped_gene_fraction,
            "tuning_before_pearson": before_metrics["pearson"],
            "tuning_hurdle_pearson": hurdle_metrics["pearson"],
            "stratum_pass": stratum_pass,
        })
        cohort_keys.append(cohort)
        celltype_keys.append(cell_type)
        source_knots_all.append(source_knots)
        target_knots_all.append(target_knots)
        valid_all.append(valid)
        strengths_all.append(float(selected["mapping_strength"]))

    validation = pd.DataFrame(validation_rows)
    pd.DataFrame(candidate_rows).to_csv(
        args.outdir / "candidate_tuning_grid.tsv", sep="\t", index=False
    )
    pd.DataFrame(manifest_rows).to_csv(
        args.outdir / "anchor_manifest.tsv", sep="\t", index=False
    )
    validation.to_csv(args.outdir / "anchor_validation.tsv", sep="\t", index=False)
    np.savez_compressed(
        args.outdir / "healthy_parse_hurdle_quantile_anchor.npz",
        method=np.asarray("conservative_hurdle_positive_monotonic_quantile"),
        genes=genes, observed=observed, quantiles=quantiles,
        processing_cohort=np.asarray(cohort_keys, dtype=str),
        cell_type=np.asarray(celltype_keys, dtype=str),
        keep_probability=np.stack([hurdle_lookup[k] for k in zip(cohort_keys, celltype_keys)]),
        source_knots=np.stack(source_knots_all), target_knots=np.stack(target_knots_all),
        valid_quantile_gene=np.stack(valid_all),
        mapping_strength=np.asarray(strengths_all, dtype=np.float32), seed=np.asarray(seed),
    )
    pass_fraction = float(validation["stratum_pass"].mean())
    summary = {
        "method": "conservative_hurdle_positive_monotonic_quantile",
        "mapping_rule": "positive-to-zero thinning plus monotonic positive-only quantile mapping; zero-to-positive forbidden",
        "selection_design": "calibration fit, tuning strength selection, independent donor validation",
        "n_fitted_strata": len(validation),
        "n_observed_genes": int(observed.sum()),
        "median_before_pearson": float(validation["before_pearson"].median()),
        "median_hurdle_pearson": float(validation["hurdle_pearson"].median()),
        "median_after_pearson": float(validation["after_pearson"].median()),
        "median_after_spearman": float(validation["after_spearman"].median()),
        "median_after_norm_ratio": float(validation["after_norm_ratio"].median()),
        "median_after_detection_mae": float(validation["after_detection_mae"].median()),
        "median_after_distance_preservation": float(validation["after_distance_preservation"].median()),
        "median_after_saturation_fraction": float(validation["after_saturation_fraction"].median()),
        "median_mapped_gene_fraction": float(validation["mapped_gene_fraction"].median()),
        "stratum_pass_fraction": pass_fraction,
        "required_stratum_pass_fraction": args.min_stratum_pass_fraction,
        "validation_pass": bool(pass_fraction >= args.min_stratum_pass_fraction),
        "validation_rule": (
            f"per stratum Pearson >= {args.min_after_pearson}; Spearman >= {args.min_after_spearman}; "
            f"norm ratio in [{args.min_after_norm_ratio}, {args.max_after_norm_ratio}]; "
            f"donor-distance preservation >= {args.min_distance_preservation}; detection MAE <= "
            f"{args.max_detection_mae}; positive-tail saturation <= {args.max_validation_saturation}; "
            "all strata must pass"
        ),
        "managed_cells_used_for_fit": False,
    }
    (args.outdir / "anchor_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
