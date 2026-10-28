#!/usr/bin/env python3
"""Fit a healthy/PBS-only hurdle anchor that can only thin positive values."""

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
from fit_sle_parse_detection_aware_anchor import (
    donor_detection,
    parse_grid,
    three_way_split,
)
from sle_validation_utils import read_gene_list


def expected_metrics(
    means: np.ndarray,
    detection: np.ndarray,
    keep_probability: np.ndarray,
    parse_mean: np.ndarray,
    parse_detection: np.ndarray,
    observed: np.ndarray,
) -> dict[str, float]:
    mapped_means = means * keep_probability
    mapped_detection = detection * keep_probability
    metrics = profile_metrics(
        mapped_means.mean(axis=0)[observed], parse_mean[observed]
    )
    metrics["detection_mae"] = float(np.mean(np.abs(
        mapped_detection.mean(axis=0)[observed] - parse_detection[observed]
    )))
    if len(means) >= 3:
        metrics["distance_preservation"] = safe_corr(
            pdist(means[:, observed], metric="euclidean"),
            pdist(mapped_means[:, observed], metric="euclidean"),
            "pearson",
        )
    else:
        metrics["distance_preservation"] = float("nan")
    return metrics


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-reference", type=Path, required=True)
    parser.add_argument("--parse-profile-cache", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--gene-mapping", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--tuning-fraction", type=float, default=0.25)
    parser.add_argument("--validation-fraction", type=float, default=0.25)
    parser.add_argument("--min-calibration-donors", type=int, default=8)
    parser.add_argument("--min-tuning-donors", type=int, default=4)
    parser.add_argument("--min-validation-donors", type=int, default=4)
    parser.add_argument("--detection-excess-grid", default="0.00,0.02,0.05,0.10")
    parser.add_argument("--min-keep-probability-grid", default="0.10,0.25,0.50")
    parser.add_argument("--thinning-strength-grid", default="0.25,0.50,0.75,1.0")
    parser.add_argument("--min-thinned-gene-fraction", type=float, default=0.05)
    parser.add_argument("--max-thinned-gene-fraction", type=float, default=0.75)
    parser.add_argument("--min-after-pearson", type=float, default=0.80)
    parser.add_argument("--min-after-norm-ratio", type=float, default=0.75)
    parser.add_argument("--max-after-norm-ratio", type=float, default=1.25)
    parser.add_argument("--min-distance-preservation", type=float, default=0.90)
    parser.add_argument("--max-detection-mae", type=float, default=0.10)
    parser.add_argument("--min-stratum-pass-fraction", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    genes = read_gene_list(args.gene_list)
    observed = pd.read_csv(args.gene_mapping, sep="\t")["observed"].astype(bool).to_numpy()
    cache = np.load(args.parse_profile_cache, allow_pickle=False)
    if "detection_rate" not in cache.files:
        raise ValueError("Parse cache lacks detection_rate")
    if not np.array_equal(cache["genes"].astype(str), np.asarray(genes, dtype=str)):
        raise ValueError("Parse cache gene order does not match")
    parse_stats = {
        str(cell_type): {
            "mean": cache["mean"][idx].astype(np.float32),
            "detection": cache["detection_rate"][idx].astype(np.float32),
            "n_donors": int(cache["n_donors"][idx]),
            "n_cells": int(cache["n_cells"][idx]),
        }
        for idx, cell_type in enumerate(cache["cell_type"])
    }

    sle = ad.read_h5ad(args.sle_reference)
    x = sle.X.toarray() if sp.issparse(sle.X) else np.asarray(sle.X)
    x = x.astype(np.float32, copy=False)
    obs = sle.obs.copy()
    healthy = obs["analysis_state"].astype(str).eq("healthy")
    excess_grid = parse_grid(args.detection_excess_grid)
    min_keep_grid = parse_grid(args.min_keep_probability_grid)
    strength_grid = parse_grid(args.thinning_strength_grid)

    cohort_keys: list[str] = []
    celltype_keys: list[str] = []
    keep_probabilities: list[np.ndarray] = []
    thinned_masks: list[np.ndarray] = []
    split_rows: list[dict] = []
    candidate_rows: list[dict] = []
    manifest_rows: list[dict] = []
    validation_rows: list[dict] = []

    grouped = obs.loc[healthy].groupby(["Processing_Cohort", "mapped_cell_type"], observed=True)
    for stratum_index, ((cohort, cell_type), frame) in enumerate(grouped):
        cohort, cell_type = str(cohort), str(cell_type)
        if cell_type not in parse_stats:
            continue
        indices = obs.index.get_indexer(frame.index)
        values = x[indices]
        labels = frame["donor_id"].astype(str).to_numpy()
        means, donors = donor_means(values, labels)
        detection, detection_donors = donor_detection(values, labels)
        if donors != detection_donors:
            raise RuntimeError("donor mean and detection ordering differ")
        calibration, tuning, validation = three_way_split(
            donors, args.tuning_fraction, args.validation_fraction,
            args.seed + 1009 * (stratum_index + 1),
        )
        if (
            len(calibration) < args.min_calibration_donors
            or len(tuning) < args.min_tuning_donors
            or len(validation) < args.min_validation_donors
        ):
            manifest_rows.append({
                "processing_cohort": cohort, "cell_type": cell_type,
                "status": "skipped_too_few_donors",
            })
            continue
        donor_index = {donor: idx for idx, donor in enumerate(donors)}
        calibration_means = np.stack([means[donor_index[d]] for d in calibration])
        calibration_detection = np.stack([
            detection[donor_index[d]] for d in calibration
        ])
        tuning_means = np.stack([means[donor_index[d]] for d in tuning])
        tuning_detection = np.stack([detection[donor_index[d]] for d in tuning])
        validation_means = np.stack([means[donor_index[d]] for d in validation])
        validation_detection = np.stack([detection[donor_index[d]] for d in validation])
        sle_detection = calibration_detection.mean(axis=0)
        parse_mean = parse_stats[cell_type]["mean"]
        parse_detection = parse_stats[cell_type]["detection"]
        before_tuning = expected_metrics(
            tuning_means, tuning_detection, np.ones(len(genes), dtype=np.float32),
            parse_mean, parse_detection, observed,
        )

        stratum_candidates: list[dict] = []
        ratio = np.divide(
            parse_detection, np.maximum(sle_detection, 1e-8),
            out=np.ones_like(sle_detection),
        )
        for excess in excess_grid:
            thinnable = observed & (sle_detection > parse_detection + excess) & (sle_detection > 0)
            for min_keep in min_keep_grid:
                for strength in strength_grid:
                    keep = np.ones(len(genes), dtype=np.float32)
                    base = np.maximum(np.minimum(ratio, 1.0), min_keep)
                    keep[thinnable] = np.power(base[thinnable], strength)
                    metrics = expected_metrics(
                        tuning_means, tuning_detection, keep,
                        parse_mean, parse_detection, observed,
                    )
                    fraction = float(thinnable.sum() / max(observed.sum(), 1))
                    eligible = bool(
                        args.min_thinned_gene_fraction <= fraction <= args.max_thinned_gene_fraction
                        and np.isfinite(metrics["distance_preservation"])
                        and metrics["distance_preservation"] >= args.min_distance_preservation
                        and metrics["detection_mae"] < before_tuning["detection_mae"]
                    )
                    objective = (
                        metrics["pearson"]
                        - 0.10 * abs(np.log2(max(metrics["norm_ratio"], 1e-8)))
                        - 0.20 * metrics["detection_mae"]
                    )
                    row = {
                        "processing_cohort": cohort, "cell_type": cell_type,
                        "detection_excess": excess,
                        "min_keep_probability": min_keep,
                        "thinning_strength": strength,
                        "n_thinned_genes": int(thinnable.sum()),
                        "thinned_gene_fraction": fraction,
                        "mean_keep_probability_observed": float(keep[observed].mean()),
                        **{f"tuning_{key}": value for key, value in metrics.items()},
                        "eligible": eligible, "objective": objective,
                        "keep": keep, "thinnable": thinnable,
                    }
                    stratum_candidates.append(row)
        eligible_rows = [row for row in stratum_candidates if row["eligible"]]
        if not eligible_rows:
            for row in stratum_candidates:
                candidate_rows.append({k: v for k, v in row.items() if k not in {"keep", "thinnable"}})
            manifest_rows.append({
                "processing_cohort": cohort, "cell_type": cell_type,
                "status": "no_eligible_candidate",
            })
            continue
        selected = max(eligible_rows, key=lambda row: row["objective"])
        selected["selected"] = True
        for row in stratum_candidates:
            row.setdefault("selected", False)
            candidate_rows.append({k: v for k, v in row.items() if k not in {"keep", "thinnable"}})

        keep = selected["keep"]
        thinnable = selected["thinnable"]
        before = expected_metrics(
            validation_means, validation_detection,
            np.ones(len(genes), dtype=np.float32),
            parse_mean, parse_detection, observed,
        )
        after = expected_metrics(
            validation_means, validation_detection, keep,
            parse_mean, parse_detection, observed,
        )
        stratum_pass = bool(
            after["pearson"] >= args.min_after_pearson
            and args.min_after_norm_ratio <= after["norm_ratio"] <= args.max_after_norm_ratio
            and after["distance_preservation"] >= args.min_distance_preservation
            and after["detection_mae"] <= args.max_detection_mae
            and after["detection_mae"] < before["detection_mae"]
        )
        cohort_keys.append(cohort)
        celltype_keys.append(cell_type)
        keep_probabilities.append(keep.astype(np.float32))
        thinned_masks.append(thinnable.astype(bool))
        manifest_rows.append({
            "processing_cohort": cohort, "cell_type": cell_type, "status": "fitted",
            "method": "conservative_hurdle_thinning", "n_healthy_donors": len(donors),
            "n_calibration_donors": len(calibration), "n_tuning_donors": len(tuning),
            "n_validation_donors": len(validation),
            "n_parse_donors": parse_stats[cell_type]["n_donors"],
            "n_parse_cells": parse_stats[cell_type]["n_cells"],
            "selected_detection_excess": selected["detection_excess"],
            "selected_min_keep_probability": selected["min_keep_probability"],
            "selected_thinning_strength": selected["thinning_strength"],
            "n_thinned_genes": selected["n_thinned_genes"],
            "thinned_gene_fraction": selected["thinned_gene_fraction"],
            "mean_keep_probability_observed": selected["mean_keep_probability_observed"],
            "stratum_pass": stratum_pass,
        })
        validation_rows.append({
            "processing_cohort": cohort, "cell_type": cell_type,
            **{f"before_{key}": value for key, value in before.items()},
            **{f"after_{key}": value for key, value in after.items()},
            "n_thinned_genes": selected["n_thinned_genes"],
            "thinned_gene_fraction": selected["thinned_gene_fraction"],
            "mean_keep_probability_observed": selected["mean_keep_probability_observed"],
            "stratum_pass": stratum_pass,
        })
        for donor in calibration:
            split_rows.append({"processing_cohort": cohort, "cell_type": cell_type,
                               "donor_id": donor, "anchor_split": "calibration"})
        for donor in tuning:
            split_rows.append({"processing_cohort": cohort, "cell_type": cell_type,
                               "donor_id": donor, "anchor_split": "tuning"})
        for donor in validation:
            split_rows.append({"processing_cohort": cohort, "cell_type": cell_type,
                               "donor_id": donor, "anchor_split": "validation"})

    manifest = pd.DataFrame(manifest_rows)
    validation = pd.DataFrame(validation_rows)
    pd.DataFrame(candidate_rows).to_csv(
        args.outdir / "candidate_tuning_grid.tsv", sep="\t", index=False
    )
    manifest.to_csv(args.outdir / "anchor_manifest.tsv", sep="\t", index=False)
    pd.DataFrame(split_rows).to_csv(
        args.outdir / "anchor_donor_split.tsv", sep="\t", index=False
    )
    if not keep_probabilities:
        raise RuntimeError("no conservative hurdle strata were fitted")
    validation.to_csv(args.outdir / "anchor_validation.tsv", sep="\t", index=False)
    np.savez_compressed(
        args.outdir / "healthy_parse_conservative_hurdle_anchor.npz",
        method=np.asarray("conservative_hurdle_thinning"),
        genes=np.asarray(genes, dtype=str), observed=observed,
        processing_cohort=np.asarray(cohort_keys, dtype=str),
        cell_type=np.asarray(celltype_keys, dtype=str),
        keep_probability=np.stack(keep_probabilities),
        thinned_gene_mask=np.stack(thinned_masks), seed=np.asarray(args.seed),
    )
    pass_fraction = float(validation["stratum_pass"].mean())
    summary = {
        "method": "conservative_hurdle_thinning",
        "mapping_rule": "positive-to-zero thinning only; zero-to-positive imputation forbidden",
        "selection_design": "calibration fit, tuning candidate selection, independent validation gate",
        "n_fitted_strata": len(validation), "n_observed_genes": int(observed.sum()),
        "median_before_pearson": float(validation["before_pearson"].median()),
        "median_after_pearson": float(validation["after_pearson"].median()),
        "median_before_norm_ratio": float(validation["before_norm_ratio"].median()),
        "median_after_norm_ratio": float(validation["after_norm_ratio"].median()),
        "median_before_detection_mae": float(validation["before_detection_mae"].median()),
        "median_after_detection_mae": float(validation["after_detection_mae"].median()),
        "median_distance_preservation": float(validation["after_distance_preservation"].median()),
        "median_thinned_gene_fraction": float(validation["thinned_gene_fraction"].median()),
        "stratum_pass_fraction": pass_fraction,
        "required_stratum_pass_fraction": args.min_stratum_pass_fraction,
        "validation_pass": bool(pass_fraction >= args.min_stratum_pass_fraction),
        "validation_rule": (
            f"per stratum: Pearson >= {args.min_after_pearson}; norm ratio in "
            f"[{args.min_after_norm_ratio}, {args.max_after_norm_ratio}]; donor-distance "
            f"preservation >= {args.min_distance_preservation}; detection MAE <= "
            f"{args.max_detection_mae} and lower than before; all strata must pass"
        ),
        "important_limit": "Expected thinning metrics; empirical mapping is materialized only after gate pass.",
    }
    (args.outdir / "anchor_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
