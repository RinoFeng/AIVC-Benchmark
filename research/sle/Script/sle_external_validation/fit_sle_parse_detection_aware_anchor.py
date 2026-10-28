#!/usr/bin/env python3
"""Fit a zero-preserving healthy/PBS anchor with independent donor validation."""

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
from sle_validation_utils import read_gene_list


def parse_grid(value: str) -> list[float]:
    result = sorted({float(item.strip()) for item in value.split(",") if item.strip()})
    if not result:
        raise ValueError("candidate grid cannot be empty")
    return result


def three_way_split(
    donors: list[str], tuning_fraction: float, validation_fraction: float, seed: int
) -> tuple[list[str], list[str], list[str]]:
    if len(donors) < 3:
        raise ValueError("at least three donors are required for three-way splitting")
    rng = np.random.default_rng(seed)
    shuffled = np.asarray(sorted(donors), dtype=object)
    rng.shuffle(shuffled)
    n_tuning = max(1, int(round(len(shuffled) * tuning_fraction)))
    n_validation = max(1, int(round(len(shuffled) * validation_fraction)))
    if n_tuning + n_validation >= len(shuffled):
        raise ValueError("tuning and validation fractions leave no calibration donors")
    tuning = sorted(shuffled[:n_tuning].tolist())
    validation = sorted(shuffled[n_tuning:n_tuning + n_validation].tolist())
    calibration = sorted(shuffled[n_tuning + n_validation:].tolist())
    return calibration, tuning, validation


def donor_detection(values: np.ndarray, labels: np.ndarray) -> tuple[np.ndarray, list[str]]:
    labels = labels.astype(str)
    donors = sorted(np.unique(labels))
    rates = np.stack([(values[labels == donor] > 0).mean(axis=0) for donor in donors])
    return rates, donors


def transform_metrics(
    means: np.ndarray,
    scale: np.ndarray,
    parse_mean: np.ndarray,
    observed: np.ndarray,
) -> dict[str, float]:
    raw = means * scale
    clipped = np.clip(raw, 0.0, 14.0)
    metrics = profile_metrics(clipped.mean(axis=0)[observed], parse_mean[observed])
    metrics["clipped_fraction"] = float(np.mean(raw != clipped))
    if len(means) >= 3:
        before_dist = pdist(means[:, observed], metric="euclidean")
        after_dist = pdist(clipped[:, observed], metric="euclidean")
        metrics["distance_preservation"] = safe_corr(before_dist, after_dist, "pearson")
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
    parser.add_argument("--min-detection-grid", default="0.01,0.05,0.10")
    parser.add_argument("--max-detection-diff-grid", default="0.10,0.20,0.30,0.40")
    parser.add_argument("--scale-shrinkage-grid", default="0.25,0.50,0.75,1.0")
    parser.add_argument("--scale-min", type=float, default=0.5)
    parser.add_argument("--scale-max", type=float, default=2.0)
    parser.add_argument("--min-anchored-gene-fraction", type=float, default=0.10)
    parser.add_argument("--min-after-pearson", type=float, default=0.80)
    parser.add_argument("--min-after-norm-ratio", type=float, default=0.75)
    parser.add_argument("--max-after-norm-ratio", type=float, default=1.25)
    parser.add_argument("--min-distance-preservation", type=float, default=0.90)
    parser.add_argument("--max-clipped-fraction", type=float, default=0.01)
    parser.add_argument("--max-median-detection-diff", type=float, default=0.15)
    parser.add_argument("--min-stratum-pass-fraction", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    if args.tuning_fraction <= 0 or args.validation_fraction <= 0:
        raise ValueError("tuning and validation fractions must be positive")
    if args.tuning_fraction + args.validation_fraction >= 1:
        raise ValueError("tuning + validation fractions must be less than one")

    genes = read_gene_list(args.gene_list)
    mapping = pd.read_csv(args.gene_mapping, sep="\t")
    observed = mapping["observed"].astype(bool).to_numpy()
    cache = np.load(args.parse_profile_cache, allow_pickle=False)
    if "detection_rate" not in cache.files:
        raise ValueError("Parse profile cache lacks detection_rate; rebuild it with the updated cache script")
    if not np.array_equal(cache["genes"].astype(str), np.asarray(genes, dtype=str)):
        raise ValueError("Parse profile cache gene order does not match")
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
    required = {"analysis_state", "Processing_Cohort", "mapped_cell_type", "donor_id"}
    missing = required - set(sle.obs.columns)
    if missing:
        raise KeyError(f"SLE reference is missing obs columns: {sorted(missing)}")
    sle_x = sle.X.toarray() if sp.issparse(sle.X) else np.asarray(sle.X)
    sle_x = sle_x.astype(np.float32, copy=False)
    sle_obs = sle.obs.copy()
    healthy = sle_obs["analysis_state"].astype(str).eq("healthy")

    min_detection_values = parse_grid(args.min_detection_grid)
    max_detection_diff_values = parse_grid(args.max_detection_diff_grid)
    shrinkage_values = parse_grid(args.scale_shrinkage_grid)

    cohort_keys: list[str] = []
    celltype_keys: list[str] = []
    shifts: list[np.ndarray] = []
    scales: list[np.ndarray] = []
    anchored_masks: list[np.ndarray] = []
    manifests: list[dict] = []
    split_rows: list[dict] = []
    validation_rows: list[dict] = []
    candidate_rows: list[dict] = []

    grouped = sle_obs.loc[healthy].groupby(["Processing_Cohort", "mapped_cell_type"], observed=True)
    for stratum_index, ((cohort, cell_type), frame) in enumerate(grouped):
        cohort, cell_type = str(cohort), str(cell_type)
        if cell_type not in parse_stats:
            continue
        row_indices = sle_obs.index.get_indexer(frame.index)
        values = sle_x[row_indices]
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
            manifests.append({
                "processing_cohort": cohort, "cell_type": cell_type,
                "status": "skipped_too_few_donors", "n_healthy_donors": len(donors),
                "n_calibration_donors": len(calibration), "n_tuning_donors": len(tuning),
                "n_validation_donors": len(validation),
            })
            continue
        donor_to_mean = dict(zip(donors, means))
        donor_to_detection = dict(zip(donors, detection))
        calibration_means = np.stack([donor_to_mean[donor] for donor in calibration])
        tuning_means = np.stack([donor_to_mean[donor] for donor in tuning])
        validation_means = np.stack([donor_to_mean[donor] for donor in validation])
        calibration_detection = np.stack([
            donor_to_detection[donor] for donor in calibration
        ]).mean(axis=0)
        parse_mean = parse_stats[cell_type]["mean"]
        parse_detection = parse_stats[cell_type]["detection"]
        calibration_mean = calibration_means.mean(axis=0)

        stratum_candidates: list[dict] = []
        for min_detection in min_detection_values:
            for max_detection_diff in max_detection_diff_values:
                safe = (
                    observed
                    & (calibration_detection >= min_detection)
                    & (parse_detection >= min_detection)
                    & (np.abs(calibration_detection - parse_detection) <= max_detection_diff)
                    & (calibration_mean > 1e-4)
                    & (parse_mean > 1e-4)
                )
                raw_ratio = np.divide(
                    parse_mean, np.maximum(calibration_mean, 1e-4),
                    out=np.ones_like(parse_mean),
                )
                for shrinkage in shrinkage_values:
                    scale = np.ones(len(genes), dtype=np.float32)
                    shrunk = np.exp(shrinkage * np.log(np.maximum(raw_ratio, 1e-6)))
                    scale[safe] = np.clip(shrunk[safe], args.scale_min, args.scale_max)
                    tuning_metrics = transform_metrics(
                        tuning_means, scale, parse_mean, observed
                    )
                    anchored_fraction = float(safe.sum() / max(observed.sum(), 1))
                    eligible = bool(
                        anchored_fraction >= args.min_anchored_gene_fraction
                        and tuning_metrics["clipped_fraction"] <= args.max_clipped_fraction
                        and np.isfinite(tuning_metrics["distance_preservation"])
                        and tuning_metrics["distance_preservation"] >= args.min_distance_preservation
                    )
                    objective = (
                        tuning_metrics["pearson"]
                        - 0.10 * abs(np.log2(max(tuning_metrics["norm_ratio"], 1e-8)))
                    )
                    row = {
                        "processing_cohort": cohort, "cell_type": cell_type,
                        "min_detection": min_detection,
                        "max_detection_diff": max_detection_diff,
                        "scale_shrinkage": shrinkage,
                        "n_anchored_genes": int(safe.sum()),
                        "anchored_gene_fraction": anchored_fraction,
                        **{f"tuning_{key}": value for key, value in tuning_metrics.items()},
                        "eligible": eligible, "objective": objective,
                        "scale": scale, "safe": safe,
                    }
                    stratum_candidates.append(row)
        eligible = [row for row in stratum_candidates if row["eligible"]]
        if not eligible:
            manifests.append({
                "processing_cohort": cohort, "cell_type": cell_type,
                "status": "no_eligible_candidate", "n_healthy_donors": len(donors),
            })
            for row in stratum_candidates:
                candidate_rows.append({k: v for k, v in row.items() if k not in {"scale", "safe"}})
            continue
        selected = max(eligible, key=lambda row: row["objective"])
        selected["selected"] = True
        for row in stratum_candidates:
            row.setdefault("selected", False)
            candidate_rows.append({k: v for k, v in row.items() if k not in {"scale", "safe"}})

        scale = selected["scale"]
        safe = selected["safe"]
        before = profile_metrics(
            validation_means.mean(axis=0)[observed], parse_mean[observed]
        )
        after = transform_metrics(validation_means, scale, parse_mean, observed)
        validation_detection = np.stack([
            donor_to_detection[donor] for donor in validation
        ]).mean(axis=0)
        median_detection_diff = float(np.median(
            np.abs(validation_detection[observed] - parse_detection[observed])
        ))
        median_anchored_detection_diff = float(np.median(
            np.abs(validation_detection[safe] - parse_detection[safe])
        ))
        fraction_large_detection_diff = float(np.mean(
            np.abs(validation_detection[observed] - parse_detection[observed]) > 0.25
        ))
        stratum_pass = bool(
            after["pearson"] >= args.min_after_pearson
            and args.min_after_norm_ratio <= after["norm_ratio"] <= args.max_after_norm_ratio
            and after["distance_preservation"] >= args.min_distance_preservation
            and after["clipped_fraction"] <= args.max_clipped_fraction
            and selected["anchored_gene_fraction"] >= args.min_anchored_gene_fraction
            and median_detection_diff <= args.max_median_detection_diff
        )

        cohort_keys.append(cohort)
        celltype_keys.append(cell_type)
        shifts.append(np.zeros(len(genes), dtype=np.float32))
        scales.append(scale.astype(np.float32))
        anchored_masks.append(safe.astype(bool))
        manifests.append({
            "processing_cohort": cohort, "cell_type": cell_type, "status": "fitted",
            "method": "detection_aware_scale", "n_healthy_donors": len(donors),
            "n_calibration_donors": len(calibration), "n_tuning_donors": len(tuning),
            "n_validation_donors": len(validation),
            "n_parse_donors": parse_stats[cell_type]["n_donors"],
            "n_parse_cells": parse_stats[cell_type]["n_cells"],
            "selected_min_detection": selected["min_detection"],
            "selected_max_detection_diff": selected["max_detection_diff"],
            "selected_scale_shrinkage": selected["scale_shrinkage"],
            "n_anchored_genes": selected["n_anchored_genes"],
            "anchored_gene_fraction": selected["anchored_gene_fraction"],
            "median_scale_anchored": float(np.median(scale[safe])),
            "median_abs_detection_diff_validation": median_detection_diff,
            "median_abs_detection_diff_anchored_validation": median_anchored_detection_diff,
            "fraction_observed_detection_diff_gt_0_25": fraction_large_detection_diff,
            "fraction_validation_values_clipped": after["clipped_fraction"],
            "validation_donor_distance_preservation": after["distance_preservation"],
            "stratum_pass": stratum_pass,
        })
        validation_rows.append({
            "processing_cohort": cohort, "cell_type": cell_type,
            **{f"before_{key}": value for key, value in before.items()},
            **{f"after_{key}": value for key, value in after.items()},
            "n_anchored_genes": selected["n_anchored_genes"],
            "anchored_gene_fraction": selected["anchored_gene_fraction"],
            "median_abs_detection_diff_validation": median_detection_diff,
            "median_abs_detection_diff_anchored_validation": median_anchored_detection_diff,
            "fraction_observed_detection_diff_gt_0_25": fraction_large_detection_diff,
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

    if not scales:
        pd.DataFrame(manifests).to_csv(
            args.outdir / "anchor_manifest.tsv", sep="\t", index=False
        )
        pd.DataFrame(candidate_rows).to_csv(
            args.outdir / "candidate_tuning_grid.tsv", sep="\t", index=False
        )
        raise RuntimeError(
            "no detection-aware anchor strata were fitted; diagnostics were written"
        )
    np.savez_compressed(
        args.outdir / "healthy_parse_detection_aware_anchor.npz",
        method=np.asarray("detection_aware_scale"), genes=np.asarray(genes, dtype=str),
        observed=observed, processing_cohort=np.asarray(cohort_keys, dtype=str),
        cell_type=np.asarray(celltype_keys, dtype=str),
        shift=np.stack(shifts), scale=np.stack(scales),
        anchored_gene_mask=np.stack(anchored_masks),
    )
    manifest = pd.DataFrame(manifests)
    validation = pd.DataFrame(validation_rows)
    candidates = pd.DataFrame(candidate_rows)
    manifest.to_csv(args.outdir / "anchor_manifest.tsv", sep="\t", index=False)
    validation.to_csv(args.outdir / "anchor_validation.tsv", sep="\t", index=False)
    candidates.to_csv(args.outdir / "candidate_tuning_grid.tsv", sep="\t", index=False)
    pd.DataFrame(split_rows).to_csv(args.outdir / "anchor_donor_split.tsv", sep="\t", index=False)

    pass_fraction = float(validation["stratum_pass"].mean())
    summary = {
        "method": "detection_aware_scale",
        "selection_design": "calibration fit, tuning candidate selection, independent validation gate",
        "n_fitted_strata": len(validation), "n_observed_genes": int(observed.sum()),
        "median_before_pearson": float(validation["before_pearson"].median()),
        "median_after_pearson": float(validation["after_pearson"].median()),
        "median_before_norm_ratio": float(validation["before_norm_ratio"].median()),
        "median_after_norm_ratio": float(validation["after_norm_ratio"].median()),
        "median_anchored_gene_fraction": float(validation["anchored_gene_fraction"].median()),
        "median_detection_diff_validation": float(
            validation["median_abs_detection_diff_validation"].median()
        ),
        "median_distance_preservation": float(validation["after_distance_preservation"].median()),
        "max_fraction_validation_values_clipped": float(
            validation["after_clipped_fraction"].max()
        ),
        "stratum_pass_fraction": pass_fraction,
        "required_stratum_pass_fraction": args.min_stratum_pass_fraction,
        "validation_pass": bool(pass_fraction >= args.min_stratum_pass_fraction),
        "validation_rule": (
            f"per stratum: Pearson >= {args.min_after_pearson}; norm ratio in "
            f"[{args.min_after_norm_ratio}, {args.max_after_norm_ratio}]; donor-distance "
            f"preservation >= {args.min_distance_preservation}; clipped fraction <= "
            f"{args.max_clipped_fraction}; anchored gene fraction >= "
            f"{args.min_anchored_gene_fraction}; median detection-rate difference <= "
            f"{args.max_median_detection_diff}; all strata must pass"
        ),
        "interpretation": "Healthy/PBS-only technical sensitivity analysis; not cytokine validation.",
    }
    (args.outdir / "anchor_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
