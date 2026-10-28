#!/usr/bin/env python3
"""Fit a donor-held-out healthy/PBS domain anchor without disease labels."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.spatial.distance import pdist

from assess_sle_parse_control_compatibility import (
    dense_rows_by_blocks,
    donor_balanced_rows,
    safe_corr,
)
from sle_validation_utils import read_column, read_gene_list


def profile_metrics(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    return {
        "pearson": safe_corr(x, y, "pearson"),
        "spearman": safe_corr(x, y, "spearman"),
        "norm_ratio": float(np.linalg.norm(x) / max(np.linalg.norm(y), 1e-12)),
        "median_abs_difference": float(np.median(np.abs(x - y))),
    }


def donor_means(values: np.ndarray, labels: np.ndarray) -> tuple[np.ndarray, list[str]]:
    labels = labels.astype(str)
    donors = sorted(np.unique(labels))
    return np.stack([values[labels == donor].mean(axis=0) for donor in donors]), donors


def stable_split(donors: list[str], validation_fraction: float, seed: int) -> tuple[list[str], list[str]]:
    if len(donors) < 2:
        raise ValueError("at least two healthy donors are required for calibration/validation splitting")
    rng = np.random.default_rng(seed)
    shuffled = np.asarray(sorted(donors), dtype=object)
    rng.shuffle(shuffled)
    n_validation = max(1, int(round(len(shuffled) * validation_fraction)))
    n_validation = min(n_validation, len(shuffled) - 1)
    validation = sorted(shuffled[:n_validation].tolist())
    calibration = sorted(shuffled[n_validation:].tolist())
    return calibration, validation


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-reference", type=Path, required=True)
    parser.add_argument("--parse-h5ad", type=Path, required=True)
    parser.add_argument("--parse-profile-cache", type=Path)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--gene-mapping", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--method", choices=("mean_shift", "location_scale"), default="mean_shift")
    parser.add_argument("--validation-fraction", type=float, default=0.33)
    parser.add_argument("--min-calibration-donors", type=int, default=4)
    parser.add_argument("--min-validation-donors", type=int, default=3)
    parser.add_argument("--scale-shrinkage", type=float, default=0.25)
    parser.add_argument("--scale-min", type=float, default=0.5)
    parser.add_argument("--scale-max", type=float, default=2.0)
    parser.add_argument("--min-after-pearson", type=float, default=0.80)
    parser.add_argument("--min-after-norm-ratio", type=float, default=0.75)
    parser.add_argument("--max-after-norm-ratio", type=float, default=1.25)
    parser.add_argument("--min-distance-preservation", type=float, default=0.90)
    parser.add_argument("--max-clipped-fraction", type=float, default=0.01)
    parser.add_argument(
        "--min-stratum-pass-fraction",
        type=float,
        default=1.0,
        help="Default 1.0 requires every fitted cohort-by-cell-type stratum to pass.",
    )
    parser.add_argument("--max-parse-donors-per-celltype", type=int, default=0)
    parser.add_argument("--max-parse-cells-per-donor-celltype", type=int, default=128)
    parser.add_argument("--parse-exclude-donors", default="")
    parser.add_argument("--row-block-size", type=int, default=4096)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if not 0 < args.validation_fraction < 1:
        raise ValueError("validation-fraction must be between 0 and 1")
    if not 0 <= args.scale_shrinkage <= 1:
        raise ValueError("scale-shrinkage must be between 0 and 1")
    if not 0 < args.min_stratum_pass_fraction <= 1:
        raise ValueError("min-stratum-pass-fraction must be in (0, 1]")
    args.outdir.mkdir(parents=True, exist_ok=True)

    genes = read_gene_list(args.gene_list)
    mapping = pd.read_csv(args.gene_mapping, sep="\t")
    observed = mapping["observed"].astype(bool).to_numpy()
    if len(genes) != len(observed):
        raise ValueError("gene list and mapping lengths differ")

    sle = ad.read_h5ad(args.sle_reference)
    required_obs = {"analysis_state", "Processing_Cohort", "mapped_cell_type", "donor_id"}
    missing_obs = required_obs - set(sle.obs.columns)
    if missing_obs:
        raise KeyError(f"SLE reference is missing obs columns: {sorted(missing_obs)}")
    sle_x = sle.X.toarray() if sp.issparse(sle.X) else np.asarray(sle.X)
    sle_x = sle_x.astype(np.float32, copy=False)
    sle_obs = sle.obs.copy()
    healthy = sle_obs["analysis_state"].astype(str).eq("healthy").to_numpy()
    cell_types = sorted(sle_obs.loc[healthy, "mapped_cell_type"].astype(str).unique())
    rng = np.random.default_rng(args.seed)
    parse_excluded = {
        value.strip() for value in args.parse_exclude_donors.split(",") if value.strip()
    }

    parse_stats: dict[str, tuple[np.ndarray, np.ndarray, int, int]] = {}
    if args.parse_profile_cache:
        cache = np.load(args.parse_profile_cache, allow_pickle=False)
        if not np.array_equal(cache["genes"].astype(str), np.asarray(genes, dtype=str)):
            raise ValueError("Parse profile cache gene list/order does not match")
        parse_stats = {
            str(cell_type): (
                cache["mean"][idx], cache["sd"][idx],
                int(cache["n_donors"][idx]), int(cache["n_cells"][idx]),
            )
            for idx, cell_type in enumerate(cache["cell_type"])
        }
    else:
        with h5py.File(args.parse_h5ad, "r") as handle:
            cytokine = read_column(handle["obs"], "cytokine").astype(str)
            parse_cell_type = read_column(handle["obs"], "cell_type").astype(str)
            parse_donor = read_column(handle["obs"], "donor").astype(str)
            matrix = handle["obsm/X_hvg"]
            if not isinstance(matrix, h5py.Dataset) or matrix.shape[1] != len(genes):
                raise ValueError("Parse obsm/X_hvg must be a dense matrix matching the model gene list")
            for cell_type in cell_types:
                candidates = np.flatnonzero(
                    (cytokine == "PBS") & (parse_cell_type == cell_type)
                    & ~np.isin(parse_donor, list(parse_excluded))
                )
                selected, _ = donor_balanced_rows(
                    candidates,
                    parse_donor,
                    args.max_parse_donors_per_celltype,
                    args.max_parse_cells_per_donor_celltype,
                    rng,
                )
                if len(selected) == 0:
                    continue
                values = dense_rows_by_blocks(matrix, selected, args.row_block_size)
                means, donors = donor_means(values, parse_donor[selected])
                parse_stats[cell_type] = (
                    means.mean(axis=0), means.std(axis=0), len(donors), len(selected),
                )

    cohort_keys: list[str] = []
    celltype_keys: list[str] = []
    shifts: list[np.ndarray] = []
    scales: list[np.ndarray] = []
    manifests: list[dict] = []
    split_rows: list[dict] = []
    validation_rows: list[dict] = []

    grouped = sle_obs.loc[healthy].groupby(["Processing_Cohort", "mapped_cell_type"], observed=True)
    for stratum_index, ((cohort, cell_type), frame) in enumerate(grouped):
        cohort = str(cohort)
        cell_type = str(cell_type)
        if cell_type not in parse_stats:
            continue
        row_indices = sle_obs.index.get_indexer(frame.index)
        values = sle_x[row_indices]
        labels = frame["donor_id"].astype(str).to_numpy()
        means, donors = donor_means(values, labels)
        calibration, validation = stable_split(
            donors, args.validation_fraction, args.seed + 1009 * (stratum_index + 1)
        )
        if len(calibration) < args.min_calibration_donors or len(validation) < args.min_validation_donors:
            manifests.append({
                "processing_cohort": cohort,
                "cell_type": cell_type,
                "status": "skipped_too_few_donors",
                "n_healthy_donors": len(donors),
                "n_calibration_donors": len(calibration),
                "n_validation_donors": len(validation),
            })
            continue
        donor_to_mean = dict(zip(donors, means))
        calibration_means = np.stack([donor_to_mean[donor] for donor in calibration])
        validation_means = np.stack([donor_to_mean[donor] for donor in validation])
        sle_mean = calibration_means.mean(axis=0)
        sle_sd = calibration_means.std(axis=0)
        parse_mean, parse_sd, n_parse_donors, n_parse_cells = parse_stats[cell_type]

        scale = np.ones(len(genes), dtype=np.float32)
        if args.method == "location_scale":
            raw_ratio = np.divide(
                parse_sd,
                np.maximum(sle_sd, 1e-4),
                out=np.ones_like(parse_sd),
            )
            shrunk = np.exp(args.scale_shrinkage * np.log(np.maximum(raw_ratio, 1e-6)))
            scale[observed] = np.clip(shrunk[observed], args.scale_min, args.scale_max)
        shift = np.zeros(len(genes), dtype=np.float32)
        shift[observed] = parse_mean[observed] - scale[observed] * sle_mean[observed]
        scale[~observed] = 1.0

        before_mean = validation_means.mean(axis=0)[observed]
        transformed = validation_means * scale + shift
        clipped = np.clip(transformed, 0.0, 14.0)
        after_mean = clipped.mean(axis=0)[observed]
        parse_observed = parse_mean[observed]
        before = profile_metrics(before_mean, parse_observed)
        after = profile_metrics(after_mean, parse_observed)
        distance_preservation = float("nan")
        if len(validation_means) >= 3:
            before_dist = pdist(validation_means[:, observed], metric="euclidean")
            after_dist = pdist(clipped[:, observed], metric="euclidean")
            distance_preservation = safe_corr(before_dist, after_dist, "pearson")

        cohort_keys.append(cohort)
        celltype_keys.append(cell_type)
        shifts.append(shift)
        scales.append(scale)
        clipped_fraction = float(np.mean(transformed != clipped))
        distance_pass = bool(
            np.isfinite(distance_preservation)
            and distance_preservation >= args.min_distance_preservation
        )
        stratum_pass = bool(
            after["pearson"] >= args.min_after_pearson
            and args.min_after_norm_ratio <= after["norm_ratio"] <= args.max_after_norm_ratio
            and distance_pass
            and clipped_fraction <= args.max_clipped_fraction
        )
        manifests.append({
            "processing_cohort": cohort,
            "cell_type": cell_type,
            "status": "fitted",
            "method": args.method,
            "n_healthy_donors": len(donors),
            "n_calibration_donors": len(calibration),
            "n_validation_donors": len(validation),
            "n_parse_donors": n_parse_donors,
            "n_parse_cells": n_parse_cells,
            "median_abs_shift_observed": float(np.median(np.abs(shift[observed]))),
            "median_scale_observed": float(np.median(scale[observed])),
            "fraction_validation_values_clipped": clipped_fraction,
            "validation_donor_distance_preservation": distance_preservation,
            "stratum_pass": stratum_pass,
        })
        validation_rows.append({
            "processing_cohort": cohort,
            "cell_type": cell_type,
            **{f"before_{key}": value for key, value in before.items()},
            **{f"after_{key}": value for key, value in after.items()},
            "fraction_validation_values_clipped": clipped_fraction,
            "validation_donor_distance_preservation": distance_preservation,
            "stratum_pass": stratum_pass,
        })
        for donor in calibration:
            split_rows.append({
                "processing_cohort": cohort, "cell_type": cell_type,
                "donor_id": donor, "anchor_split": "calibration",
            })
        for donor in validation:
            split_rows.append({
                "processing_cohort": cohort, "cell_type": cell_type,
                "donor_id": donor, "anchor_split": "validation",
            })

    if not shifts:
        raise RuntimeError("no anchor strata were fitted; inspect donor coverage and minimum donor settings")
    np.savez_compressed(
        args.outdir / "healthy_parse_anchor.npz",
        method=np.asarray(args.method),
        genes=np.asarray(genes, dtype=str),
        observed=observed,
        processing_cohort=np.asarray(cohort_keys, dtype=str),
        cell_type=np.asarray(celltype_keys, dtype=str),
        shift=np.stack(shifts).astype(np.float32),
        scale=np.stack(scales).astype(np.float32),
    )
    manifest = pd.DataFrame(manifests)
    validation = pd.DataFrame(validation_rows)
    manifest.to_csv(args.outdir / "anchor_manifest.tsv", sep="\t", index=False)
    pd.DataFrame(split_rows).to_csv(args.outdir / "anchor_donor_split.tsv", sep="\t", index=False)
    validation.to_csv(args.outdir / "anchor_validation.tsv", sep="\t", index=False)

    stratum_pass_fraction = float(validation["stratum_pass"].mean())
    summary = {
        "method": args.method,
        "n_fitted_strata": len(shifts),
        "n_observed_genes": int(observed.sum()),
        "median_before_pearson": float(validation["before_pearson"].median()),
        "median_after_pearson": float(validation["after_pearson"].median()),
        "median_before_norm_ratio": float(validation["before_norm_ratio"].median()),
        "median_after_norm_ratio": float(validation["after_norm_ratio"].median()),
        "median_distance_preservation": float(
            validation["validation_donor_distance_preservation"].median()
        ),
        "max_fraction_validation_values_clipped": float(
            validation["fraction_validation_values_clipped"].max()
        ),
        "stratum_pass_fraction": stratum_pass_fraction,
        "required_stratum_pass_fraction": args.min_stratum_pass_fraction,
        "validation_pass": bool(
            validation["after_pearson"].median() >= args.min_after_pearson
            and args.min_after_norm_ratio
            <= validation["after_norm_ratio"].median()
            <= args.max_after_norm_ratio
            and validation["validation_donor_distance_preservation"].median()
            >= args.min_distance_preservation
            and validation["fraction_validation_values_clipped"].max()
            <= args.max_clipped_fraction
            and stratum_pass_fraction >= args.min_stratum_pass_fraction
        ),
        "validation_rule": (
            f"median after Pearson >= {args.min_after_pearson}; median after norm ratio in "
            f"[{args.min_after_norm_ratio}, {args.max_after_norm_ratio}]; median donor-distance "
            f"preservation >= {args.min_distance_preservation}; maximum clipped fraction <= "
            f"{args.max_clipped_fraction}; stratum pass fraction >= "
            f"{args.min_stratum_pass_fraction}"
        ),
        "interpretation": (
            "Sensitivity analysis only. Passing this technical gate does not validate cytokine predictions."
        ),
    }
    (args.outdir / "anchor_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
