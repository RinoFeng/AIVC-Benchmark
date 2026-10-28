#!/usr/bin/env python3
"""Stress-test SLE-to-Parse mapping on unseen Parse donors and real cytokine deltas."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist

from apply_sle_conservative_hurdle_mapping import deterministic_uniform
from assess_sle_parse_control_compatibility import safe_corr
from fit_sle_parse_control_anchor import profile_metrics
from sle_hurdle_quantile_utils import map_positive_dense, thin_dense


def unique_knots(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ux, inverse = np.unique(x, return_inverse=True)
    uy = np.zeros(len(ux), dtype=np.float32)
    for idx in range(len(ux)):
        uy[idx] = np.max(y[inverse == idx])
    return ux, np.maximum.accumulate(uy)


def synthesize_shift(
    original: np.ndarray,
    source_rows: np.ndarray,
    keep: np.ndarray,
    source_knots: np.ndarray,
    target_knots: np.ndarray,
    valid: np.ndarray,
    strength: float,
    quantiles: np.ndarray,
    seed: int,
) -> tuple[np.ndarray, dict[str, float]]:
    """Approximate the inverse domain shift; zero insertion is synthetic-test only."""
    stressed = np.asarray(original, dtype=np.float32).copy()
    inserted = 0
    positive_total = int(np.sum(stressed > 0))
    mapped_positive = 0
    for gene in range(stressed.shape[1]):
        positive_rows = np.flatnonzero(stressed[:, gene] > 0)
        zero_rows = np.flatnonzero(stressed[:, gene] == 0)
        if valid[gene] and len(positive_rows):
            source_x, target_y = unique_knots(source_knots[gene], target_knots[gene])
            forward_y = source_x + np.float32(strength) * (target_y - source_x)
            forward_y = np.maximum.accumulate(forward_y)
            forward_y, inverse = np.unique(forward_y, return_inverse=True)
            inverse_x = np.zeros(len(forward_y), dtype=np.float32)
            for idx in range(len(forward_y)):
                inverse_x[idx] = np.max(source_x[inverse == idx])
            if len(forward_y) >= 2:
                stressed[positive_rows, gene] = np.interp(
                    stressed[positive_rows, gene], forward_y, inverse_x,
                    left=inverse_x[0], right=inverse_x[-1],
                ).astype(np.float32)
                mapped_positive += len(positive_rows)
        probability_keep = float(keep[gene])
        if probability_keep >= 1 or len(zero_rows) == 0:
            continue
        detection = len(positive_rows) / len(stressed)
        desired_detection = min(detection / max(probability_keep, 1e-8), 1.0)
        add_probability = max((desired_detection - detection) / max(1 - detection, 1e-8), 0.0)
        if add_probability <= 0:
            continue
        uniforms = deterministic_uniform(
            source_rows[zero_rows], np.full(len(zero_rows), gene, dtype=np.int64),
            seed + 104729,
        )
        add_rows = zero_rows[uniforms < add_probability]
        if len(add_rows) == 0:
            continue
        quantile_uniform = deterministic_uniform(
            source_rows[add_rows], np.full(len(add_rows), gene, dtype=np.int64),
            seed + 130363,
        )
        if valid[gene]:
            values = np.interp(
                quantile_uniform, quantiles, source_knots[gene],
                left=source_knots[gene, 0], right=source_knots[gene, -1],
            )
        elif len(positive_rows):
            positive_values = np.sort(stressed[positive_rows, gene])
            positions = np.minimum(
                (quantile_uniform * len(positive_values)).astype(int), len(positive_values) - 1
            )
            values = positive_values[positions]
        else:
            continue
        stressed[add_rows, gene] = np.maximum(values, np.finfo(np.float32).tiny)
        inserted += len(add_rows)
    return stressed, {
        "n_original_positive_values": positive_total,
        "n_inverse_quantile_mapped_positive_values": mapped_positive,
        "n_synthetic_zero_to_positive_insertions": inserted,
        "synthetic_insertion_fraction_vs_original_positive": inserted / max(positive_total, 1),
    }


def cosine(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.dot(x, y) / max(np.linalg.norm(x) * np.linalg.norm(y), 1e-12))


def delta_metrics(real: np.ndarray, recovered: np.ndarray) -> dict[str, float]:
    top = np.argsort(np.abs(real))[-min(100, len(real)):]
    return {
        "delta_pearson": safe_corr(real, recovered, "pearson"),
        "delta_spearman": safe_corr(real, recovered, "spearman"),
        "delta_cosine": cosine(real, recovered),
        "delta_norm_ratio": float(np.linalg.norm(recovered) / max(np.linalg.norm(real), 1e-12)),
        "delta_sign_match_real_top100": float(np.mean(np.sign(real[top]) == np.sign(recovered[top]))),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-stress-cache", type=Path, required=True)
    parser.add_argument("--anchor", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--min-recovered-pbs-pearson", type=float, default=0.80)
    parser.add_argument("--min-distance-preservation", type=float, default=0.90)
    parser.add_argument("--min-median-delta-pearson", type=float, default=0.80)
    parser.add_argument("--min-median-delta-cosine", type=float, default=0.80)
    parser.add_argument("--min-cytokine-rank-spearman", type=float, default=0.80)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    cache = np.load(args.parse_stress_cache, allow_pickle=False)
    anchor = np.load(args.anchor, allow_pickle=False)
    if not np.array_equal(cache["genes"].astype(str), anchor["genes"].astype(str)):
        raise ValueError("stress cache and anchor gene order differ")
    observed = anchor["observed"].astype(bool)
    values = cache["values"].astype(np.float32)
    donors = cache["donor"].astype(str)
    cell_types = cache["cell_type"].astype(str)
    cytokines = cache["cytokine"].astype(str)
    source_rows = cache["source_row"].astype(np.int64)
    seed = int(anchor["seed"])
    quantiles = anchor["quantiles"].astype(np.float32)

    stress_all = np.zeros_like(values)
    recovered_all = np.zeros_like(values)
    audit_rows: list[dict] = []
    profile_rows: list[dict] = []
    delta_rows: list[dict] = []
    rank_rows: list[dict] = []

    for idx, cell_type in enumerate(anchor["cell_type"].astype(str)):
        rows = np.flatnonzero(cell_types == cell_type)
        keep = anchor["keep_probability"][idx]
        source_knots = anchor["source_knots"][idx]
        target_knots = anchor["target_knots"][idx]
        valid = anchor["valid_quantile_gene"][idx]
        strength = float(anchor["mapping_strength"][idx])
        stressed, inverse_audit = synthesize_shift(
            values[rows], source_rows[rows], keep, source_knots, target_knots,
            valid, strength, quantiles, seed,
        )
        recovered_hurdle = thin_dense(stressed, source_rows[rows], keep, seed)
        recovered, forward_audit = map_positive_dense(
            recovered_hurdle, source_knots, target_knots, valid, strength
        )
        stress_all[rows] = stressed
        recovered_all[rows] = recovered
        audit_rows.append({
            "cell_type": cell_type, "n_rows": len(rows),
            "mapping_strength": strength, "n_quantile_mapped_genes": int(valid.sum()),
            **inverse_audit, **{f"forward_{k}": v for k, v in forward_audit.items()},
        })

        pbs_donor_means_before = []
        pbs_donor_means_recovered = []
        for donor in sorted(np.unique(donors[rows])):
            base = rows[(donors[rows] == donor) & (cytokines[rows] == "PBS")]
            if len(base) == 0:
                continue
            before_mean = values[base].mean(axis=0)
            recovered_mean = recovered_all[base].mean(axis=0)
            pbs_donor_means_before.append(before_mean)
            pbs_donor_means_recovered.append(recovered_mean)
            metrics = profile_metrics(before_mean[observed], recovered_mean[observed])
            profile_rows.append({
                "cell_type": cell_type, "donor": donor, "n_pbs_cells": len(base), **metrics,
            })
            local_delta_rows = []
            for condition in sorted(set(cytokines[rows]) - {"PBS"}):
                treated = rows[(donors[rows] == donor) & (cytokines[rows] == condition)]
                if len(treated) == 0:
                    continue
                original_delta = values[treated].mean(axis=0)[observed] - before_mean[observed]
                recovered_delta = (
                    recovered_all[treated].mean(axis=0)[observed] - recovered_mean[observed]
                )
                metric = delta_metrics(original_delta, recovered_delta)
                row = {
                    "cell_type": cell_type, "donor": donor, "cytokine": condition,
                    "n_treated_cells": len(treated),
                    "original_delta_norm": float(np.linalg.norm(original_delta)),
                    "recovered_delta_norm": float(np.linalg.norm(recovered_delta)),
                    **metric,
                }
                delta_rows.append(row)
                local_delta_rows.append(row)
            if len(local_delta_rows) >= 3:
                frame = pd.DataFrame(local_delta_rows)
                rank_rows.append({
                    "cell_type": cell_type, "donor": donor,
                    "n_cytokines": len(frame),
                    "cytokine_effect_norm_rank_spearman": safe_corr(
                        frame["original_delta_norm"].to_numpy(),
                        frame["recovered_delta_norm"].to_numpy(), "spearman",
                    ),
                })
        if len(pbs_donor_means_before) >= 3:
            before = np.stack(pbs_donor_means_before)[:, observed]
            recovered = np.stack(pbs_donor_means_recovered)[:, observed]
            distance = safe_corr(
                pdist(before, metric="euclidean"), pdist(recovered, metric="euclidean"), "pearson"
            )
            for row in profile_rows:
                if row["cell_type"] == cell_type:
                    row["celltype_donor_distance_preservation"] = distance

    audit = pd.DataFrame(audit_rows)
    profiles = pd.DataFrame(profile_rows)
    deltas = pd.DataFrame(delta_rows)
    ranks = pd.DataFrame(rank_rows)
    audit.to_csv(args.outdir / "stress_mapping_audit.tsv", sep="\t", index=False)
    profiles.to_csv(args.outdir / "pbs_recovery_by_donor_celltype.tsv", sep="\t", index=False)
    deltas.to_csv(args.outdir / "cytokine_delta_recovery.tsv", sep="\t", index=False)
    ranks.to_csv(args.outdir / "cytokine_rank_recovery.tsv", sep="\t", index=False)

    by_celltype = profiles.groupby("cell_type", observed=True).agg(
        median_pbs_pearson=("pearson", "median"),
        median_pbs_spearman=("spearman", "median"),
        median_pbs_norm_ratio=("norm_ratio", "median"),
        donor_distance_preservation=("celltype_donor_distance_preservation", "median"),
    ).reset_index()
    delta_ct = deltas.groupby("cell_type", observed=True).agg(
        median_delta_pearson=("delta_pearson", "median"),
        median_delta_spearman=("delta_spearman", "median"),
        median_delta_cosine=("delta_cosine", "median"),
        median_delta_sign_match_top100=("delta_sign_match_real_top100", "median"),
    ).reset_index()
    rank_ct = ranks.groupby("cell_type", observed=True)[
        "cytokine_effect_norm_rank_spearman"
    ].median().reset_index()
    by_celltype = by_celltype.merge(delta_ct, on="cell_type").merge(rank_ct, on="cell_type")
    by_celltype["stratum_pass"] = (
        by_celltype["median_pbs_pearson"].ge(args.min_recovered_pbs_pearson)
        & by_celltype["donor_distance_preservation"].ge(args.min_distance_preservation)
        & by_celltype["median_delta_pearson"].ge(args.min_median_delta_pearson)
        & by_celltype["median_delta_cosine"].ge(args.min_median_delta_cosine)
        & by_celltype["cytokine_effect_norm_rank_spearman"].ge(args.min_cytokine_rank_spearman)
    )
    by_celltype.to_csv(args.outdir / "stress_test_by_celltype.tsv", sep="\t", index=False)
    summary = {
        "test": "Parse held-out donor inverse-shift and forward-recovery stress test",
        "held_out_parse_donors": sorted(np.unique(donors).tolist()),
        "n_cell_types": int(by_celltype["cell_type"].nunique()),
        "n_cytokine_delta_comparisons": int(len(deltas)),
        "median_pbs_recovery_pearson": float(profiles["pearson"].median()),
        "median_donor_distance_preservation": float(by_celltype["donor_distance_preservation"].median()),
        "median_delta_pearson": float(deltas["delta_pearson"].median()),
        "median_delta_cosine": float(deltas["delta_cosine"].median()),
        "median_cytokine_effect_rank_spearman": float(
            ranks["cytokine_effect_norm_rank_spearman"].median()
        ),
        "stratum_pass_fraction": float(by_celltype["stratum_pass"].mean()),
        "stress_test_pass": bool(by_celltype["stratum_pass"].all()),
        "important_scope": (
            "This validates mapping recovery and preservation of real Parse cytokine deltas. "
            "It is not a State model prediction test and cannot override failed independent SLE validation."
        ),
        "synthetic_zero_insertion_scope": (
            "Zero-to-positive insertion is used only to synthesize the reverse stress condition; "
            "the deployable SLE-to-Parse mapping still forbids positive imputation."
        ),
    }
    (args.outdir / "stress_test_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
