#!/usr/bin/env python3
"""Quantify within-cohort healthy-donor heterogeneity and compare it with Parse PBS shift."""

from __future__ import annotations

import argparse
import itertools
import json
import logging
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import spearmanr


def safe_pearson(x: np.ndarray, y: np.ndarray) -> float:
    if np.std(x) <= 1e-12 or np.std(y) <= 1e-12:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def safe_spearman(x: np.ndarray, y: np.ndarray) -> float:
    if np.std(x) <= 1e-12 or np.std(y) <= 1e-12:
        return float("nan")
    return float(spearmanr(x, y).statistic)


def profile_metrics(x: np.ndarray, y: np.ndarray, scale_norm: float) -> dict[str, float]:
    x_norm = float(np.linalg.norm(x))
    y_norm = float(np.linalg.norm(y))
    return {
        "pearson": safe_pearson(x, y),
        "spearman": safe_spearman(x, y),
        "cosine": float(np.dot(x, y) / max(x_norm * y_norm, 1e-12)),
        "l2_distance": float(np.linalg.norm(x - y)),
        "normalized_l2_distance": float(np.linalg.norm(x - y) / max(scale_norm, 1e-12)),
        "abs_log2_norm_ratio": float(abs(np.log2((x_norm + 1e-12) / (y_norm + 1e-12)))),
    }


def dense_mean(matrix, rows: np.ndarray) -> np.ndarray:
    block = matrix[rows]
    mean = block.mean(axis=0)
    return np.asarray(mean).ravel().astype(np.float64)


def quantiles(values: pd.Series, prefix: str) -> dict[str, float]:
    return {
        f"{prefix}_min": float(values.min()),
        f"{prefix}_q25": float(values.quantile(0.25)),
        f"{prefix}_median": float(values.median()),
        f"{prefix}_q75": float(values.quantile(0.75)),
        f"{prefix}_max": float(values.max()),
    }


def make_plots(summary: pd.DataFrame, pairwise: pd.DataFrame, outdir: Path) -> None:
    cell_types = summary["cell_type"].tolist()
    pairwise_values = [
        pairwise.loc[pairwise["cell_type"].eq(cell_type), "pearson"].dropna().to_numpy()
        for cell_type in cell_types
    ]
    cross = summary["sle_consensus_vs_parse_pearson"].to_numpy()

    fig, ax = plt.subplots(figsize=(12, 6.8))
    bp = ax.boxplot(pairwise_values, tick_labels=cell_types, patch_artist=True, showfliers=False)
    for box in bp["boxes"]:
        box.set(facecolor="#9ecae1", edgecolor="#24557a", alpha=0.85)
    ax.scatter(
        np.arange(1, len(cell_types) + 1), cross,
        marker="D", s=80, color="#c0392b", edgecolor="white", linewidth=0.8,
        label="SLE healthy consensus vs Parse PBS",
        zorder=4,
    )
    ax.set_ylim(-0.05, 1.03)
    ax.set_ylabel("Pearson correlation across 1,840 observed HVGs", fontsize=13)
    ax.set_xlabel("Cell type", fontsize=13)
    ax.set_title("Within-cohort healthy donor similarity vs cross-dataset similarity", fontsize=16, pad=15)
    ax.tick_params(axis="x", labelrotation=20, labelsize=11)
    ax.tick_params(axis="y", labelsize=11)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="lower right", fontsize=11, frameon=True)
    fig.tight_layout()
    fig.savefig(outdir / "healthy_pairwise_pearson_vs_parse.png", dpi=300)
    fig.savefig(outdir / "healthy_pairwise_pearson_vs_parse.pdf")
    plt.close(fig)

    ratios = summary["cross_domain_l2_over_within_donor_pair_l2"].to_numpy()
    fig, ax = plt.subplots(figsize=(11.5, 6.5))
    bars = ax.bar(cell_types, ratios, color="#e58b4b", edgecolor="#6f3c16", alpha=0.9)
    ax.axhline(1.0, color="#333333", linestyle="--", linewidth=1.5, label="Within-donor-pair median")
    for bar, value in zip(bars, ratios):
        ax.text(
            bar.get_x() + bar.get_width() / 2, bar.get_height(), f"{value:.1f}x",
            ha="center", va="bottom", fontsize=11,
        )
    ax.set_ylabel("Cross-dataset L2 / within-SLE donor-pair L2", fontsize=13)
    ax.set_xlabel("Cell type", fontsize=13)
    ax.set_title("How large is the Parse-SLE shift relative to healthy-person heterogeneity?", fontsize=16, pad=15)
    ax.tick_params(axis="x", labelrotation=20, labelsize=11)
    ax.tick_params(axis="y", labelsize=11)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=11)
    fig.tight_layout()
    fig.savefig(outdir / "cross_domain_vs_within_donor_distance.png", dpi=300)
    fig.savefig(outdir / "cross_domain_vs_within_donor_distance.pdf")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-h5ad", type=Path, required=True)
    parser.add_argument("--gene-mapping", type=Path, required=True)
    parser.add_argument("--parse-profile-cache", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--state", default="healthy")
    parser.add_argument("--state-col", default="analysis_state")
    parser.add_argument("--cohort-col", default="Processing_Cohort")
    parser.add_argument("--celltype-col", default="mapped_cell_type")
    parser.add_argument("--donor-col", default="donor_id")
    parser.add_argument("--min-cells-per-donor-celltype", type=int, default=32)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    mapping = pd.read_csv(args.gene_mapping, sep="\t")
    observed = mapping["observed"].astype(bool).to_numpy()
    reference = ad.read_h5ad(args.reference_h5ad)
    required = {args.state_col, args.cohort_col, args.celltype_col, args.donor_col}
    missing = required - set(reference.obs.columns)
    if missing:
        raise KeyError(f"reference obs is missing columns: {sorted(missing)}")
    if reference.n_vars != len(observed):
        raise ValueError("gene mapping length does not match reference n_vars")

    cache = np.load(args.parse_profile_cache, allow_pickle=False)
    if not np.array_equal(cache["genes"].astype(str), reference.var_names.astype(str).to_numpy()):
        raise ValueError("Parse cache gene order does not match reference var_names")
    parse_means = {
        str(cell_type): cache["mean"][idx].astype(np.float64)[observed]
        for idx, cell_type in enumerate(cache["cell_type"])
    }

    selected = reference.obs[args.state_col].astype(str).eq(args.state).to_numpy()
    obs = reference.obs.loc[selected].copy()
    matrix = reference.X[selected]
    donor_profiles: dict[tuple[str, str], dict[str, np.ndarray]] = {}
    donor_counts: dict[tuple[str, str], dict[str, int]] = {}
    cohorts = sorted(obs[args.cohort_col].astype(str).unique())
    if len(cohorts) != 1:
        raise ValueError(f"expected one processing cohort, found {cohorts}")
    cohort = cohorts[0]

    obs_reset = obs.reset_index(drop=True)
    for cell_type in sorted(obs_reset[args.celltype_col].astype(str).unique()):
        cell_mask = obs_reset[args.celltype_col].astype(str).eq(cell_type).to_numpy()
        profiles: dict[str, np.ndarray] = {}
        counts: dict[str, int] = {}
        for donor in sorted(obs_reset.loc[cell_mask, args.donor_col].astype(str).unique()):
            rows = np.flatnonzero(
                cell_mask & obs_reset[args.donor_col].astype(str).eq(donor).to_numpy()
            )
            if len(rows) < args.min_cells_per_donor_celltype:
                continue
            profiles[donor] = dense_mean(matrix, rows)[observed]
            counts[donor] = len(rows)
        if len(profiles) >= 3:
            donor_profiles[(cohort, cell_type)] = profiles
            donor_counts[(cohort, cell_type)] = counts

    pairwise_rows: list[dict] = []
    consensus_rows: list[dict] = []
    summary_rows: list[dict] = []
    for (cohort, cell_type), profiles in donor_profiles.items():
        donors = sorted(profiles)
        values = np.stack([profiles[donor] for donor in donors])
        consensus = values.mean(axis=0)
        consensus_norm = float(np.linalg.norm(consensus))
        local_pairs: list[dict] = []
        for donor_a, donor_b in itertools.combinations(donors, 2):
            row = {
                "processing_cohort": cohort,
                "cell_type": cell_type,
                "donor_a": donor_a,
                "donor_b": donor_b,
                "n_cells_a": donor_counts[(cohort, cell_type)][donor_a],
                "n_cells_b": donor_counts[(cohort, cell_type)][donor_b],
                **profile_metrics(profiles[donor_a], profiles[donor_b], consensus_norm),
            }
            local_pairs.append(row)
            pairwise_rows.append(row)
        pair_frame = pd.DataFrame(local_pairs)

        donor_pass_pearsons = []
        donor_consensus_distances = []
        for idx, donor in enumerate(donors):
            leave_one_out = np.delete(values, idx, axis=0).mean(axis=0)
            metrics = profile_metrics(values[idx], leave_one_out, consensus_norm)
            donor_pass_pearsons.append(metrics["pearson"])
            donor_consensus_distances.append(metrics["l2_distance"])
            consensus_rows.append({
                "processing_cohort": cohort,
                "cell_type": cell_type,
                "donor_id": donor,
                "n_cells": donor_counts[(cohort, cell_type)][donor],
                **{f"leave_one_out_{key}": value for key, value in metrics.items()},
            })

        parse_mean = parse_means.get(cell_type)
        if parse_mean is None:
            logging.warning("No Parse PBS profile for %s; skipping cross-domain metrics", cell_type)
            continue
        cross = profile_metrics(consensus, parse_mean, consensus_norm)
        median_pair_l2 = float(pair_frame["l2_distance"].median())
        parse_to_donor_l2 = np.linalg.norm(values - parse_mean, axis=1)
        summary = {
            "processing_cohort": cohort,
            "cell_type": cell_type,
            "n_healthy_donors": len(donors),
            "n_healthy_cells": int(sum(donor_counts[(cohort, cell_type)].values())),
            **quantiles(pair_frame["pearson"], "pairwise_pearson"),
            **quantiles(pair_frame["spearman"], "pairwise_spearman"),
            **quantiles(pair_frame["l2_distance"], "pairwise_l2"),
            "median_leave_one_out_consensus_pearson": float(np.median(donor_pass_pearsons)),
            "min_leave_one_out_consensus_pearson": float(np.min(donor_pass_pearsons)),
            "median_donor_to_consensus_l2": float(np.median(donor_consensus_distances)),
            "sle_consensus_vs_parse_pearson": cross["pearson"],
            "sle_consensus_vs_parse_spearman": cross["spearman"],
            "sle_consensus_vs_parse_cosine": cross["cosine"],
            "sle_consensus_vs_parse_l2": cross["l2_distance"],
            "sle_consensus_vs_parse_abs_log2_norm_ratio": cross["abs_log2_norm_ratio"],
            "cross_domain_l2_over_within_donor_pair_l2": float(
                cross["l2_distance"] / max(median_pair_l2, 1e-12)
            ),
            "median_parse_to_sle_donor_l2": float(np.median(parse_to_donor_l2)),
            "fraction_sle_donor_pairs_more_distant_than_cross_domain": float(
                np.mean(pair_frame["l2_distance"].to_numpy() >= cross["l2_distance"])
            ),
        }
        summary_rows.append(summary)

    pairwise = pd.DataFrame(pairwise_rows)
    consensus = pd.DataFrame(consensus_rows)
    summary = pd.DataFrame(summary_rows).sort_values("cell_type").reset_index(drop=True)
    if summary.empty:
        raise RuntimeError("no eligible cohort-by-cell-type strata were analyzed")

    pairwise.to_csv(args.outdir / "healthy_donor_pairwise_metrics.tsv", sep="\t", index=False)
    consensus.to_csv(args.outdir / "healthy_donor_to_consensus_metrics.tsv", sep="\t", index=False)
    summary.to_csv(args.outdir / "healthy_donor_heterogeneity_by_celltype.tsv", sep="\t", index=False)
    make_plots(summary, pairwise, args.outdir)

    overall = {
        "state": args.state,
        "processing_cohort": cohort,
        "n_observed_genes": int(observed.sum()),
        "n_cell_types": len(summary),
        "median_within_sle_pairwise_pearson_across_celltypes": float(
            summary["pairwise_pearson_median"].median()
        ),
        "minimum_within_sle_pairwise_pearson_across_all_pairs": float(pairwise["pearson"].min()),
        "median_leave_one_out_consensus_pearson_across_celltypes": float(
            summary["median_leave_one_out_consensus_pearson"].median()
        ),
        "median_sle_consensus_vs_parse_pearson_across_celltypes": float(
            summary["sle_consensus_vs_parse_pearson"].median()
        ),
        "median_cross_domain_l2_over_within_donor_pair_l2": float(
            summary["cross_domain_l2_over_within_donor_pair_l2"].median()
        ),
        "interpretation_rule": (
            "If within-SLE donor correlations are high and cross-domain distance is several-fold "
            "larger than within-SLE donor-pair distance, individual heterogeneity is not the main "
            "cause of the SLE-vs-Parse incompatibility."
        ),
    }
    (args.outdir / "healthy_donor_heterogeneity_summary.json").write_text(
        json.dumps(overall, indent=2, ensure_ascii=False) + "\n"
    )

    ratio = overall["median_cross_domain_l2_over_within_donor_pair_l2"]
    within = overall["median_within_sle_pairwise_pearson_across_celltypes"]
    cross = overall["median_sle_consensus_vs_parse_pearson_across_celltypes"]
    conclusion = (
        "Cross-dataset shift is substantially larger than within-cohort healthy-person heterogeneity."
        if ratio >= 2.0 and within > cross
        else "Within-cohort donor heterogeneity may materially contribute and requires stratum review."
    )
    report = f"""# Cohort {cohort} healthy donor heterogeneity audit

## Core results

| Quantity | Value |
|---|---:|
| Median within-SLE donor-pair Pearson | {within:.4f} |
| Minimum Pearson across all within-SLE donor pairs | {overall['minimum_within_sle_pairwise_pearson_across_all_pairs']:.4f} |
| Median donor-to-leave-one-out-consensus Pearson | {overall['median_leave_one_out_consensus_pearson_across_celltypes']:.4f} |
| Median SLE healthy consensus vs Parse PBS Pearson | {cross:.4f} |
| Median cross-domain / within-donor-pair L2 ratio | {ratio:.2f}x |

## Interpretation

{conclusion}

These correlations are calculated separately within each cell type across the {int(observed.sum())}
model genes observed in SLE. They quantify baseline-profile compatibility and do not validate cytokine
response prediction.
"""
    (args.outdir / "healthy_donor_heterogeneity_report.md").write_text(report)
    print(json.dumps(overall, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
