#!/usr/bin/env python3
"""Summarize ST+SE P0/P1/P2 gates, predictions, ranks, and sensitivity risks."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import spearmanr


VARIANTS = ["raw", "dataset_only", "diagonal", "residual_mlp"]
LABELS = {
    "raw": "P0 raw latent",
    "dataset_only": "P0 biological + Parse dataset",
    "diagonal": "P1 diagonal location-scale",
    "residual_mlp": "P2 near-identity residual",
}


def load_json(path: Path) -> dict:
    return json.loads(path.read_text())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adapter-root", type=Path, required=True)
    parser.add_argument("--pilot-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--cohort-label", default="SLE cohort")
    args = parser.parse_args()
    args.output_root.mkdir(parents=True, exist_ok=True)

    gate_rows = []
    rank_frames = []
    celltype_frames = []
    for variant in VARIANTS:
        gate = load_json(args.adapter_root / variant / "independent_validation_summary.json")
        gate_rows.append({"variant": variant, "label": LABELS[variant], **gate})
        overall = pd.read_csv(args.pilot_root / variant / "ranking/cytokine_overall_ranking.tsv", sep="\t")
        overall.insert(0, "variant", variant)
        overall.insert(1, "label", LABELS[variant])
        rank_frames.append(overall)
        by_ct = pd.read_csv(args.pilot_root / variant / "ranking/cytokine_scores_by_celltype.tsv", sep="\t")
        by_ct.insert(0, "variant", variant)
        celltype_frames.append(by_ct)
    gates = pd.DataFrame(gate_rows)
    rankings = pd.concat(rank_frames, ignore_index=True)
    by_celltype = pd.concat(celltype_frames, ignore_index=True)
    gates.to_csv(args.output_root / "adapter_independent_gate_summary.tsv", sep="\t", index=False)
    rankings.to_csv(args.output_root / "all_variant_cytokine_rankings.tsv", sep="\t", index=False)
    by_celltype.to_csv(args.output_root / "all_variant_celltype_scores.tsv", sep="\t", index=False)

    pivot = rankings.pivot(index="cytokine", columns="variant", values="celltype_macro_median_cosine")
    stability_rows = []
    for left_index, left in enumerate(VARIANTS):
        for right in VARIANTS[left_index + 1:]:
            rho = spearmanr(pivot[left], pivot[right]).statistic
            stability_rows.append({"variant_a": left, "variant_b": right, "spearman_rank": rho})
    stability = pd.DataFrame(stability_rows)
    stability.to_csv(args.output_root / "cross_variant_rank_stability.tsv", sep="\t", index=False)

    sns.set_theme(style="whitegrid", font_scale=1.05)
    fig, axes = plt.subplots(1, 2, figsize=(15, 6), constrained_layout=True)
    gate_plot = gates.set_index("label")
    gate_metrics = ["median_after_profile_pearson", "median_after_norm_ratio",
                    "median_donor_distance_preservation", "parse_to_sle_celltype_macro_f1"]
    gate_plot[gate_metrics].plot(kind="bar", ax=axes[0], width=0.78)
    axes[0].axhline(0.8, color="black", linestyle="--", linewidth=1, label="profile gate 0.80")
    axes[0].set_title(f"Independent input gate ({args.cohort_label})", fontsize=14)
    axes[0].set_xlabel(""); axes[0].set_ylabel("Metric value")
    axes[0].tick_params(axis="x", rotation=20)
    axes[0].legend(fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.42), ncol=2)
    sns.scatterplot(
        data=rankings, x="celltype_macro_median_cosine", y="celltype_macro_distance_gain",
        hue="label", style="label", s=90, ax=axes[1],
    )
    axes[1].axhline(0, color="black", linewidth=1); axes[1].axvline(0, color="black", linewidth=1)
    axes[1].set_title(f"{args.cohort_label} cytokine ranking diagnostics", fontsize=14)
    axes[1].set_xlabel("Cosine to managed-minus-healthy signature")
    axes[1].set_ylabel("Distance gain (positive is required)")
    axes[1].legend(fontsize=8, loc="best")
    fig.savefig(args.output_root / "stse_p0_p1_p2_gate_and_ranking.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    top = rankings.sort_values(["variant", "rank"]).groupby("variant", observed=True).head(5)
    top.to_csv(args.output_root / "top5_cytokines_by_variant.tsv", sep="\t", index=False)
    strict = rankings[rankings.experimental_candidate.astype(bool)].copy()
    strict.to_csv(args.output_root / "strict_experimental_candidates.tsv", sep="\t", index=False)
    summary = {
        "variants": VARIANTS,
        "all_independent_gates_pass": bool(gates.gate_pass.astype(bool).all()),
        "gate_pass_by_variant": dict(zip(gates.variant, gates.gate_pass.astype(bool))),
        "n_strict_candidates": int(len(strict)),
        "interpretation": (
            "Predictions from a failed input gate are sensitivity analyses only. A cytokine requires "
            "positive cosine, positive distance gain, plausible effect norm, donor consistency, and "
            "cross-adapter stability before experimental nomination."
        ),
    }
    (args.output_root / "stse_p0_p1_p2_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
