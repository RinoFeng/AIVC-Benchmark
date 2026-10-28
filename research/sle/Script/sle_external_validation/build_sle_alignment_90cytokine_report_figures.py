#!/usr/bin/env python3
"""Build figures and summary tables for the SLE alignment/90-cytokine report."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


PANEL_ORDER = [
    "ST+HVG C2 unanchored",
    "ST+HVG C2 pca_shift",
    "ST+HVG C2 pca_coral",
    "ST+SE C2 raw",
    "ST+SE C2 dataset_only",
    "ST+SE C2 diagonal",
    "ST+SE C2 residual_mlp",
    "ST+SE C4 raw",
    "ST+SE C4 dataset_only",
    "ST+SE C4 diagonal",
    "ST+SE C4 residual_mlp",
]

PANEL_LABELS = {
    "ST+HVG C2 unanchored": "HVG C2 | unanchored",
    "ST+HVG C2 pca_shift": "HVG C2 | PCA shift",
    "ST+HVG C2 pca_coral": "HVG C2 | PCA-CORAL",
    "ST+SE C2 raw": "SE C2 | raw",
    "ST+SE C2 dataset_only": "SE C2 | dataset-only",
    "ST+SE C2 diagonal": "SE C2 | diagonal",
    "ST+SE C2 residual_mlp": "SE C2 | residual MLP",
    "ST+SE C4 raw": "SE C4 | raw",
    "ST+SE C4 dataset_only": "SE C4 | dataset-only",
    "ST+SE C4 diagonal": "SE C4 | diagonal",
    "ST+SE C4 residual_mlp": "SE C4 | residual MLP",
}

GROUP_COLORS = {
    "HVG C2": "#1f5a7a",
    "SE C2": "#d65f45",
    "SE C4": "#2a9d8f",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--alignment-metrics", type=Path, required=True)
    parser.add_argument("--rankings", type=Path, required=True)
    parser.add_argument("--stability", type=Path, required=True)
    parser.add_argument("--consensus", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


def panel_group(panel: str) -> str:
    if panel.startswith("ST+HVG"):
        return "HVG C2"
    if " C2 " in panel:
        return "SE C2"
    return "SE C4"


def save_figure(fig: plt.Figure, path: Path) -> None:
    fig.savefig(path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_alignment_tradeoff(metrics: pd.DataFrame, outdir: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.7), sharex=True, sharey=True)
    colors = {"ST+HVG": "#1f5a7a", "ST+SE": "#d65f45"}
    label_offsets = {
        ("ST+HVG", "Unaligned"): (7, 18),
        ("ST+HVG", "Detection-aware"): (7, -22),
        ("ST+HVG", "Hurdle thinning"): (7, 12),
        ("ST+HVG", "Hurdle + quantile"): (7, -12),
        ("ST+HVG", "Harmony"): (7, 3),
        ("ST+HVG", "Mean shift"): (7, 10),
        ("ST+HVG", "PCA shift"): (7, -3),
        ("ST+HVG", "PCA-CORAL"): (7, -12),
        ("ST+SE", "Raw latent"): (7, 10),
        ("ST+SE", "Dataset-only"): (7, -13),
    }
    for ax, representation in zip(axes, ["ST+HVG", "ST+SE"]):
        data = metrics[metrics["representation"] == representation].copy()
        x = data["cross_domain_neighbor_fraction"]
        y = data["cell_type_neighbor_purity"]
        ax.scatter(x, y, s=95, color=colors[representation], edgecolor="white", linewidth=1.0)
        for _, row in data.iterrows():
            dx, dy = label_offsets.get((representation, row["method"]), (7, 4))
            ax.annotate(
                row["method"],
                (row["cross_domain_neighbor_fraction"], row["cell_type_neighbor_purity"]),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=9.3,
            )
        ax.axvline(0.5, color="#999999", linestyle="--", linewidth=1.2, alpha=0.75)
        ax.set_title(representation, fontsize=17, fontweight="bold")
        ax.set_xlabel("Cross-domain neighbor fraction (higher = more mixing)", fontsize=11.5)
        ax.grid(alpha=0.18)
    axes[0].set_ylabel("Cell-type neighbor purity (higher = better preserved)", fontsize=11.5)
    axes[0].set_xlim(-0.025, 0.59)
    axes[0].set_ylim(0.60, 0.98)
    fig.suptitle(
        "Alignment trade-off: domain mixing versus biological-label preservation",
        fontsize=19,
        fontweight="bold",
        y=1.02,
    )
    fig.text(
        0.5,
        -0.02,
        "UMAP/neighbor QC only. Better mixing does not imply compatibility with the frozen State input space.",
        ha="center",
        fontsize=10.5,
        color="#555555",
    )
    save_figure(fig, outdir / "alignment_tradeoff_summary.png")


def plot_metric_distributions(rankings: pd.DataFrame, outdir: Path) -> pd.DataFrame:
    data = rankings.copy()
    data["panel"] = pd.Categorical(data["panel"], PANEL_ORDER, ordered=True)
    data["panel_label"] = data["panel"].astype(str).map(PANEL_LABELS)
    data["panel_group"] = data["panel"].astype(str).map(panel_group)
    order = [PANEL_LABELS[x] for x in PANEL_ORDER]
    palette = {
        PANEL_LABELS[p]: GROUP_COLORS[panel_group(p)] for p in PANEL_ORDER
    }

    fig, axes = plt.subplots(1, 3, figsize=(22, 9.2), sharey=True)
    specs = [
        ("celltype_macro_median_cosine", "Disease-direction cosine", 0.0),
        ("celltype_macro_distance_gain", "Disease-distance gain", 0.0),
        ("median_effect_norm_ratio", "Predicted / disease effect norm", 1.0),
    ]
    for ax, (column, title, reference) in zip(axes, specs):
        sns.boxplot(
            data=data,
            y="panel_label",
            x=column,
            hue="panel_label",
            order=order,
            hue_order=order,
            palette=palette,
            legend=False,
            width=0.62,
            linewidth=1.0,
            fliersize=0,
            ax=ax,
        )
        sns.stripplot(
            data=data,
            y="panel_label",
            x=column,
            order=order,
            color="#202020",
            size=2.2,
            alpha=0.32,
            jitter=0.22,
            ax=ax,
        )
        ax.axvline(reference, color="#9c2f2f", linestyle="--", linewidth=1.5)
        ax.set_title(title, fontsize=15.5, fontweight="bold")
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.grid(axis="x", alpha=0.2)
    axes[0].set_ylabel("Model / cohort / input variant", fontsize=12)
    fig.suptitle(
        "All 90 cytokines: absolute score distributions across frozen panels",
        fontsize=19,
        fontweight="bold",
        y=1.01,
    )
    fig.text(
        0.5,
        -0.015,
        "Red dashed lines: cosine/gain = 0; effect-norm ratio = 1. No panel contains a positive distance-gain cytokine.",
        ha="center",
        fontsize=11,
        color="#555555",
    )
    save_figure(fig, outdir / "cytokine_90_absolute_score_distributions.png")

    summary = (
        rankings.groupby("panel", sort=False)
        .agg(
            n_cytokines=("cytokine", "size"),
            cosine_q05=("celltype_macro_median_cosine", lambda x: x.quantile(0.05)),
            cosine_median=("celltype_macro_median_cosine", "median"),
            cosine_q95=("celltype_macro_median_cosine", lambda x: x.quantile(0.95)),
            cosine_max=("celltype_macro_median_cosine", "max"),
            distance_gain_median=("celltype_macro_distance_gain", "median"),
            distance_gain_max=("celltype_macro_distance_gain", "max"),
            effect_norm_median=("median_effect_norm_ratio", "median"),
            positive_cosine_count=("celltype_macro_median_cosine", lambda x: int((x > 0).sum())),
            positive_gain_count=("celltype_macro_distance_gain", lambda x: int((x > 0).sum())),
        )
        .reindex(PANEL_ORDER)
        .reset_index()
    )
    summary.to_csv(outdir / "panel_absolute_score_summary.tsv", sep="\t", index=False)
    return summary


def build_stability_matrix(stability: pd.DataFrame) -> pd.DataFrame:
    matrix = pd.DataFrame(np.eye(len(PANEL_ORDER)), index=PANEL_ORDER, columns=PANEL_ORDER)
    for _, row in stability.iterrows():
        if row["panel_a"] in matrix.index and row["panel_b"] in matrix.columns:
            matrix.loc[row["panel_a"], row["panel_b"]] = row["spearman_rank"]
            matrix.loc[row["panel_b"], row["panel_a"]] = row["spearman_rank"]
    return matrix


def plot_rank_stability(stability: pd.DataFrame, outdir: Path) -> pd.DataFrame:
    matrix = build_stability_matrix(stability)
    labels = [PANEL_LABELS[p] for p in PANEL_ORDER]
    plot_matrix = matrix.copy()
    plot_matrix.index = labels
    plot_matrix.columns = labels
    fig, ax = plt.subplots(figsize=(14.8, 12.0))
    sns.heatmap(
        plot_matrix,
        vmin=0,
        vmax=1,
        cmap="YlGnBu",
        square=True,
        annot=True,
        fmt=".2f",
        annot_kws={"fontsize": 8.5},
        cbar_kws={"label": "Spearman rank correlation", "shrink": 0.78},
        linewidths=0.6,
        linecolor="white",
        ax=ax,
    )
    ax.set_title("90-cytokine ranking stability across 11 panels", fontsize=19, fontweight="bold", pad=18)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="x", labelrotation=48, labelsize=9.5)
    ax.tick_params(axis="y", labelrotation=0, labelsize=9.5)
    save_figure(fig, outdir / "cytokine_90_rank_stability_matrix.png")
    matrix.to_csv(outdir / "rank_stability_matrix.tsv", sep="\t")
    return matrix


def plot_top_rank_ranges(rankings: pd.DataFrame, consensus: pd.DataFrame, outdir: Path) -> pd.DataFrame:
    top = consensus.sort_values("consensus_rank").head(20).copy()
    long = rankings[rankings["cytokine"].isin(top["cytokine"])].copy()
    ranges = (
        long.groupby("cytokine")["rank_percentile"]
        .agg(panel_min="min", panel_median="median", panel_max="max")
        .reset_index()
    )
    top = top.merge(ranges, on="cytokine", how="left")
    top = top.sort_values("consensus_rank", ascending=False).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(12.8, 9.8))
    y = np.arange(len(top))
    colors = ["#b23a2f" if x.startswith("IFN-") else "#1f5a7a" for x in top["cytokine"]]
    left = top["panel_median"] - top["panel_min"]
    right = top["panel_max"] - top["panel_median"]
    ax.errorbar(
        top["panel_median"],
        y,
        xerr=np.vstack([left, right]),
        fmt="none",
        ecolor="#7a8994",
        elinewidth=2.0,
        capsize=4,
        alpha=0.9,
    )
    ax.scatter(top["panel_median"], y, s=78, c=colors, label="Median across 11 panels", zorder=3)
    ax.scatter(
        top["consensus_rank_percentile"],
        y,
        marker="D",
        s=52,
        facecolors="white",
        edgecolors="#111111",
        linewidths=1.1,
        label="Three-branch consensus",
        zorder=4,
    )
    for i, row in top.iterrows():
        if bool(row["original_12"]):
            ax.text(1.015, i, "pilot-12", va="center", fontsize=8.8, color="#6a4c93")
    ax.axvline(0.8, color="#999999", linestyle="--", linewidth=1.2)
    ax.set_yticks(y)
    ax.set_yticklabels(top["cytokine"], fontsize=11)
    ax.set_xlim(-0.02, 1.09)
    ax.set_xlabel("Rank percentile (1 = best)", fontsize=12)
    ax.set_title(
        "Top-20 consensus cytokines: cross-panel rank range",
        fontsize=19,
        fontweight="bold",
        pad=14,
    )
    ax.grid(axis="x", alpha=0.2)
    ax.legend(loc="lower right", frameon=True, fontsize=10)
    save_figure(fig, outdir / "cytokine_top20_cross_panel_rank_ranges.png")
    top.sort_values("consensus_rank").to_csv(outdir / "top20_cross_panel_rank_ranges.tsv", sep="\t", index=False)
    return top.sort_values("consensus_rank")


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="talk")
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.titlepad": 10})

    alignment = pd.read_csv(args.alignment_metrics, sep="\t")
    rankings = pd.read_csv(args.rankings, sep="\t")
    stability = pd.read_csv(args.stability, sep="\t")
    consensus = pd.read_csv(args.consensus, sep="\t")

    missing = sorted(set(PANEL_ORDER) - set(rankings["panel"].unique()))
    if missing:
        raise ValueError(f"Missing expected panels: {missing}")

    plot_alignment_tradeoff(alignment, args.outdir)
    panel_summary = plot_metric_distributions(rankings, args.outdir)
    stability_matrix = plot_rank_stability(stability, args.outdir)
    top20 = plot_top_rank_ranges(rankings, consensus, args.outdir)

    off_diag = stability_matrix.to_numpy()[np.triu_indices(len(PANEL_ORDER), k=1)]
    result = {
        "n_panels": int(rankings["panel"].nunique()),
        "n_cytokines": int(rankings["cytokine"].nunique()),
        "n_panel_rankings": int(len(rankings)),
        "n_positive_distance_gain": int((rankings["celltype_macro_distance_gain"] > 0).sum()),
        "n_positive_distance_gain_panels": int(
            rankings.groupby("panel")["celltype_macro_distance_gain"].max().gt(0).sum()
        ),
        "pairwise_spearman_min": float(np.min(off_diag)),
        "pairwise_spearman_median": float(np.median(off_diag)),
        "pairwise_spearman_max": float(np.max(off_diag)),
        "top10": top20.head(10)[["consensus_rank", "cytokine"]].to_dict("records"),
        "panel_summary_file": "panel_absolute_score_summary.tsv",
    }
    (args.outdir / "computed_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=True) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
