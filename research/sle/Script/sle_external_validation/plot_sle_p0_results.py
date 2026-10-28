#!/usr/bin/env python3
"""Create compact figures for the SLE P0 delta-transfer and raw-SE audit report."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


COLORS = {
    "state_pred": "#0B6E75",
    "parse_real": "#D97706",
    "perturbation_mean": "#8A8F98",
}
LABELS = {
    "state_pred": "State prediction",
    "parse_real": "Observed Parse response",
    "perturbation_mean": "Perturbation-mean baseline",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


def save(fig: plt.Figure, path: Path) -> None:
    fig.savefig(path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def annotated_heatmap(frame: pd.DataFrame, title: str, cmap: str, center: float | None = None) -> plt.Figure:
    width = max(8.5, 1.05 * frame.shape[1] + 3.2)
    height = max(4.8, 0.7 * frame.shape[0] + 2.2)
    fig, ax = plt.subplots(figsize=(width, height))
    sns.heatmap(
        frame,
        annot=True,
        fmt=".2f",
        cmap=cmap,
        center=center,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"shrink": 0.8},
        ax=ax,
    )
    ax.set_title(title, loc="left", fontweight="bold", pad=16)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="x", rotation=30)
    ax.tick_params(axis="y", rotation=0)
    fig.tight_layout()
    return fig


def plot_delta_recovery(root: Path, outdir: Path) -> None:
    path = root / "st_hvg_delta_transfer" / "parse_in_domain_delta_recovery.tsv"
    data = pd.read_csv(path, sep="\t")
    metrics = ["cosine", "spearman", "signed_recovery_at_100", "signed_recovery_at_500"]
    labels = ["Delta cosine", "Delta Spearman", "Signed recovery@100", "Signed recovery@500"]
    summary = data.groupby("source")[metrics].agg(["mean", "std"])
    sources = ["state_pred", "perturbation_mean"]
    x = np.arange(len(metrics))
    fig, ax = plt.subplots(figsize=(11.5, 6.5))
    width = 0.34
    for offset, source in zip([-width / 2, width / 2], sources):
        means = [summary.loc[source, (metric, "mean")] for metric in metrics]
        stds = [summary.loc[source, (metric, "std")] for metric in metrics]
        ax.bar(
            x + offset,
            means,
            width,
            yerr=stds,
            capsize=4,
            color=COLORS[source],
            alpha=0.9,
            label=LABELS[source],
        )
    ax.axhline(0, color="#2F3437", linewidth=0.8)
    ax.set_xticks(x, labels)
    ax.set_ylabel("Score across donor x cell type x cytokine")
    ax.set_title("Parse in-domain stress test: State recovers more response signal than the baseline", loc="left", fontweight="bold")
    ax.legend(frameon=False, ncol=2, loc="upper left")
    ax.grid(axis="y", alpha=0.22)
    sns.despine(ax=ax)
    fig.tight_layout()
    save(fig, outdir / "01_st_hvg_parse_in_domain_recovery.png")


def plot_replication(root: Path, outdir: Path) -> None:
    path = root / "st_hvg_delta_transfer" / "c2_c4_frozen_replication.tsv"
    data = pd.read_csv(path, sep="\t")
    order = ["state_pred", "parse_real", "perturbation_mean"]
    pivot = data.pivot(index="source", columns="cell_type", values="c2_c4_cosine_score_spearman").reindex(order)
    pivot.index = [LABELS[x] for x in pivot.index]
    save(
        annotated_heatmap(
            pivot,
            "C2 discovery to C4 independent replication: cytokine-ranking Spearman",
            "YlGnBu",
            None,
        ),
        outdir / "02_st_hvg_c2_c4_ranking_replication.png",
    )


def plot_ranking_fidelity(root: Path, outdir: Path) -> None:
    path = root / "st_hvg_delta_transfer" / "source_ranking_vs_parse_real_with_permutation.tsv"
    if not path.exists():
        return
    data = pd.read_csv(path, sep="\t")
    data["source_label"] = data.source.map(LABELS)
    data["cohort_label"] = data.analysis_set.map({
        "c2_discovery": "C2 discovery",
        "c4_independent_replication": "C4 independent replication",
    })
    fig, ax = plt.subplots(figsize=(11.5, 6.8))
    sns.boxplot(
        data=data,
        x="cohort_label",
        y="rank_spearman_vs_parse_real",
        hue="source_label",
        palette=[COLORS["state_pred"], COLORS["perturbation_mean"]],
        width=0.58,
        showfliers=False,
        ax=ax,
    )
    sns.stripplot(
        data=data,
        x="cohort_label",
        y="rank_spearman_vs_parse_real",
        hue="source_label",
        dodge=True,
        palette=["#063F44", "#555B63"],
        size=7,
        linewidth=0.5,
        edgecolor="white",
        ax=ax,
    )
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[:2], labels[:2], frameon=False, ncol=2, loc="lower left")
    ax.axhline(0, color="#2F3437", linewidth=0.8)
    ax.set_ylim(-0.2, 1.02)
    ax.set_xlabel("")
    ax.set_ylabel("Cytokine-ranking Spearman vs observed Parse response")
    ax.set_title("Virtual cytokine ranking is closer to experiment than the mean baseline", loc="left", fontweight="bold")
    ax.grid(axis="y", alpha=0.22)
    sns.despine(ax=ax)
    fig.tight_layout()
    save(fig, outdir / "02b_st_hvg_ranking_fidelity_vs_parse_real.png")


def plot_disease_association(root: Path, outdir: Path) -> None:
    path = root / "st_hvg_delta_transfer" / "cytokine_ranking_by_cohort.tsv"
    data = pd.read_csv(path, sep="\t")
    state = data[data.source.eq("state_pred")].copy()
    for analysis_set, display in [
        ("c2_discovery", "C2 discovery"),
        ("c4_independent_replication", "C4 independent replication"),
    ]:
        subset = state[state.analysis_set.eq(analysis_set)]
        pivot = subset.pivot(index="cell_type", columns="cytokine", values="cosine_mean")
        cytokine_order = pivot.mean(axis=0).sort_values(ascending=False).index
        pivot = pivot.loc[:, cytokine_order]
        save(
            annotated_heatmap(
                pivot,
                f"{display}: State cytokine delta vs SLE disease direction (cosine)",
                "vlag",
                0.0,
            ),
            outdir / f"03_state_disease_direction_{analysis_set}.png",
        )


def plot_se_audit(root: Path, outdir: Path) -> None:
    audit = root / "st_se_raw_audit" / "audit"
    domain_path = audit / "domain_classification_by_celltype.tsv"
    if not domain_path.exists():
        return
    domain = pd.read_csv(domain_path, sep="\t")
    transfer = pd.read_csv(audit / "celltype_cross_domain_transfer.tsv", sep="\t")
    cohort = pd.read_csv(audit / "sle_processing_cohort_classification.tsv", sep="\t")
    direction = pd.read_csv(audit / "c2_c4_latent_disease_direction.tsv", sep="\t")
    components = ["full2058", "biological2048", "dataset10"]
    component_labels = {"full2058": "Full 2058", "biological2048": "Biological 2048", "dataset10": "Dataset 10"}

    fig, axes = plt.subplots(2, 2, figsize=(15, 11))
    for component in components:
        local = domain[domain.component.eq(component)]
        sns.pointplot(
            data=local,
            x="cell_type",
            y="domain_auc",
            hue="cohort",
            dodge=0.25,
            errorbar=None,
            markers="o",
            linestyles="-",
            ax=axes[0, 0],
            alpha=0.85 if component == "full2058" else 0.35,
        ) if component == "full2058" else None
    axes[0, 0].axhline(0.7, color="#B91C1C", linestyle="--", label="Project gate: 0.70")
    axes[0, 0].set_title("Healthy SLE vs Parse PBS domain separability", loc="left", fontweight="bold")
    axes[0, 0].set_ylabel("Cross-validated AUROC (lower is better)")
    axes[0, 0].set_xlabel("")
    axes[0, 0].tick_params(axis="x", rotation=28)
    axes[0, 0].legend(frameon=False, fontsize=9)

    sns.barplot(data=transfer, x="cohort", y="celltype_macro_f1_parse_to_sle", hue="component", hue_order=components, ax=axes[0, 1])
    axes[0, 1].axhline(0.8, color="#B91C1C", linestyle="--", label="Project gate: 0.80")
    axes[0, 1].set_title("Parse-trained cell-type classifier transferred to SLE", loc="left", fontweight="bold")
    axes[0, 1].set_ylabel("Macro-F1 (higher is better)")
    axes[0, 1].set_xlabel("SLE processing cohort")
    handles, labels = axes[0, 1].get_legend_handles_labels()
    axes[0, 1].legend(handles, [component_labels.get(x, x) for x in labels], frameon=False, fontsize=9)

    cohort_pivot = cohort.pivot(index="component", columns="cell_type", values="cohort_auc").reindex(components)
    cohort_pivot.index = [component_labels[x] for x in cohort_pivot.index]
    sns.heatmap(cohort_pivot, annot=True, fmt=".2f", cmap="Reds", vmin=0.5, vmax=1.0, linewidths=0.6, ax=axes[1, 0])
    axes[1, 0].set_title("C2 vs C4 separability within healthy SLE", loc="left", fontweight="bold")
    axes[1, 0].set_xlabel("")
    axes[1, 0].set_ylabel("")
    axes[1, 0].tick_params(axis="x", rotation=28)

    direction_pivot = direction.pivot(index="component", columns="cell_type", values="c2_c4_disease_direction_cosine").reindex(components)
    direction_pivot.index = [component_labels[x] for x in direction_pivot.index]
    sns.heatmap(direction_pivot, annot=True, fmt=".2f", cmap="vlag", center=0.0, linewidths=0.6, ax=axes[1, 1])
    axes[1, 1].set_title("C2/C4 latent disease-direction agreement", loc="left", fontweight="bold")
    axes[1, 1].set_xlabel("")
    axes[1, 1].set_ylabel("")
    axes[1, 1].tick_params(axis="x", rotation=28)

    for ax in axes.flat:
        ax.grid(False)
    fig.suptitle("Raw ST+SE embedding audit before any anchor or fine-tuning", x=0.06, ha="left", fontsize=17, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save(fig, outdir / "04_st_se_raw_embedding_audit.png")


def plot_se_biology_preservation(root: Path, outdir: Path) -> None:
    audit = root / "st_se_raw_audit" / "audit"
    classification_path = audit / "within_sle_celltype_preservation.tsv"
    geometry_path = audit / "within_sle_donor_geometry_preservation.tsv"
    if not classification_path.exists() or not geometry_path.exists():
        return
    classification = pd.read_csv(classification_path, sep="\t")
    geometry = pd.read_csv(geometry_path, sep="\t")
    components = ["full2058", "biological2048", "dataset10"]
    labels = {"full2058": "Full 2058", "biological2048": "Biological 2048", "dataset10": "Dataset 10"}
    classification["component_label"] = classification.component.map(labels)
    geometry["component_label"] = geometry.component.map(labels)

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 6.4))
    sns.barplot(
        data=classification,
        x="cohort",
        y="donor_grouped_celltype_macro_f1",
        hue="component_label",
        hue_order=[labels[x] for x in components],
        ax=axes[0],
    )
    axes[0].set_ylim(0, 1.05)
    axes[0].set_xlabel("SLE processing cohort")
    axes[0].set_ylabel("Donor-held-out cell-type macro-F1")
    axes[0].set_title("Cell-type structure is retained within SLE", loc="left", fontweight="bold")
    axes[0].legend(frameon=False, fontsize=9, loc="lower right")

    sns.boxplot(
        data=geometry,
        x="component_label",
        y="gene_vs_latent_cosine_distance_pearson",
        order=[labels[x] for x in components],
        color="#0B6E75",
        width=0.55,
        showfliers=False,
        ax=axes[1],
    )
    sns.stripplot(
        data=geometry,
        x="component_label",
        y="gene_vs_latent_cosine_distance_pearson",
        order=[labels[x] for x in components],
        color="#063F44",
        size=4.5,
        alpha=0.65,
        jitter=0.16,
        ax=axes[1],
    )
    axes[1].set_ylim(0.45, 1.02)
    axes[1].set_xlabel("")
    axes[1].set_ylabel("Gene vs latent donor-distance Pearson")
    axes[1].set_title("Raw SE preserves donor geometry within strata", loc="left", fontweight="bold")
    axes[1].tick_params(axis="x", rotation=15)
    for ax in axes:
        ax.grid(axis="y", alpha=0.22)
        sns.despine(ax=ax)
    fig.suptitle("Within-domain biology is retained despite severe Parse-SLE misalignment", x=0.055, ha="left", fontsize=17, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, outdir / "05_st_se_within_sle_biology_preservation.png")


def write_figure_manifest(outdir: Path) -> None:
    rows = []
    for path in sorted(outdir.glob("*.png")):
        rows.append({"figure": path.name, "bytes": path.stat().st_size})
    (outdir / "figure_manifest.json").write_text(json.dumps(rows, indent=2) + "\n")


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="talk", font_scale=0.88)
    plt.rcParams.update({"figure.dpi": 130, "axes.titlepad": 12})
    plot_delta_recovery(args.root, args.outdir)
    plot_replication(args.root, args.outdir)
    plot_ranking_fidelity(args.root, args.outdir)
    plot_disease_association(args.root, args.outdir)
    plot_se_audit(args.root, args.outdir)
    plot_se_biology_preservation(args.root, args.outdir)
    write_figure_manifest(args.outdir)


if __name__ == "__main__":
    main()
