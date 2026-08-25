#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr


ROOT = Path(
    "/data/zyfeng/State/results/summary/parse_pbmc_all_completed_metrics_report_20260819"
)
FIG = ROOT / "figures"
SOURCE = Path(
    "/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad"
)
MANIFESTS = {
    "donor": Path(
        "/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/"
        "st_hvg/donor8_train1_val3_test_zeroshot/seed_42/"
        "parse_pbmc_protein_hvg2000_donor8_train1_val3_test_zeroshot_seed42_manifest.json"
    ),
    "celltype": Path(
        "/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/"
        "st_hvg/celltype13_train1_val4_test_zeroshot/seed_42/"
        "parse_pbmc_protein_hvg2000_celltype13_train1_val4_test_zeroshot_seed42_manifest.json"
    ),
}
METRICS = {
    "pearson_delta": "Pearson delta",
    "signed_recovery_at_100": "Signed recovery@100",
}
BASELINES = ["Context mean", "Perturbation mean"]
MODEL = "ST+SE"

COLORS = {
    "good": "#087D78",
    "bad": "#D95F3D",
    "neutral": "#B8A98B",
    "line": "#344955",
    "grid": "#D9D5CA",
}


def decode(values: np.ndarray) -> np.ndarray:
    return np.asarray(
        [value.decode() if isinstance(value, bytes) else str(value) for value in values]
    )


def read_categorical(handle: h5py.File, column: str) -> tuple[np.ndarray, np.ndarray]:
    node = handle[f"obs/{column}"]
    return decode(node["categories"][:]), np.asarray(node["codes"][:], dtype=np.int32)


def split_cell_counts() -> pd.DataFrame:
    with h5py.File(SOURCE, "r") as handle:
        cytokines, cytokine_codes = read_categorical(handle, "cytokine")
        donor_names, donor_codes = read_categorical(handle, "donor")
        celltype_names, celltype_codes = read_categorical(handle, "cell_type")

    rows: list[dict[str, object]] = []
    context_data = {
        "donor": (donor_names, donor_codes),
        "celltype": (celltype_names, celltype_codes),
    }
    for task, manifest_path in MANIFESTS.items():
        manifest = json.loads(manifest_path.read_text())
        context_names, context_codes = context_data[task]
        name_to_code = {name: index for index, name in enumerate(context_names)}
        split_codes = {
            split: np.asarray([name_to_code[name] for name in manifest["splits"][f"{split}_contexts"]])
            for split in ["train", "test"]
        }
        counts: dict[str, np.ndarray] = {}
        for split, codes in split_codes.items():
            mask = np.isin(context_codes, codes) & (cytokine_codes >= 0)
            counts[split] = np.bincount(
                cytokine_codes[mask], minlength=len(cytokines)
            ).astype(np.int64)
        for index, cytokine in enumerate(cytokines):
            if cytokine == "PBS":
                continue
            rows.append(
                {
                    "task": task,
                    "cytokine": cytokine,
                    "training_cells": int(counts["train"][index]),
                    "test_cells": int(counts["test"][index]),
                }
            )
    return pd.DataFrame(rows)


def cytokine_scores() -> pd.DataFrame:
    usecols = [
        "model",
        "task",
        "heldout",
        "cytokine",
        "gene_space",
        "metric",
        "value",
        "protocol",
    ]
    long = pd.read_csv(ROOT / "metric_long_preferred_completed.csv", usecols=usecols)
    selected_metrics = list(METRICS) + ["n_real_sig", "delta_norm_real"]
    use = long[
        long["gene_space"].eq("hvg2000")
        & long["protocol"].eq("standard_full_prediction")
        & long["model"].isin([MODEL, *BASELINES])
        & long["metric"].isin(selected_metrics)
    ].copy()

    macro = (
        use.groupby(["task", "cytokine", "model", "metric"], observed=True)["value"]
        .mean()
        .unstack(["model", "metric"])
    )
    rows: list[dict[str, object]] = []
    for (task, cytokine), values in macro.iterrows():
        row: dict[str, object] = {"task": task, "cytokine": cytokine}
        for metric in METRICS:
            model_value = values.get((MODEL, metric), np.nan)
            baseline_values = [values.get((baseline, metric), np.nan) for baseline in BASELINES]
            valid_baselines = [value for value in baseline_values if pd.notna(value)]
            best_baseline = max(valid_baselines) if valid_baselines else np.nan
            best_name = (
                BASELINES[int(np.nanargmax(baseline_values))]
                if valid_baselines
                else ""
            )
            row[f"stse_{metric}"] = model_value
            row[f"best_baseline_{metric}"] = best_baseline
            row[f"best_baseline_name_{metric}"] = best_name
            row[f"gain_{metric}"] = model_value - best_baseline
        row["real_DEG_count"] = values.get((MODEL, "n_real_sig"), np.nan)
        row["real_delta_norm"] = values.get((MODEL, "delta_norm_real"), np.nan)
        rows.append(row)
    result = pd.DataFrame(rows)
    return result.merge(split_cell_counts(), on=["task", "cytokine"], how="left")


def add_trend(ax: plt.Axes, x: np.ndarray, y: np.ndarray) -> float:
    valid = np.isfinite(x) & np.isfinite(y)
    if valid.sum() < 3:
        return np.nan
    rho = spearmanr(x[valid], y[valid]).statistic
    slope, intercept = np.polyfit(x[valid], y[valid], 1)
    grid = np.linspace(x[valid].min(), x[valid].max(), 100)
    ax.plot(grid, slope * grid + intercept, color=COLORS["line"], lw=2.0, ls="--")
    return float(rho)


def label_extremes(ax: plt.Axes, data: pd.DataFrame, xcol: str, ycol: str) -> None:
    labels = pd.concat([data.nsmallest(3, ycol), data.nlargest(3, ycol)]).drop_duplicates()
    for _, row in labels.iterrows():
        x = np.log10(float(row[xcol]) + 1.0)
        y = float(row[ycol])
        ax.annotate(
            str(row["cytokine"]),
            (x, y),
            xytext=(4, 4),
            textcoords="offset points",
            fontsize=8.5,
            color="#263942",
        )


def plot_factor_scatter(data: pd.DataFrame, metric: str, output: Path) -> None:
    factors = [
        ("training_cells", "Training cells", True),
        ("test_cells", "Held-out test cells", True),
        ("real_DEG_count", "Real DEG count (FDR < 0.05)", True),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(19, 10.8), dpi=190, sharey="row")
    correlation_rows = []
    for row_index, task in enumerate(["donor", "celltype"]):
        task_data = data[data["task"].eq(task)].dropna(
            subset=[f"gain_{metric}"]
        )
        gain_col = f"gain_{metric}"
        ymin = task_data[gain_col].min()
        ymax = task_data[gain_col].max()
        pad = max((ymax - ymin) * 0.13, 0.025)
        for col_index, (factor, title, log_scale) in enumerate(factors):
            ax = axes[row_index, col_index]
            panel = task_data.dropna(subset=[factor, gain_col]).copy()
            x = panel[factor].to_numpy(float)
            x_plot = np.log10(x + 1.0) if log_scale else x
            y = panel[gain_col].to_numpy(float)
            point_colors = np.where(y > 0, COLORS["good"], COLORS["bad"])
            ax.scatter(
                x_plot,
                y,
                c=point_colors,
                s=48,
                alpha=0.82,
                edgecolors="white",
                linewidths=0.55,
            )
            rho = add_trend(ax, x_plot, y)
            correlation_rows.append(
                {
                    "task": task,
                    "metric": metric,
                    "outcome": "gain_over_best_baseline",
                    "factor": factor,
                    "spearman_rho": rho,
                    "n_cytokines": len(panel),
                }
            )
            ax.axhline(0, color="#6F777A", lw=1.2)
            ax.set_ylim(ymin - pad, ymax + pad)
            ax.set_title(title, fontsize=15.5, fontweight="bold", pad=10)
            ax.set_xlabel("log10(cells + 1)" if "cells" in factor else "log10(DEGs + 1)", fontsize=12.5)
            if col_index == 0:
                ax.set_ylabel(
                    f"{task.capitalize()}\nST+SE - best baseline",
                    fontsize=13.5,
                    fontweight="bold",
                )
            ax.text(
                0.03,
                0.94,
                f"Spearman rho = {rho:.2f}",
                transform=ax.transAxes,
                va="top",
                fontsize=11.5,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=3),
            )
            ax.grid(True, color=COLORS["grid"], alpha=0.55, linewidth=0.7)
            if col_index == 2:
                label_extremes(ax, panel, factor, gain_col)

    fig.legend(
        handles=[
            Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["good"], markersize=9, label="ST+SE beats both baselines"),
            Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["bad"], markersize=9, label="ST+SE does not beat best baseline"),
            Line2D([0], [0], color=COLORS["line"], lw=2, ls="--", label="Linear trend (rho shown is Spearman)"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, 0.955),
        ncol=3,
        frameon=False,
        fontsize=12.5,
    )
    fig.suptitle(
        f"Which cytokines are predictable? {METRICS[metric]} gain over the stronger baseline",
        fontsize=22,
        fontweight="bold",
        y=0.995,
    )
    fig.text(
        0.5,
        0.012,
        "Each point is one cytokine, macro-averaged across held-out contexts. "
        "Best baseline = max(context mean, perturbation mean) for that cytokine.",
        ha="center",
        fontsize=11.5,
        color="#4D5D63",
    )
    fig.tight_layout(rect=[0.03, 0.045, 0.995, 0.90], h_pad=2.1, w_pad=1.7)
    fig.savefig(output, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return correlation_rows


def plot_model_vs_baseline(data: pd.DataFrame, output: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(15.8, 12.2), dpi=190)
    scatter = None
    for row_index, task in enumerate(["donor", "celltype"]):
        for col_index, metric in enumerate(METRICS):
            ax = axes[row_index, col_index]
            panel = data[data["task"].eq(task)].dropna(
                subset=[f"stse_{metric}", f"best_baseline_{metric}", "real_DEG_count"]
            )
            x = panel[f"best_baseline_{metric}"].to_numpy(float)
            y = panel[f"stse_{metric}"].to_numpy(float)
            color = np.log10(panel["real_DEG_count"].to_numpy(float) + 1.0)
            scatter = ax.scatter(
                x,
                y,
                c=color,
                cmap="viridis",
                s=54,
                alpha=0.82,
                edgecolors="white",
                linewidths=0.5,
            )
            low = min(np.nanmin(x), np.nanmin(y))
            high = max(np.nanmax(x), np.nanmax(y))
            margin = max((high - low) * 0.08, 0.015)
            ax.plot([low - margin, high + margin], [low - margin, high + margin], color="#A34A3A", lw=1.8, ls="--")
            ax.set_xlim(low - margin, high + margin)
            ax.set_ylim(low - margin, high + margin)
            beat = float(np.mean(y > x))
            ax.text(
                0.04,
                0.94,
                f"Above baseline: {beat:.0%}",
                transform=ax.transAxes,
                va="top",
                fontsize=12,
                fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.82, pad=3),
            )
            ax.set_title(f"{task.capitalize()} | {METRICS[metric]}", fontsize=16, fontweight="bold")
            ax.set_xlabel("Stronger baseline", fontsize=12.5)
            ax.set_ylabel("ST+SE", fontsize=12.5)
            ax.grid(True, color=COLORS["grid"], alpha=0.55, linewidth=0.7)
    fig.subplots_adjust(left=0.07, right=0.84, top=0.92, bottom=0.07, hspace=0.27, wspace=0.24)
    if scatter is not None:
        cbar_ax = fig.add_axes([0.875, 0.25, 0.018, 0.50])
        cbar = fig.colorbar(scatter, cax=cbar_ax)
        cbar.set_label("log10(real DEG count + 1)", fontsize=12.5)
    fig.suptitle(
        "Cytokine-level performance: learned model versus condition-aware baselines",
        fontsize=21,
        fontweight="bold",
        y=0.985,
    )
    fig.text(
        0.5,
        0.015,
        "Each point is one cytokine macro-averaged across held-out contexts; points above the diagonal beat both baselines.",
        ha="center",
        fontsize=11.5,
        color="#4D5D63",
    )
    fig.savefig(output, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def baseline_group_factor_stats(data: pd.DataFrame) -> pd.DataFrame:
    factors = ["training_cells", "test_cells", "real_DEG_count"]
    rows: list[dict[str, object]] = []
    for metric in METRICS:
        gain_col = f"gain_{metric}"
        for task in ["donor", "celltype"]:
            task_data = data[data["task"].eq(task)].dropna(subset=[gain_col])
            for factor in factors:
                panel = task_data.dropna(subset=[factor]).copy()
                beat = panel.loc[panel[gain_col] > 0, factor].to_numpy(float)
                not_beat = panel.loc[panel[gain_col] <= 0, factor].to_numpy(float)
                # Extremely small classes occur for Signed@100 and are descriptive only.
                if len(beat) >= 3 and len(not_beat) >= 3:
                    test = mannwhitneyu(beat, not_beat, alternative="two-sided")
                    p_value = float(test.pvalue)
                    rank_biserial = float(2.0 * test.statistic / (len(beat) * len(not_beat)) - 1.0)
                else:
                    p_value = np.nan
                    rank_biserial = np.nan
                rows.append(
                    {
                        "task": task,
                        "metric": metric,
                        "factor": factor,
                        "n_beats_baseline": len(beat),
                        "n_does_not_beat": len(not_beat),
                        "median_beats_baseline": float(np.median(beat)) if len(beat) else np.nan,
                        "median_does_not_beat": float(np.median(not_beat)) if len(not_beat) else np.nan,
                        "median_ratio_beat_over_not": (
                            float(np.median(beat) / np.median(not_beat))
                            if len(beat) and len(not_beat) and np.median(not_beat) != 0
                            else np.nan
                        ),
                        "mannwhitney_p": p_value,
                        "rank_biserial": rank_biserial,
                    }
                )
    stats = pd.DataFrame(rows)
    stats["mannwhitney_fdr_bh"] = np.nan
    valid = stats["mannwhitney_p"].notna()
    if valid.any():
        ordered = stats.loc[valid, "mannwhitney_p"].sort_values()
        m = len(ordered)
        adjusted = ordered.to_numpy() * m / np.arange(1, m + 1)
        adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
        stats.loc[ordered.index, "mannwhitney_fdr_bh"] = np.minimum(adjusted, 1.0)
    return stats


def plot_baseline_group_factor_boxplots(
    data: pd.DataFrame,
    stats: pd.DataFrame,
    metrics: list[str],
    output: Path,
) -> None:
    factors = [
        ("training_cells", "Training cells"),
        ("test_cells", "Held-out test cells"),
        ("real_DEG_count", "Real DEG count"),
    ]
    rows = [(metric, task) for metric in metrics for task in ["donor", "celltype"]]
    fig, axes = plt.subplots(len(rows), 3, figsize=(18.5, 4.0 * len(rows) + 1.8), dpi=190, squeeze=False)
    rng = np.random.default_rng(20260821)
    for row_index, (metric, task) in enumerate(rows):
        gain_col = f"gain_{metric}"
        task_data = data[data["task"].eq(task)].dropna(subset=[gain_col])
        for col_index, (factor, factor_label) in enumerate(factors):
            ax = axes[row_index, col_index]
            panel = task_data.dropna(subset=[factor]).copy()
            not_beat = panel.loc[panel[gain_col] <= 0, factor].to_numpy(float)
            beat = panel.loc[panel[gain_col] > 0, factor].to_numpy(float)
            groups = [not_beat, beat]
            bp = ax.boxplot(
                groups,
                positions=[0, 1],
                widths=0.56,
                patch_artist=True,
                showfliers=False,
                medianprops={"color": "#172A36", "linewidth": 2.2},
                whiskerprops={"color": "#53656D", "linewidth": 1.25},
                capprops={"color": "#53656D", "linewidth": 1.25},
                boxprops={"linewidth": 1.35, "edgecolor": "#53656D"},
            )
            for box, color in zip(bp["boxes"], [COLORS["bad"], COLORS["good"]]):
                box.set_facecolor(color)
                box.set_alpha(0.38)
            for x_pos, values, color in zip([0, 1], groups, [COLORS["bad"], COLORS["good"]]):
                jitter = rng.uniform(-0.14, 0.14, len(values))
                ax.scatter(
                    np.full(len(values), x_pos) + jitter,
                    values,
                    s=31,
                    color=color,
                    alpha=0.76,
                    edgecolors="white",
                    linewidths=0.45,
                    zorder=3,
                )
            stat = stats[
                stats["task"].eq(task)
                & stats["metric"].eq(metric)
                & stats["factor"].eq(factor)
            ].iloc[0]
            if pd.notna(stat["mannwhitney_fdr_bh"]):
                q = float(stat["mannwhitney_fdr_bh"])
                sig = "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else "ns"
                test_text = f"MW FDR q={q:.3g} ({sig})\nrank-biserial={stat['rank_biserial']:.2f}"
            else:
                test_text = "descriptive only\n(min group n < 3)"
            ax.text(
                0.5,
                0.975,
                test_text,
                transform=ax.transAxes,
                ha="center",
                va="top",
                fontsize=10.2,
                color="#344955",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 2.5},
            )
            ax.set_yscale("log")
            ax.set_xticks([0, 1])
            ax.set_xticklabels(
                [f"Does not beat\n(n={len(not_beat)})", f"Beats baseline\n(n={len(beat)})"],
                fontsize=10.5,
            )
            ax.set_title(factor_label, fontsize=14.5, fontweight="bold", pad=9)
            ax.set_ylabel(factor_label if col_index == 0 else "", fontsize=11.5)
            ax.grid(axis="y", color=COLORS["grid"], alpha=0.6, linewidth=0.7)
            if col_index == 0:
                ax.text(
                    -0.36,
                    0.5,
                    f"{task.capitalize()}\n{METRICS[metric]}",
                    transform=ax.transAxes,
                    rotation=90,
                    ha="center",
                    va="center",
                    fontsize=12.5,
                    fontweight="bold",
                    color="#263942",
                )
    fig.suptitle(
        "Do cytokines that beat the stronger baseline differ in data support or real DEG burden?",
        fontsize=21,
        fontweight="bold",
        y=0.997,
    )
    fig.text(
        0.5,
        0.008,
        "Classification uses ST+SE gain > 0 over max(Context mean, Perturbation mean). "
        "Points are cytokines; y axes use log scale. Mann-Whitney tests use two-sided BH-FDR correction.",
        ha="center",
        fontsize=11.2,
        color="#4D5D63",
    )
    fig.tight_layout(rect=[0.055, 0.035, 0.995, 0.965], h_pad=2.0, w_pad=1.25)
    fig.savefig(output, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def summarize(data: pd.DataFrame, correlations: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    summary_rows = []
    cytokine_rows = []
    for task in ["donor", "celltype"]:
        panel = data[data["task"].eq(task)]
        for metric in METRICS:
            gain = panel[f"gain_{metric}"]
            summary_rows.append(
                {
                    "task": task,
                    "metric": metric,
                    "n_cytokines": int(gain.notna().sum()),
                    "fraction_STSE_beats_best_baseline": float((gain > 0).mean()),
                    "median_gain": float(gain.median()),
                    "q25_gain": float(gain.quantile(0.25)),
                    "q75_gain": float(gain.quantile(0.75)),
                }
            )
        ranked = panel.assign(
            combined_gain_rank=panel[
                ["gain_pearson_delta", "gain_signed_recovery_at_100"]
            ].rank(pct=True).mean(axis=1)
        )
        for label, subset in [
            ("easy", ranked.nlargest(8, "combined_gain_rank")),
            ("hard", ranked.nsmallest(8, "combined_gain_rank")),
        ]:
            for _, row in subset.iterrows():
                cytokine_rows.append(
                    {
                        "task": task,
                        "group": label,
                        "cytokine": row["cytokine"],
                        "training_cells": row["training_cells"],
                        "test_cells": row["test_cells"],
                        "real_DEG_count": row["real_DEG_count"],
                        "gain_pearson_delta": row["gain_pearson_delta"],
                        "gain_signed_recovery_at_100": row["gain_signed_recovery_at_100"],
                    }
                )
    return pd.DataFrame(summary_rows), pd.DataFrame(cytokine_rows)


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    data = cytokine_scores().sort_values(["task", "cytokine"]).reset_index(drop=True)
    data.to_csv(ROOT / "cytokine_predictability_factors_common_hvg2000.csv", index=False)

    correlation_rows = []
    for metric in METRICS:
        correlation_rows.extend(
            plot_factor_scatter(
                data,
                metric,
                FIG / f"cytokine_predictability_factors_{metric}_common_hvg2000.png",
            )
        )
    correlations = pd.DataFrame(correlation_rows)
    correlations.to_csv(
        ROOT / "cytokine_predictability_factor_correlations_common_hvg2000.csv",
        index=False,
    )
    plot_model_vs_baseline(
        data,
        FIG / "cytokine_model_vs_baseline_two_metrics_common_hvg2000.png",
    )
    group_stats = baseline_group_factor_stats(data)
    group_stats.to_csv(
        ROOT / "cytokine_baseline_group_factor_boxplot_stats_common_hvg2000.csv",
        index=False,
    )
    plot_baseline_group_factor_boxplots(
        data,
        group_stats,
        list(METRICS),
        FIG / "cytokine_baseline_group_factor_boxplots_common_hvg2000.png",
    )
    for metric in METRICS:
        plot_baseline_group_factor_boxplots(
            data,
            group_stats,
            [metric],
            FIG / f"cytokine_baseline_group_factor_boxplots_{metric}_common_hvg2000.png",
        )
    summary, easy_hard = summarize(data, correlations)
    summary.to_csv(ROOT / "cytokine_predictability_summary_common_hvg2000.csv", index=False)
    easy_hard.to_csv(ROOT / "cytokine_easy_hard_examples_common_hvg2000.csv", index=False)
    print(summary.to_string(index=False))
    print("\nFactor correlations")
    print(correlations.to_string(index=False))
    print("\nEasy/hard examples")
    print(easy_hard.to_string(index=False))
    for path in [
        ROOT / "cytokine_predictability_factors_common_hvg2000.csv",
        ROOT / "cytokine_predictability_factor_correlations_common_hvg2000.csv",
        ROOT / "cytokine_predictability_summary_common_hvg2000.csv",
        ROOT / "cytokine_easy_hard_examples_common_hvg2000.csv",
        FIG / "cytokine_predictability_factors_pearson_delta_common_hvg2000.png",
        FIG / "cytokine_predictability_factors_signed_recovery_at_100_common_hvg2000.png",
        FIG / "cytokine_model_vs_baseline_two_metrics_common_hvg2000.png",
        ROOT / "cytokine_baseline_group_factor_boxplot_stats_common_hvg2000.csv",
        FIG / "cytokine_baseline_group_factor_boxplots_common_hvg2000.png",
        FIG / "cytokine_baseline_group_factor_boxplots_pearson_delta_common_hvg2000.png",
        FIG / "cytokine_baseline_group_factor_boxplots_signed_recovery_at_100_common_hvg2000.png",
    ]:
        print(path)


if __name__ == "__main__":
    main()
