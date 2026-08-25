#!/usr/bin/env python
"""Summarize completed Parse-PBMC Cell-Eval and Cell-Eval+ results.

The report has two primary comparison views:
1. common 2000 HVG gene space;
2. each model's native gene space.

ST+SE celltype full-protein Cell-Eval is included when present. Its Cell-Eval+
delta/DE modules are loaded separately when completed; PCA distribution is not
mixed with the common-2000HVG frozen PCA. Stack matched-sampled results are
explicitly tagged because their sampling/evaluation protocol differs from the
non-Stack full-prediction outputs.
"""

from __future__ import annotations

import math
import textwrap
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch


OUTDIR = Path("/data/zyfeng/State/results/summary/parse_pbmc_all_completed_metrics_report_20260819")
FIGDIR = OUTDIR / "figures"
OLD_NONSTACK = Path("/data/zyfeng/State/results/summary/parse_pbmc_nonstack_metrics_comparison_20260818")
COMPLETED_PLUS = Path("/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus")
PENDING_PLUS = Path("/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_pending_cell_eval_plus_20260817")
CELL_EVAL_LONG = Path(
    "/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_protein_hvg2000_20260804_cell_eval_comparison/all_cell_eval_results_long.csv"
)

STSE_HVG = {
    "donor": Path(
        "/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/"
        "st_se_hvg2000_clean/donor8_train1_val3_test_zeroshot/seed_42/"
        "donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k/eval_best.ckpt"
    ),
    "celltype": Path(
        "/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/"
        "st_se_hvg2000_clean/celltype13_train1_val4_test_zeroshot/seed_42/"
        "celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt"
    ),
}

PERTURBDIFF_CELL_EVAL = {
    "donor": Path(
        "/data_fast/jin_he/projects/PerturbDiff/runs/pbmc_donor_zero_shot/"
        "from_scratch_pbmc_hvg2000_donor_zero_shot_8train_1val_3test_4gpu/cell_eval/full_by_donor"
    ),
    "celltype": Path(
        "/data_fast/jin_he/projects/PerturbDiff/runs/pbmc_celltype_zero_shot/"
        "from_scratch_pbmc_hvg2000_celltype_zero_shot_13train_1val_4test_1gpu/cell_eval/full_by_cell_type"
    ),
}

STSE_NATIVE_DONOR_CELL_EVAL = Path("/data/jin_he/benchmark/celleval/cell_eval_full_by_donor")
STSE_NATIVE_CELLTYPE_CELL_EVAL = Path(
    "/data_fast/jin_he/projects/celleval/"
    "celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k"
)
STSE_NATIVE_CELLTYPE_PLUS = Path(
    "/data/zyfeng/State/results/state/"
    "parse_pbmc_context_zeroshot_protein_hvg2000_20260804/"
    "st_se_full_protein_native/celltype/cell_eval_plus_by_celltype"
)

STACK_BASE = Path("/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804")
STACK_HVG = STACK_BASE / "matched_stratified_hvg_eval_20260818_local_io"
STACK_NATIVE = STACK_BASE / "matched_stratified_native_eval_20260818_local_io"
STACK_TASK_DIR = {
    "donor": "donor8_train1_val3_test_zeroshot",
    "celltype": "celltype13_train1_val4_test_zeroshot",
}

TASK_ORDER = ["donor", "celltype"]
MODEL_ORDER = [
    "Context mean",
    "Perturbation mean",
    "CellFlow",
    "PerturbDiff",
    "ST+HVG",
    "ST+SE",
    "Stack matched",
]

MAIN_METRICS = [
    ("Perturbation identity", "discrimination_score_cosine", "PDS cos", "high"),
    ("Global effect", "pearson_delta", "Pearson delta", "high"),
    ("Global effect", "spearman_delta", "Spearman delta", "high"),
    ("Global effect", "delta_cosine_similarity", "Delta cosine", "high"),
    ("Global effect", "abs_log2_delta_norm_ratio", "|log2 norm bias|", "low"),
    ("DEG recovery", "overlap_at_100", "Overlap@100", "high"),
    ("DEG recovery", "signed_recovery_at_100", "Signed rec@100", "high"),
    ("DEG recovery", "recovery_at_N_real", "Recovery@Nreal", "high"),
    ("Distribution recovery", "energy_distance_pca", "Energy PCA", "low"),
    ("Distribution recovery", "mmd_rbf_pca", "MMD PCA", "low"),
    ("Distribution recovery", "sliced_wasserstein_pca", "SW PCA", "low"),
    ("Distribution recovery", "covariance_corr_pca", "Cov corr PCA", "high"),
]
METRIC_META = {m: {"layer": layer, "label": label, "direction": direction} for layer, m, label, direction in MAIN_METRICS}

# Keep capability-layer colors stable across radar and bar figures so a viewer
# can identify what each metric tests without rereading the metric definition.
LAYER_STYLE = {
    "Perturbation identity": {"label": "Perturbation ID", "color": "#0F8B8D"},
    "Global effect": {"label": "Effect recovery", "color": "#3B6FB6"},
    "DEG recovery": {"label": "Key-gene recovery", "color": "#E69F00"},
    "Distribution recovery": {"label": "Distribution", "color": "#C44E52"},
}

PPT_RADAR_METRICS = [metric for _, metric, _, _ in MAIN_METRICS]

CELL_EVAL_METRICS = [
    "discrimination_score_cosine",
    "discrimination_score_l1",
    "discrimination_score_l2",
    "pearson_delta",
    "mse",
    "mae",
    "mse_delta",
    "mae_delta",
    "overlap_at_N",
    "overlap_at_50",
    "overlap_at_100",
    "overlap_at_200",
    "overlap_at_500",
    "precision_at_N",
    "precision_at_50",
    "precision_at_100",
    "precision_at_200",
    "precision_at_500",
    "pr_auc",
    "roc_auc",
    "de_direction_match",
    "de_spearman_lfc_sig",
    "de_sig_genes_recall",
    "pearson_edistance",
    "clustering_agreement",
]
DELTA_METRICS = [
    "pearson_delta",
    "spearman_delta",
    "delta_cosine_similarity",
    "delta_norm_real",
    "delta_norm_pred",
    "delta_norm_ratio",
    "log2_delta_norm_ratio",
    "abs_log2_delta_norm_ratio",
    "delta_slope_origin",
    "delta_slope",
    "delta_intercept",
    "delta_r2",
    "sign_match_rate",
    "sign_match_real_topK",
    "mse_delta",
    "mae_delta",
    "mean_abs_delta_pred",
    "mean_abs_delta_real",
]
DE_PLUS_METRICS = [
    "overlap_at_50",
    "overlap_at_100",
    "overlap_at_200",
    "signed_recovery_at_50",
    "signed_recovery_at_100",
    "signed_recovery_at_200",
    "recovery_at_N_real",
    "signed_recovery_at_N_real",
    "spearman_lfc_all",
    "cosine_logfc_all",
    "spearman_lfc_real_top_N",
    "directionality_agreement_real_top_N",
    "n_real_sig",
    "n_pred_sig",
]
DIST_METRICS = [
    "energy_distance_pca",
    "mmd_rbf_pca",
    "sliced_wasserstein_pca",
    "covariance_corr_pca",
    "nn_mixing_fraction",
    "pc_variance_corr",
    "pc_variance_relative_l1",
    "pc_variance_relative_l2",
    "energy_distance_pca_relative_gain_vs_control",
    "mmd_rbf_pca_relative_gain_vs_control",
    "sliced_wasserstein_pca_relative_gain_vs_control",
    "cluster_abundance_l1",
    "cluster_abundance_js",
]


def model_order(model: str) -> int:
    return MODEL_ORDER.index(model) if model in MODEL_ORDER else 999


def normalize_heldout(x: object) -> str:
    if pd.isna(x):
        return ""
    value = str(x).replace("/", "-")
    # Stack output directories use filesystem-safe aliases while the standard
    # outputs retain display labels.  Canonicalize both before metric-source
    # de-duplication; otherwise one biological context is counted twice.
    aliases = {
        "B_Intermediate_Memory": "B Intermediate-Memory",
        "CD14_Mono": "CD14 Mono",
        "CD4_Memory": "CD4 Memory",
    }
    return aliases.get(value, value)


def safe_read_csv(path: Path) -> pd.DataFrame | None:
    if not path.exists():
        return None
    try:
        return pd.read_csv(path)
    except Exception as exc:
        print(f"WARN failed to read {path}: {exc}")
        return None


def add_context_cols(
    df: pd.DataFrame,
    model: str,
    task: str,
    gene_space: str,
    metric_source: str,
    protocol: str,
    source_file: Path,
    heldout: str | None = None,
) -> pd.DataFrame:
    out = df.copy()
    out["model"] = model
    out["task"] = task
    out["gene_space"] = gene_space
    out["metric_source"] = metric_source
    out["protocol"] = protocol
    out["source_file"] = str(source_file)
    if heldout is not None:
        out["heldout"] = normalize_heldout(heldout)
    elif "donor" in out.columns:
        out["heldout"] = out["donor"].map(normalize_heldout)
    elif "cell_type" in out.columns:
        out["heldout"] = out["cell_type"].map(normalize_heldout)
    elif "target" in out.columns:
        out["heldout"] = out["target"].astype(str).str.split("|", regex=False).str[0].map(normalize_heldout)
    elif "heldout" in out.columns:
        out["heldout"] = out["heldout"].map(normalize_heldout)
    else:
        out["heldout"] = "unknown"

    if "cytokine" not in out.columns:
        if "perturbation" in out.columns:
            out["cytokine"] = out["perturbation"].astype(str)
        elif "target" in out.columns:
            out["cytokine"] = out["target"].astype(str).str.split("|", regex=False).str[-1]
        else:
            out["cytokine"] = "unknown"
    return out


def melt_metrics(df: pd.DataFrame, metrics: Iterable[str]) -> pd.DataFrame:
    id_cols = ["model", "task", "heldout", "cytokine", "gene_space", "metric_source", "protocol", "source_file"]
    cols = [m for m in metrics if m in df.columns]
    if not cols:
        return pd.DataFrame(columns=id_cols + ["metric", "value"])
    long = df[id_cols + cols].melt(id_vars=id_cols, value_vars=cols, var_name="metric", value_name="value")
    long["value"] = pd.to_numeric(long["value"], errors="coerce")
    return long.dropna(subset=["value"]).copy()


def load_standard_hvg_nonstack() -> list[pd.DataFrame]:
    pieces: list[pd.DataFrame] = []
    old = safe_read_csv(OLD_NONSTACK / "metric_long_all_nonstack.csv")
    if old is not None:
        old = old[(old["gene_space"].eq("hvg2000")) & (~old["model"].astype(str).str.contains("ST\\+SE", regex=True))]
        old["protocol"] = "standard_full_prediction"
        pieces.append(old)
    return pieces


def load_cell_eval_results(root: Path, model: str, task: str, gene_space: str, protocol: str, pattern: str = "*_results.csv") -> list[pd.DataFrame]:
    pieces: list[pd.DataFrame] = []
    for path in sorted(root.glob(pattern)):
        if path.name.endswith("_agg_results.csv"):
            continue
        heldout = path.name[: -len("_results.csv")]
        df = safe_read_csv(path)
        if df is None:
            continue
        df = add_context_cols(df, model, task, gene_space, "cell_eval", protocol, path, heldout=heldout)
        pieces.append(melt_metrics(df, CELL_EVAL_METRICS))
    return pieces


def load_plus_dir(root: Path, model: str, task: str, gene_space: str, protocol: str, heldout: str | None = None) -> list[pd.DataFrame]:
    pieces: list[pd.DataFrame] = []
    specs = [
        ("delta", "cell_eval_plus_delta_metrics.csv", DELTA_METRICS),
        ("de_recovery", "cell_eval_plus_de_recovery_metrics.csv", DE_PLUS_METRICS),
        ("distribution", "cell_eval_plus_distribution_metrics.csv", DIST_METRICS),
    ]
    for module, fname, metrics in specs:
        path = root / module / fname
        df = safe_read_csv(path)
        if df is None:
            continue
        if "log2_delta_norm_ratio" in df.columns and "abs_log2_delta_norm_ratio" not in df.columns:
            df["abs_log2_delta_norm_ratio"] = pd.to_numeric(df["log2_delta_norm_ratio"], errors="coerce").abs()
        df = add_context_cols(df, model, task, gene_space, f"cell_eval_plus_{module}", protocol, path, heldout=heldout)
        pieces.append(melt_metrics(df, metrics))
    return pieces


def load_stse_hvg() -> list[pd.DataFrame]:
    pieces: list[pd.DataFrame] = []
    for task, root in STSE_HVG.items():
        pieces.extend(load_cell_eval_results(root / "cell_eval_full_hvg2000", "ST+SE", task, "hvg2000", "standard_full_prediction"))
        pieces.extend(load_plus_dir(root / "cell_eval_plus_hvg2000", "ST+SE", task, "hvg2000", "standard_full_prediction"))
    return pieces


def load_perturbdiff_cell_eval_if_missing() -> list[pd.DataFrame]:
    pieces: list[pd.DataFrame] = []
    for task, root in PERTURBDIFF_CELL_EVAL.items():
        pieces.extend(load_cell_eval_results(root, "PerturbDiff", task, "hvg2000", "standard_full_prediction"))
    return pieces


def load_stse_native() -> list[pd.DataFrame]:
    # Only Cell-Eval was run in the full-protein gene space.  The historical
    # Cell-Eval+ directory below this task used the common 2000-HVG gene list
    # and frozen 2000-HVG PCA, so loading it here would mislabel common-space
    # metrics as native full-protein metrics.
    pieces = load_cell_eval_results(
        STSE_NATIVE_DONOR_CELL_EVAL,
        "ST+SE",
        "donor",
        "native_full_protein",
        "standard_full_prediction",
    )
    pieces.extend(
        load_cell_eval_results(
            STSE_NATIVE_CELLTYPE_CELL_EVAL,
            "ST+SE",
            "celltype",
            "native_full_protein",
            "standard_full_prediction",
        )
    )
    for context_dir in sorted(STSE_NATIVE_CELLTYPE_PLUS.glob("*")):
        if context_dir.is_dir():
            pieces.extend(
                load_plus_dir(
                    context_dir,
                    "ST+SE",
                    "celltype",
                    "native_full_protein",
                    "standard_full_prediction",
                    heldout=context_dir.name,
                )
            )
    return pieces


def load_stack_space(base: Path, gene_space: str) -> list[pd.DataFrame]:
    pieces: list[pd.DataFrame] = []
    protocol = "matched_stratified_sampled"
    suffix = "hvg" if gene_space == "hvg2000" else "native"
    for task, task_dir in STACK_TASK_DIR.items():
        root = base / task_dir / "seed_42"
        cell_eval_root = root / f"cell_eval_full_matched_sampled_{suffix}"
        plus_root = root / f"cell_eval_plus_matched_sampled_{suffix}"
        for context_dir in sorted(cell_eval_root.glob("*")):
            if not context_dir.is_dir():
                continue
            pieces.extend(load_cell_eval_results(context_dir, "Stack matched", task, gene_space, protocol))
        for context_dir in sorted(plus_root.glob("*")):
            if not context_dir.is_dir():
                continue
            heldout = context_dir.name
            pieces.extend(load_plus_dir(context_dir, "Stack matched", task, gene_space, protocol, heldout=heldout))
    return pieces


def preferred_metric_values(long: pd.DataFrame) -> pd.DataFrame:
    priority = {
        "cell_eval_plus_delta": 40,
        "cell_eval_plus_distribution": 40,
        "cell_eval_plus_de_recovery": 40,
        "cell_eval": 20,
    }
    df = long.copy()
    df["priority"] = df["metric_source"].map(priority).fillna(1)
    df = df.sort_values(["priority"], ascending=False)
    keys = ["model", "task", "heldout", "cytokine", "gene_space", "metric", "protocol"]
    return df.drop_duplicates(keys, keep="first").drop(columns=["priority"])


def context_macro_summary(best: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    context = (
        best.groupby(["task", "model", "gene_space", "protocol", "heldout", "metric"], as_index=False)["value"]
        .mean()
        .rename(columns={"value": "context_macro_mean"})
    )
    summary = context.groupby(["task", "model", "gene_space", "protocol", "metric"], as_index=False).agg(
        mean=("context_macro_mean", "mean"),
        sd=("context_macro_mean", "std"),
        median=("context_macro_mean", "median"),
        n_heldout=("heldout", "nunique"),
        raw_min=("context_macro_mean", "min"),
        raw_max=("context_macro_mean", "max"),
    )
    summary["direction"] = summary["metric"].map(lambda m: METRIC_META.get(m, {}).get("direction", "high"))
    summary["worst"] = np.where(summary["direction"].eq("low"), summary["raw_max"], summary["raw_min"])
    summary["best"] = np.where(summary["direction"].eq("low"), summary["raw_min"], summary["raw_max"])
    return context, summary


def make_wide(summary: pd.DataFrame, gene_space: str | None = None) -> pd.DataFrame:
    df = summary[summary["metric"].isin(METRIC_META)]
    if gene_space is not None:
        df = df[df["gene_space"].eq(gene_space)]
    wide = df.pivot_table(index=["task", "model", "gene_space", "protocol"], columns="metric", values="mean", aggfunc="first").reset_index()
    wide.columns.name = None
    wide["model_order"] = wide["model"].map(model_order)
    return wide.sort_values(["task", "gene_space", "model_order"]).drop(columns=["model_order"])


def metric_score_table(summary: pd.DataFrame, gene_space: str, task: str, include_stack: bool) -> pd.DataFrame:
    df = summary[
        (summary["gene_space"].eq(gene_space))
        & (summary["task"].eq(task))
        & (summary["metric"].isin(METRIC_META))
    ].copy()
    if not include_stack:
        df = df[~df["model"].eq("Stack matched")]
    piv = df.pivot_table(index="model", columns="metric", values="mean", aggfunc="first")
    metrics = [m for _, m, _, _ in MAIN_METRICS if m in piv.columns]
    piv = piv[metrics]
    score = pd.DataFrame(index=piv.index)
    for metric in metrics:
        vals = piv[metric].astype(float)
        finite = vals.replace([np.inf, -np.inf], np.nan).dropna()
        if finite.empty:
            score[metric] = np.nan
            continue
        vmin, vmax = float(finite.min()), float(finite.max())
        if math.isclose(vmin, vmax):
            score[metric] = 0.5
        elif METRIC_META[metric]["direction"] == "low":
            score[metric] = (vmax - vals) / (vmax - vmin)
        else:
            score[metric] = (vals - vmin) / (vmax - vmin)
    score = score.reset_index()
    return score


def plot_radar(
    summary: pd.DataFrame,
    gene_space: str,
    task: str,
    include_stack: bool,
    filename: str,
    metric_subset: list[str] | None = None,
) -> None:
    ppt_mode = "_ppt_" in filename
    score = metric_score_table(summary, gene_space, task, include_stack)
    if score.empty:
        return
    requested = metric_subset or [m for _, m, _, _ in MAIN_METRICS]
    metrics = [m for m in requested if m in score.columns and score[m].notna().any()]
    if not include_stack:
        complete_models = score.dropna(subset=metrics)["model"].tolist()
        score = score[score["model"].isin(complete_models)]
    if score.empty or len(metrics) < 4:
        return
    labels = [METRIC_META[m]["label"] for m in metrics]
    n = len(metrics)
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
    angles_closed = np.r_[angles, angles[0]]

    raw = summary[
        (summary["task"].eq(task)) & (summary["gene_space"].eq(gene_space)) & (summary["metric"].isin(metrics))
    ].pivot_table(index="model", columns="metric", values="mean", aggfunc="first")

    fig = plt.figure(figsize=(13.5, 13.5), dpi=180)
    ax = plt.subplot(111, polar=True)
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 1.18)
    ax.set_xticks(angles)
    ax.set_xticklabels(labels, fontsize=24 if ppt_mode else 15)
    ax.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(
        ["0.25", "0.50", "0.75", "1.00"],
        fontsize=13 if ppt_mode else 10,
        color="#555555",
    )
    ax.grid(color="#c8c8c8", linewidth=0.8)

    # The outer color ring and label boxes explicitly group adjacent metrics by
    # capability layer without changing the metric values or radar geometry.
    spoke_width = 2 * np.pi / n
    for angle, metric, tick in zip(angles, metrics, ax.get_xticklabels()):
        layer = METRIC_META[metric]["layer"]
        layer_color = LAYER_STYLE[layer]["color"]
        ax.bar(
            angle,
            0.065,
            width=spoke_width,
            bottom=1.055,
            color=layer_color,
            alpha=0.42,
            edgecolor="white",
            linewidth=0.8,
            zorder=0,
        )
        tick.set_bbox(
            dict(
                boxstyle="round,pad=0.22",
                facecolor=layer_color,
                edgecolor=layer_color,
                alpha=0.13,
                linewidth=1.0,
            )
        )

    colors = plt.cm.tab10(np.linspace(0, 1, max(10, len(score))))
    for i, (_, row) in enumerate(score.sort_values("model", key=lambda s: s.map(model_order)).iterrows()):
        vals = row[metrics].to_numpy(dtype=float)
        if np.isnan(vals).all():
            continue
        vals_closed = np.r_[vals, vals[0]]
        is_stack = row["model"] == "Stack matched"
        label = "Stack matched (PCA metrics N/A)" if is_stack and np.isnan(vals).any() else row["model"]
        ax.plot(
            angles_closed,
            vals_closed,
            linewidth=2.5 if is_stack else 2.3,
            linestyle="--" if is_stack else "-",
            marker="o" if is_stack else None,
            markersize=5.5 if is_stack else None,
            label=label,
            color=colors[i],
        )
        if not np.isnan(vals).any():
            ax.fill(angles_closed, vals_closed, color=colors[i], alpha=0.08)

    # Per-axis original-value ticks: min, mid, max on every spoke.
    for angle, metric in zip(angles, metrics):
        finite = raw[metric].replace([np.inf, -np.inf], np.nan).dropna() if metric in raw.columns else pd.Series(dtype=float)
        if finite.empty:
            continue
        vmin, vmax = float(finite.min()), float(finite.max())
        vmid = (vmin + vmax) / 2
        tick_vals = [(0.33, vmin), (0.67, vmid), (1.00, vmax)]
        for r, value in tick_vals:
            if abs(value) >= 10:
                txt = f"{value:.1f}"
            elif abs(value) >= 1:
                txt = f"{value:.2f}"
            else:
                txt = f"{value:.3f}"
            ax.text(
                angle,
                r,
                txt,
                fontsize=12.5 if ppt_mode else 8.8,
                color="#555555",
                ha="center",
                va="center",
            )

    title = f"{task.capitalize()} - {gene_space} metric-layer radar"
    if include_stack:
        title += " (available metrics)"
    if not ppt_mode:
        fig.suptitle(title, fontsize=18, y=0.992)
        model_handles, model_labels = ax.get_legend_handles_labels()
        fig.legend(
            handles=model_handles,
            labels=model_labels,
            loc="upper center",
            bbox_to_anchor=(0.5, 0.955),
            ncol=4,
            frameon=True,
            fontsize=10.5,
        )
    layer_handles = [
        Patch(
            facecolor=style["color"],
            edgecolor=style["color"],
            alpha=0.42,
            label=style["label"],
        )
        for style in LAYER_STYLE.values()
    ]
    fig.legend(
        handles=layer_handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.004),
        ncol=2 if ppt_mode else 4,
        frameon=True,
        fontsize=18 if ppt_mode else 11.5,
        title="Capability layer",
        title_fontsize=18 if ppt_mode else 11.5,
    )
    fig.tight_layout(rect=[0.015, 0.15 if ppt_mode else 0.075, 0.985, 0.985 if ppt_mode else 0.835])
    fig.savefig(FIGDIR / filename, bbox_inches="tight")
    plt.close(fig)
    score.to_csv(FIGDIR / f"{Path(filename).stem}.scores.csv", index=False)


def metric_score_table_mixed(summary: pd.DataFrame, task: str, include_stack: bool) -> pd.DataFrame:
    df = summary[(summary["task"].eq(task)) & (summary["metric"].isin(METRIC_META))].copy()
    if not include_stack:
        df = df[~df["model"].eq("Stack matched")]
    piv = df.pivot_table(index="model", columns="metric", values="mean", aggfunc="first")
    metrics = [m for _, m, _, _ in MAIN_METRICS if m in piv.columns]
    piv = piv[metrics]
    score = pd.DataFrame(index=piv.index)
    for metric in metrics:
        vals = piv[metric].astype(float)
        finite = vals.replace([np.inf, -np.inf], np.nan).dropna()
        if finite.empty:
            score[metric] = np.nan
            continue
        vmin, vmax = float(finite.min()), float(finite.max())
        if math.isclose(vmin, vmax):
            score[metric] = 0.5
        elif METRIC_META[metric]["direction"] == "low":
            score[metric] = (vmax - vals) / (vmax - vmin)
        else:
            score[metric] = (vals - vmin) / (vmax - vmin)
    return score.reset_index()


def plot_radar_mixed_native(summary: pd.DataFrame, task: str, include_stack: bool, filename: str) -> None:
    score = metric_score_table_mixed(summary, task, include_stack)
    if score.empty:
        return
    metrics = [m for _, m, _, _ in MAIN_METRICS if m in score.columns and score[m].notna().any()]
    if not include_stack:
        complete_models = score.dropna(subset=metrics)["model"].tolist()
        score = score[score["model"].isin(complete_models)]
    if score.empty or len(metrics) < 4:
        return
    labels = [METRIC_META[m]["label"] for m in metrics]
    n = len(metrics)
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
    angles_closed = np.r_[angles, angles[0]]
    raw = summary[(summary["task"].eq(task)) & (summary["metric"].isin(metrics))].pivot_table(index="model", columns="metric", values="mean", aggfunc="first")

    fig = plt.figure(figsize=(12.5, 12.5), dpi=180)
    ax = plt.subplot(111, polar=True)
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 1.18)
    ax.set_xticks(angles)
    ax.set_xticklabels(labels, fontsize=13)
    ax.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0.25", "0.50", "0.75", "1.00"], fontsize=10, color="#666666")
    ax.grid(color="#c8c8c8", linewidth=0.8)

    spoke_width = 2 * np.pi / n
    for angle, metric, tick in zip(angles, metrics, ax.get_xticklabels()):
        layer = METRIC_META[metric]["layer"]
        layer_color = LAYER_STYLE[layer]["color"]
        ax.bar(
            angle,
            0.065,
            width=spoke_width,
            bottom=1.055,
            color=layer_color,
            alpha=0.42,
            edgecolor="white",
            linewidth=0.8,
            zorder=0,
        )
        tick.set_bbox(
            dict(
                boxstyle="round,pad=0.22",
                facecolor=layer_color,
                edgecolor=layer_color,
                alpha=0.13,
                linewidth=1.0,
            )
        )

    colors = plt.cm.tab10(np.linspace(0, 1, max(10, len(score))))
    for i, (_, row) in enumerate(score.sort_values("model", key=lambda s: s.map(model_order)).iterrows()):
        vals = row[metrics].to_numpy(dtype=float)
        vals_closed = np.r_[vals, vals[0]]
        ax.plot(angles_closed, vals_closed, linewidth=2.3, label=row["model"], color=colors[i])
        ax.fill(angles_closed, vals_closed, color=colors[i], alpha=0.08)

    for angle, metric in zip(angles, metrics):
        finite = raw[metric].replace([np.inf, -np.inf], np.nan).dropna() if metric in raw.columns else pd.Series(dtype=float)
        if finite.empty:
            continue
        vmin, vmax = float(finite.min()), float(finite.max())
        vmid = (vmin + vmax) / 2
        for r, value in [(0.33, vmin), (0.67, vmid), (1.00, vmax)]:
            if abs(value) >= 10:
                txt = f"{value:.1f}"
            elif abs(value) >= 1:
                txt = f"{value:.2f}"
            else:
                txt = f"{value:.3f}"
            ax.text(angle, r, txt, fontsize=8.8, color="#666666", ha="center", va="center")

    fig.suptitle(f"{task.capitalize()} native/effective-native metric-layer radar", fontsize=18, y=0.992)
    model_handles, model_labels = ax.get_legend_handles_labels()
    fig.legend(
        handles=model_handles,
        labels=model_labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.955),
        ncol=4,
        frameon=True,
        fontsize=10.5,
    )
    layer_handles = [
        Patch(facecolor=style["color"], edgecolor=style["color"], alpha=0.42, label=style["label"])
        for style in LAYER_STYLE.values()
    ]
    fig.legend(
        handles=layer_handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.012),
        ncol=4,
        frameon=True,
        fontsize=11.5,
        title="Capability layer",
        title_fontsize=11.5,
    )
    fig.tight_layout(rect=[0.02, 0.075, 0.98, 0.835])
    fig.savefig(FIGDIR / filename, bbox_inches="tight")
    plt.close(fig)
    score.to_csv(FIGDIR / f"{Path(filename).stem}.scores.csv", index=False)


def plot_bar_points(context: pd.DataFrame, gene_space: str, task: str, filename: str) -> None:
    metrics = [
        "discrimination_score_cosine",
        "pearson_delta",
        "delta_cosine_similarity",
        "signed_recovery_at_100",
        "recovery_at_N_real",
        "energy_distance_pca",
    ]
    df = context[(context["gene_space"].eq(gene_space)) & (context["task"].eq(task)) & (context["metric"].isin(metrics))].copy()
    if df.empty:
        return
    models = [m for m in MODEL_ORDER if m in df["model"].unique()]
    fig, axes = plt.subplots(2, 3, figsize=(22, 12), dpi=160)
    axes = axes.ravel()
    for ax, metric in zip(axes, metrics):
        sub = df[df["metric"].eq(metric)]
        if sub.empty:
            ax.axis("off")
            continue
        stat = sub.groupby("model")["context_macro_mean"].agg(["mean", "std"]).reindex(models)
        x = np.arange(len(stat))
        color = "#4C78A8" if METRIC_META.get(metric, {}).get("direction", "high") == "high" else "#F58518"
        layer = METRIC_META[metric]["layer"]
        layer_style = LAYER_STYLE[layer]
        ax.set_facecolor(layer_style["color"] + "0A")
        for spine in ax.spines.values():
            spine.set_color(layer_style["color"])
            spine.set_linewidth(1.5)
        bars = ax.bar(x, stat["mean"], yerr=stat["std"], capsize=5, color=color, alpha=0.72, edgecolor="black", linewidth=0.7)
        for bar, model in zip(bars, stat.index):
            if model in {"Context mean", "Perturbation mean"}:
                bar.set_hatch("///")
                bar.set_linewidth(1.25)
                bar.set_edgecolor("#303030")
        rng = np.random.default_rng(7)
        for j, model in enumerate(stat.index):
            vals = sub[sub["model"].eq(model)]["context_macro_mean"].dropna().to_numpy()
            jitter = rng.normal(0, 0.045, size=len(vals))
            ax.scatter(np.full(len(vals), j) + jitter, vals, s=42, color="black", alpha=0.72, zorder=3)
        ax.set_title(METRIC_META.get(metric, {}).get("label", metric), fontsize=17, pad=27)
        ax.text(
            0.5,
            1.015,
            layer_style["label"],
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=12.5,
            fontweight="bold",
            color="white",
            bbox=dict(
                boxstyle="round,pad=0.25",
                facecolor=layer_style["color"],
                edgecolor=layer_style["color"],
                linewidth=0.8,
            ),
        )
        ax.set_ylabel("Context macro mean", fontsize=14)
        ax.set_xticks(x)
        ax.set_xticklabels(stat.index, rotation=28, ha="right", fontsize=12)
        ax.tick_params(axis="y", labelsize=12)
        ax.grid(axis="y", alpha=0.28)
    fig.suptitle(f"{task.capitalize()} {gene_space}: model means with held-out context points", fontsize=22, y=0.995)
    legend_handles = [Patch(facecolor="#D9D9D9", edgecolor="#303030", hatch="///", label="Mean baseline")]
    legend_handles.extend(
        Patch(facecolor=style["color"], edgecolor=style["color"], alpha=0.55, label=style["label"])
        for style in LAYER_STYLE.values()
    )
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.952),
        ncol=5,
        frameon=True,
        fontsize=13,
    )
    fig.tight_layout(rect=[0.02, 0.02, 0.99, 0.895])
    fig.savefig(FIGDIR / filename, bbox_inches="tight")
    plt.close(fig)


def plot_heldout_heatmap(context: pd.DataFrame, gene_space: str, task: str, metric: str, filename: str) -> None:
    sub = context[(context["gene_space"].eq(gene_space)) & (context["task"].eq(task)) & (context["metric"].eq(metric))]
    if sub.empty:
        return
    piv = sub.pivot_table(index="heldout", columns="model", values="context_macro_mean", aggfunc="mean")
    cols = [m for m in MODEL_ORDER if m in piv.columns]
    piv = piv[cols]
    fig, ax = plt.subplots(figsize=(max(11, 1.35 * len(cols)), max(4.8, 0.75 * len(piv))), dpi=170)
    im = ax.imshow(piv.values, aspect="auto", cmap="viridis")
    ax.set_xticks(np.arange(len(piv.columns)))
    ax.set_xticklabels(piv.columns, rotation=28, ha="right", fontsize=12)
    ax.set_yticks(np.arange(len(piv.index)))
    ax.set_yticklabels(piv.index, fontsize=12)
    ax.set_title(f"{task.capitalize()} {gene_space}: {METRIC_META.get(metric, {}).get('label', metric)} by held-out context", fontsize=18, pad=16)
    ax.set_xlabel("Model", fontsize=14)
    ax.set_ylabel("Held-out context", fontsize=14)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            val = piv.iloc[i, j]
            if pd.notna(val):
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=10, color="white" if val < np.nanmean(piv.values) else "black")
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cbar.ax.tick_params(labelsize=11)
    fig.tight_layout()
    fig.savefig(FIGDIR / filename, bbox_inches="tight")
    plt.close(fig)


def plot_cytokine_strength(best: pd.DataFrame, task: str, gene_space: str, filename: str) -> pd.DataFrame:
    strength = best[(best["task"].eq(task)) & (best["gene_space"].eq(gene_space)) & (best["metric"].eq("delta_norm_real"))][
        ["model", "heldout", "cytokine", "value"]
    ].rename(columns={"value": "delta_norm_real"})
    rows = []
    plot_metrics = ["pearson_delta", "delta_cosine_similarity", "energy_distance_pca", "signed_recovery_at_100"]
    fig, axes = plt.subplots(2, 2, figsize=(18, 13), dpi=160)
    axes = axes.ravel()
    for ax, metric in zip(axes, plot_metrics):
        metric_df = best[(best["task"].eq(task)) & (best["gene_space"].eq(gene_space)) & (best["metric"].eq(metric))][
            ["model", "heldout", "cytokine", "value"]
        ].rename(columns={"value": metric})
        merged = metric_df.merge(strength, on=["model", "heldout", "cytokine"], how="inner").dropna()
        if merged.empty:
            ax.axis("off")
            continue
        for model in [m for m in MODEL_ORDER if m in merged["model"].unique()]:
            d = merged[merged["model"].eq(model)]
            ax.scatter(d["delta_norm_real"], d[metric], s=18, alpha=0.36, label=model)
            corr = d[["delta_norm_real", metric]].corr(method="spearman").iloc[0, 1] if len(d) > 3 else np.nan
            rows.append({"task": task, "gene_space": gene_space, "model": model, "metric": metric, "spearman_with_real_delta_norm": corr, "n": len(d)})
        ax.set_title(METRIC_META.get(metric, {}).get("label", metric), fontsize=17)
        ax.set_xlabel("Real delta norm (response strength)", fontsize=13)
        ax.set_ylabel(metric, fontsize=13)
        ax.tick_params(labelsize=11)
        ax.grid(alpha=0.25)
    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="center right", bbox_to_anchor=(0.995, 0.52), ncol=1, fontsize=12, frameon=True)
    fig.suptitle(f"{task.capitalize()} {gene_space}: cytokine response strength vs metrics", fontsize=21, y=0.985)
    fig.tight_layout(rect=[0.02, 0.02, 0.86, 0.94])
    fig.savefig(FIGDIR / filename, bbox_inches="tight")
    plt.close(fig)
    return pd.DataFrame(rows)


def format_md_table(df: pd.DataFrame, max_rows: int = 40) -> str:
    if df.empty:
        return "无可用数据。"
    sub = df.head(max_rows).copy()
    for c in sub.columns:
        if pd.api.types.is_numeric_dtype(sub[c]):
            sub[c] = sub[c].map(lambda x: "" if pd.isna(x) else f"{x:.4f}")
        else:
            sub[c] = sub[c].map(lambda x: "" if pd.isna(x) else str(x))
    headers = [str(c) for c in sub.columns]
    rows = sub.astype(str).values.tolist()
    widths = [len(h) for h in headers]
    for row in rows:
        widths = [max(w, len(v)) for w, v in zip(widths, row)]

    def line(vals: list[str]) -> str:
        return "| " + " | ".join(str(v).ljust(w) for v, w in zip(vals, widths)) + " |"

    sep = "| " + " | ".join("-" * w for w in widths) + " |"
    return "\n".join([line(headers), sep] + [line(r) for r in rows])


def best_by_metric(summary: pd.DataFrame, gene_space: str) -> pd.DataFrame:
    rows = []
    df = summary[(summary["gene_space"].eq(gene_space)) & (summary["metric"].isin(METRIC_META))]
    for (task, metric), d in df.groupby(["task", "metric"]):
        if d.empty:
            continue
        direction = METRIC_META[metric]["direction"]
        d = d.dropna(subset=["mean"])
        if d.empty:
            continue
        idx = d["mean"].idxmin() if direction == "low" else d["mean"].idxmax()
        r = d.loc[idx]
        rows.append(
            {
                "task": task,
                "layer": METRIC_META[metric]["layer"],
                "metric": metric,
                "best_model": r["model"],
                "best_value": r["mean"],
                "protocol": r["protocol"],
            }
        )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["task_order"] = out["task"].map(lambda x: TASK_ORDER.index(x) if x in TASK_ORDER else 99)
        out["metric_order"] = out["metric"].map(lambda x: [m for _, m, _, _ in MAIN_METRICS].index(x))
        out = out.sort_values(["task_order", "metric_order"]).drop(columns=["task_order", "metric_order"])
    return out


def layer_scores(summary: pd.DataFrame, gene_space: str) -> pd.DataFrame:
    rows = []
    for task in TASK_ORDER:
        score = metric_score_table(summary, gene_space, task, include_stack=False)
        if score.empty:
            continue
        score_long = score.melt(id_vars=["model"], var_name="metric", value_name="score").dropna()
        score_long["layer"] = score_long["metric"].map(lambda m: METRIC_META[m]["layer"])
        for (model, layer), d in score_long.groupby(["model", "layer"]):
            rows.append({"task": task, "gene_space": gene_space, "model": model, "layer": layer, "mean_scaled_score": d["score"].mean(), "n_metrics": len(d)})
    return pd.DataFrame(rows)


def layer_scores_mixed_native(native_summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for task in TASK_ORDER:
        score = metric_score_table_mixed(native_summary[native_summary["task"].eq(task)], task, include_stack=False)
        if score.empty:
            continue
        score_long = score.melt(id_vars=["model"], var_name="metric", value_name="score").dropna()
        score_long["layer"] = score_long["metric"].map(lambda m: METRIC_META[m]["layer"])
        for (model, layer), d in score_long.groupby(["model", "layer"]):
            rows.append({"task": task, "model": model, "layer": layer, "mean_scaled_score": d["score"].mean(), "n_metrics": len(d)})
    return pd.DataFrame(rows)


def write_report(
    long_all: pd.DataFrame,
    best: pd.DataFrame,
    context: pd.DataFrame,
    summary: pd.DataFrame,
    wide_common: pd.DataFrame,
    wide_native: pd.DataFrame,
    best_common: pd.DataFrame,
    best_native: pd.DataFrame,
    layer_common: pd.DataFrame,
    layer_native: pd.DataFrame,
    corr: pd.DataFrame,
) -> Path:
    md: list[str] = []
    md.append("# Parse-PBMC Virtual Cell Evaluation 阶段性总结\n")
    md.append("生成时间：2026-08-19\n")
    md.append("参考：`Parse_PBMC_Virtual_Cell_Evaluation_Metrics_Report_20260813.pdf` 的分层指标框架，并结合当前 Cell-Eval 与 Cell-Eval+ 产物重新汇总。\n")
    md.append("## 数据范围\n")
    md.append(
        "本版纳入已完成的 ST+HVG、ST+SE extracted 2000HVG、CellFlow、PerturbDiff、perturbation mean baseline、context mean baseline，以及已完成的 Stack matched-sampled 结果。"
        "ST+SE celltype full-protein Cell-Eval 已纳入 native-space 描述表；其 Eval+ delta/DE 在产物存在时自动补充，native PCA distribution 不与 common-HVG PCA 混用。"
    )
    md.append("")
    md.append("比较分两层：")
    md.append("- `common 2000HVG`：公平横向主比较；所有模型限制到同一 2000 HVG gene space。")
    md.append("- `native-space`：模型原生输出空间比较；ST+HVG/CellFlow/PerturbDiff/baseline 的 native 本身为 2000HVG，ST+SE donor/celltype native 为 full-protein，Stack native 为 matched-sampled native overlap。不同 gene universe 只作描述，不用于严格冠军排名。")
    md.append("")
    md.append("Stack 的 matched-sampled 结果用于补充展示，不应与其它模型的 standard full-prediction 口径简单等价。")
    md.append("\n## 指标分层\n")
    layer_desc = pd.DataFrame(
        [
            ["Perturbation identity", "`discrimination_score_cosine`", "预测 response 在真实 perturbation response 库中是否找回正确扰动。"],
            ["Global effect", "`pearson_delta`, `spearman_delta`, `delta_cosine_similarity`", "平均扰动效应的线性、排序和方向一致性。"],
            ["Global effect strength", "`abs_log2_delta_norm_ratio`, `delta_slope`", "预测响应强度是否系统性 under/over response。"],
            ["DEG recovery", "`overlap_at_100`, `signed_recovery_at_100`, `recovery_at_N_real`", "是否恢复真实高效应 DEG，且方向是否正确。"],
            ["Distribution recovery", "`energy_distance_pca`, `mmd_rbf_pca`, `sliced_wasserstein_pca`, `covariance_corr_pca`", "在 frozen common-HVG PCA 空间中的单细胞分布和协方差结构恢复。"],
            ["Robustness", "`context macro`, `worst context`, held-out spread", "模型是否只在部分 donor/celltype 上表现好，还是泛化稳定。"],
        ],
        columns=["layer", "metrics", "interpretation"],
    )
    md.append(format_md_table(layer_desc, 20))

    coverage = (
        long_all.groupby(["task", "model", "gene_space", "protocol", "metric_source"], as_index=False)
        .size()
        .rename(columns={"size": "n_values"})
    )
    coverage["model_order"] = coverage["model"].map(model_order)
    coverage = coverage.sort_values(["task", "gene_space", "model_order", "metric_source"]).drop(columns=["model_order"])
    md.append("\n## 覆盖情况\n")
    md.append(format_md_table(coverage, 80))

    md.append("\n## Common 2000HVG 主结果\n")
    common_cols = ["task", "model", "protocol"] + [m for _, m, _, _ in MAIN_METRICS if m in wide_common.columns]
    md.append(format_md_table(wide_common[common_cols], 30))
    md.append("\n### Common 2000HVG 每指标当前最优\n")
    md.append(format_md_table(best_common, 40))
    md.append("\n### Common 2000HVG layer score\n")
    if not layer_common.empty:
        lc = layer_common.pivot_table(index=["task", "model"], columns="layer", values="mean_scaled_score").reset_index()
        lc.columns.name = None
        lc["model_order"] = lc["model"].map(model_order)
        lc = lc.sort_values(["task", "model_order"]).drop(columns=["model_order"])
        md.append(format_md_table(lc, 30))

    md.append("\n## Native-Space 主结果\n")
    native_cols = ["task", "model", "gene_space", "protocol"] + [m for _, m, _, _ in MAIN_METRICS if m in wide_native.columns]
    md.append(format_md_table(wide_native[native_cols], 40))
    md.append("\n### Native-space 每指标当前最优\n")
    md.append(format_md_table(best_native, 50))
    md.append("\n### Native-space layer score\n")
    if not layer_native.empty:
        ln = layer_native.pivot_table(index=["task", "model"], columns="layer", values="mean_scaled_score").reset_index()
        ln.columns.name = None
        ln["model_order"] = ln["model"].map(model_order)
        ln = ln.sort_values(["task", "model_order"]).drop(columns=["model_order"])
        md.append(format_md_table(ln, 40))

    md.append("\n## Held-Out 异质性\n")
    het_metrics = ["pearson_delta", "delta_cosine_similarity", "energy_distance_pca", "signed_recovery_at_100", "recovery_at_N_real"]
    het = []
    for (task, gene_space, model, metric), d in context[context["metric"].isin(het_metrics)].groupby(["task", "gene_space", "model", "metric"]):
        het.append(
            {
                "task": task,
                "gene_space": gene_space,
                "model": model,
                "metric": metric,
                "heldout_range": d["context_macro_mean"].max() - d["context_macro_mean"].min(),
                "heldout_sd": d["context_macro_mean"].std(),
                "n_heldout": d["heldout"].nunique(),
            }
        )
    het_df = pd.DataFrame(het)
    if not het_df.empty:
        het_df.to_csv(OUTDIR / "heldout_heterogeneity_summary.csv", index=False)
        md.append(format_md_table(het_df.sort_values(["task", "gene_space", "metric", "heldout_sd"], ascending=[True, True, True, False]), 50))

    md.append("\n## Cytokine 强度影响\n")
    md.append("这里用 `delta_norm_real` 近似 cytokine/context response strength。对相关性为正的 global effect 指标，说明强 response 更容易被捕捉；对 distance 类指标，正相关可能表示强 response 的分布重塑更难。")
    md.append(format_md_table(corr.sort_values(["task", "gene_space", "metric", "model"]) if not corr.empty else corr, 60))

    topk_dir = OUTDIR / "de_topk_choice"
    topk_rec = topk_dir / "topk_recommendation.csv"
    if topk_rec.exists():
        rec = pd.read_csv(topk_rec)
        md.append("\n## DE Top-K 选择补充\n")
        md.append("主分析基于 common 2000HVG、standard full-prediction 的真实 DE 数分布；Stack matched-sampled 因采样口径不同，不进入 Top-K 主推荐。")
        md.append(format_md_table(rec, 20))
        md.append("结论：`Top100` 更适合作为 high-effect core DEG recovery 主指标；`Top500` 更适合作为 broad DEG recovery 的固定 K 补充，同时保留 `recovery_at_N_real` 作为自适应补充。")
        for fig_name in [
            "real_de_count_distribution_ecdf_common_hvg2000.png",
            "topk_metric_curves_donor_common_hvg2000.png",
            "topk_metric_curves_celltype_common_hvg2000.png",
        ]:
            if (topk_dir / fig_name).exists():
                md.append(f"![{Path(fig_name).stem}](de_topk_choice/{fig_name})")

    md.append("\n## 图形\n")
    include_prefixes = (
        "radar_common_hvg2000_",
        "radar_native_effective_",
        "bar_points_common_hvg2000_",
        "bar_points_native_full_protein_",
        "heatmap_common_hvg2000_",
        "cytokine_strength_common_hvg2000_",
    )
    for fig in sorted(FIGDIR.glob("*.png")):
        if fig.name.startswith(include_prefixes):
            md.append(f"![{fig.stem}](figures/{fig.name})")

    md.append("\n## 阶段性结论\n")
    md.append("- Common 2000HVG 是当前最严格的横向主比较；native-space 结果主要回答每个模型原生配置的表现，不能直接替代 common-space 排名。")
    md.append("- ST+HVG 在 donor common-HVG 上的 identity/global effect/distribution covariance 通常较强，说明 unseen donor 下平均扰动方向和结构恢复较稳定。")
    md.append("- PerturbDiff 在 celltype common-HVG 的 perturbation identity 和 global effect 上表现突出，说明跨 celltype 时其扰动识别和平均响应方向恢复有优势。")
    md.append("- CellFlow 在 donor 的 DEG recovery 和 distribution distance 上有竞争力，但 celltype 中 distribution distance 波动更大，提示跨 celltype 分布恢复更困难。")
    md.append("- Perturbation mean baseline 在部分 celltype DEG/distribution 指标上很强，说明很多 cytokine response 有显著 shared perturbation mean 结构；模型若不能超过它，说明 context-specific modulation 学得不足。")
    md.append("- Context mean baseline 的 global effect 接近零或偏弱，主要作为无扰动/弱扰动参照。")
    md.append("- ST+SE native donor/celltype full-protein 的 Cell-Eval 指标可作为补充，显示原生约 18k gene universe 下的 identity/global effect；它必须和 ST+SE extracted 2000HVG 分开解释。Native PCA distribution 当前不报告。")
    md.append("- Stack matched-sampled 结果已经纳入表格，但因采样匹配和 gene overlap 口径特殊，应作为补充分析；主结论仍以 standard full-prediction non-Stack 和 common-HVG 为主。")
    md.append("- Held-out donor/celltype 的点和误差条比单一均值更重要；如果某模型均值高但 held-out spread 大，说明泛化风险更高。")

    path = OUTDIR / "parse_pbmc_all_completed_metrics_stage_report_zh.md"
    path.write_text("\n\n".join(md) + "\n", encoding="utf-8")
    return path


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    FIGDIR.mkdir(parents=True, exist_ok=True)
    pieces: list[pd.DataFrame] = []
    pieces.extend(load_standard_hvg_nonstack())
    pieces.extend(load_stse_hvg())
    pieces.extend(load_stse_native())
    pieces.extend(load_stack_space(STACK_HVG, "hvg2000"))
    pieces.extend(load_stack_space(STACK_NATIVE, "native_stack_gene_overlap"))

    pieces = [p for p in pieces if p is not None and not p.empty]
    if not pieces:
        raise RuntimeError("No metric inputs were loaded.")
    long_all = pd.concat(pieces, ignore_index=True, sort=False)
    long_all["heldout"] = long_all["heldout"].map(normalize_heldout)
    long_all.to_csv(OUTDIR / "metric_long_all_completed.csv", index=False)

    best = preferred_metric_values(long_all)
    best.to_csv(OUTDIR / "metric_long_preferred_completed.csv", index=False)

    context, summary = context_macro_summary(best)
    context.to_csv(OUTDIR / "metric_context_macro_by_heldout.csv", index=False)
    summary.to_csv(OUTDIR / "metric_task_model_context_macro_summary.csv", index=False)

    wide_common = make_wide(summary, "hvg2000")
    wide_common.to_csv(OUTDIR / "main_common_hvg2000_task_model_summary_wide.csv", index=False)

    # Native view: for each model, keep its native/effective native space.
    native_rows = []
    for _, row in summary.iterrows():
        model = row["model"]
        gs = row["gene_space"]
        if model in {"ST+HVG", "CellFlow", "PerturbDiff", "Perturbation mean", "Context mean"} and gs == "hvg2000":
            native_rows.append(row)
        elif model == "ST+SE" and gs == "native_full_protein":
            native_rows.append(row)
        elif model == "Stack matched" and gs == "native_stack_gene_overlap":
            native_rows.append(row)
    native_summary = pd.DataFrame(native_rows)
    wide_native = make_wide(native_summary, None)
    wide_native.to_csv(OUTDIR / "main_native_space_task_model_summary_wide.csv", index=False)

    best_common = best_by_metric(summary, "hvg2000")
    best_common.to_csv(OUTDIR / "best_model_by_metric_common_hvg2000.csv", index=False)
    best_native = best_by_metric(native_summary, "native_full_protein")
    # Add native best across mixed native spaces by grouping manually.
    rows = []
    for (task, metric), d in native_summary[native_summary["metric"].isin(METRIC_META)].groupby(["task", "metric"]):
        d = d.dropna(subset=["mean"])
        if d.empty:
            continue
        direction = METRIC_META[metric]["direction"]
        idx = d["mean"].idxmin() if direction == "low" else d["mean"].idxmax()
        r = d.loc[idx]
        rows.append({"task": task, "layer": METRIC_META[metric]["layer"], "metric": metric, "best_model": r["model"], "best_value": r["mean"], "gene_space": r["gene_space"], "protocol": r["protocol"]})
    best_native = pd.DataFrame(rows)
    if not best_native.empty:
        best_native["task_order"] = best_native["task"].map(lambda x: TASK_ORDER.index(x) if x in TASK_ORDER else 99)
        best_native["metric_order"] = best_native["metric"].map(lambda x: [m for _, m, _, _ in MAIN_METRICS].index(x))
        best_native = best_native.sort_values(["task_order", "metric_order"]).drop(columns=["task_order", "metric_order"])
    best_native.to_csv(OUTDIR / "best_model_by_metric_native_space.csv", index=False)

    layer_common = layer_scores(summary[~summary["model"].eq("Stack matched")], "hvg2000")
    layer_common.to_csv(OUTDIR / "layer_scores_common_hvg2000_nonstack.csv", index=False)
    layer_native = layer_scores_mixed_native(native_summary[~native_summary["model"].eq("Stack matched")])
    layer_native.to_csv(OUTDIR / "layer_scores_native_space_nonstack.csv", index=False)

    # Plots.
    for task in TASK_ORDER:
        plot_radar(summary, "hvg2000", task, include_stack=False, filename=f"radar_common_hvg2000_{task}_complete_nonstack.png")
        plot_radar(summary, "hvg2000", task, include_stack=True, filename=f"radar_common_hvg2000_{task}_available_with_stack.png")
        plot_radar(
            summary,
            "hvg2000",
            task,
            include_stack=True,
            filename=f"radar_common_hvg2000_{task}_ppt_all_with_stack.png",
            metric_subset=PPT_RADAR_METRICS,
        )
        plot_bar_points(context, "hvg2000", task, filename=f"bar_points_common_hvg2000_{task}.png")
        for metric in ["pearson_delta", "delta_cosine_similarity", "signed_recovery_at_100"]:
            plot_heldout_heatmap(context, "hvg2000", task, metric, filename=f"heatmap_common_hvg2000_{task}_{metric}.png")
    plot_bar_points(context, "native_full_protein", "donor", filename="bar_points_native_full_protein_donor_stse.png")
    plot_radar(native_summary, "native_full_protein", "donor", include_stack=False, filename="radar_native_full_protein_donor_stse.png")
    plot_bar_points(context, "native_full_protein", "celltype", filename="bar_points_native_full_protein_celltype_stse.png")
    plot_radar(native_summary, "native_full_protein", "celltype", include_stack=False, filename="radar_native_full_protein_celltype_stse.png")
    for task in TASK_ORDER:
        plot_radar_mixed_native(native_summary[~native_summary["model"].eq("Stack matched")], task, include_stack=False, filename=f"radar_native_effective_{task}_complete_nonstack.png")

    corr_pieces = []
    for task in TASK_ORDER:
        corr_pieces.append(plot_cytokine_strength(best, task, "hvg2000", filename=f"cytokine_strength_common_hvg2000_{task}.png"))
    corr = pd.concat([c for c in corr_pieces if c is not None and not c.empty], ignore_index=True, sort=False) if corr_pieces else pd.DataFrame()
    corr.to_csv(OUTDIR / "cytokine_strength_metric_spearman_correlations.csv", index=False)

    report = write_report(long_all, best, context, summary, wide_common, wide_native, best_common, best_native, layer_common, layer_native, corr)
    print(report)
    print(OUTDIR)


if __name__ == "__main__":
    main()
