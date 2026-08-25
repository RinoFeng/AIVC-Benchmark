#!/usr/bin/env python
"""Summarize non-Stack Parse-PBMC cell-eval and Cell-Eval+ metrics.

This script is intentionally read-only for input data. It aggregates completed
cell-eval / extra metrics outputs and writes plots + a markdown stage report.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUTDIR = Path("/data/zyfeng/State/results/summary/parse_pbmc_nonstack_metrics_comparison_20260818")
FIGDIR = OUTDIR / "figures"
COMPLETED_PLUS = Path("/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus")
PENDING_PLUS = Path("/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_pending_cell_eval_plus_20260817")
CELL_EVAL_LONG = Path("/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_protein_hvg2000_20260804_cell_eval_comparison/all_cell_eval_results_long.csv")

PERTURBDIFF_CELL_EVAL = {
    "donor": Path("/data_fast/jin_he/projects/PerturbDiff/runs/pbmc_donor_zero_shot/from_scratch_pbmc_hvg2000_donor_zero_shot_8train_1val_3test_4gpu/cell_eval/full_by_donor"),
    "celltype": Path("/data_fast/jin_he/projects/PerturbDiff/runs/pbmc_celltype_zero_shot/from_scratch_pbmc_hvg2000_celltype_zero_shot_13train_1val_4test_1gpu/cell_eval/full_by_cell_type"),
}

# Display name -> completed-plus directory name.
COMPLETED_MODELS = {
    "ST+HVG": "ST_HVG",
    "CellFlow": "CellFlow",
    "Perturbation mean": "perturbation_mean_baseline",
    "Context mean": "context_mean_baseline",
}
PENDING_MODELS = {
    "PerturbDiff": "PerturbDiff",
    "ST+SE native": "ST_SE",  # full/protein native; supplementary only.
}

MODEL_ORDER = ["Context mean", "Perturbation mean", "CellFlow", "PerturbDiff", "ST+HVG", "ST+SE native"]
TASK_ORDER = ["donor", "celltype"]

# Selected metrics chosen from the earlier metric-layer document.
MAIN_METRICS = [
    ("identity", "discrimination_score_cosine", "PDS cos", "high"),
    ("global", "pearson_delta", "Pearson delta", "high"),
    ("global", "spearman_delta", "Spearman delta", "high"),
    ("global", "delta_cosine_similarity", "Delta cosine", "high"),
    ("global", "abs_log2_delta_norm_ratio", "|log2 norm ratio|", "low"),
    ("de", "overlap_at_100", "Overlap@100", "high"),
    ("de", "signed_recovery_at_100", "Signed rec@100", "high"),
    ("de", "recovery_at_N_real", "Recovery@Nreal", "high"),
    ("distribution", "energy_distance_pca", "Energy PCA", "low"),
    ("distribution", "mmd_rbf_pca", "MMD PCA", "low"),
    ("distribution", "sliced_wasserstein_pca", "SW PCA", "low"),
    ("distribution", "covariance_corr_pca", "Cov corr PCA", "high"),
]
METRIC_META = {m: {"layer": layer, "label": label, "direction": direction} for layer, m, label, direction in MAIN_METRICS}

CELL_EVAL_METRICS = [
    "discrimination_score_cosine", "discrimination_score_l1", "discrimination_score_l2",
    "pearson_delta", "mse", "mae", "mse_delta", "mae_delta",
    "overlap_at_N", "overlap_at_50", "overlap_at_100", "overlap_at_200", "overlap_at_500",
    "precision_at_N", "precision_at_50", "precision_at_100", "precision_at_200", "precision_at_500",
    "pr_auc", "roc_auc", "de_direction_match", "de_spearman_lfc_sig", "de_sig_genes_recall",
    "pearson_edistance", "clustering_agreement",
]

DELTA_METRICS = [
    "pearson_delta", "spearman_delta", "delta_cosine_similarity", "delta_norm_pred", "delta_norm_real",
    "delta_norm_ratio", "log2_delta_norm_ratio", "abs_log2_delta_norm_ratio", "delta_slope_origin",
    "delta_slope", "delta_intercept", "delta_r2", "sign_match_rate", "sign_match_real_topK",
    "mse_delta", "mae_delta", "mean_abs_delta_pred", "mean_abs_delta_real",
]
DIST_METRICS = [
    "energy_distance_pca", "mmd_rbf_pca", "sliced_wasserstein_pca", "covariance_corr_pca",
    "nn_mixing_fraction", "pc_variance_corr", "pc_variance_relative_l1", "pc_variance_relative_l2",
    "energy_distance_pca_relative_gain_vs_control", "mmd_rbf_pca_relative_gain_vs_control",
    "sliced_wasserstein_pca_relative_gain_vs_control", "cluster_abundance_l1", "cluster_abundance_js",
]
DE_PLUS_METRICS = [
    "overlap_at_50", "overlap_at_100", "overlap_at_200", "signed_recovery_at_50",
    "signed_recovery_at_100", "signed_recovery_at_200", "recovery_at_N_real", "signed_recovery_at_N_real",
    "spearman_lfc_all", "cosine_logfc_all", "spearman_lfc_real_top_N",
    "directionality_agreement_real_top_N", "n_real_sig", "n_pred_sig",
]


def safe_read_csv(path: Path, **kwargs) -> Optional[pd.DataFrame]:
    if not path.exists():
        return None
    try:
        return pd.read_csv(path, **kwargs)
    except Exception as exc:
        print(f"WARN failed to read {path}: {exc}")
        return None


def normalize_heldout_name(x: str) -> str:
    if pd.isna(x):
        return ""
    return str(x).replace("/", "-")


def add_source_cols(df: pd.DataFrame, model: str, task: str, metric_source: str, gene_space: str, source_file: Path) -> pd.DataFrame:
    out = df.copy()
    out["model"] = model
    out["task"] = task
    out["metric_source"] = metric_source
    out["gene_space"] = gene_space
    out["source_file"] = str(source_file)
    if "donor" in out.columns:
        out["heldout"] = out["donor"].astype(str)
    elif "cell_type" in out.columns:
        out["heldout"] = out["cell_type"].astype(str)
    elif "target" in out.columns:
        out["heldout"] = out["target"].astype(str).str.split("|", regex=False).str[0]
    elif "heldout" in out.columns:
        out["heldout"] = out["heldout"].astype(str)
    else:
        out["heldout"] = "unknown"
    if "cytokine" not in out.columns:
        if "target" in out.columns:
            out["cytokine"] = out["target"].astype(str).str.split("|", regex=False).str[-1]
        elif "perturbation" in out.columns:
            out["cytokine"] = out["perturbation"].astype(str)
        else:
            out["cytokine"] = "unknown"
    out["heldout"] = out["heldout"].map(normalize_heldout_name)
    return out


def records_from_wide(df: pd.DataFrame, metrics: Iterable[str], id_cols: List[str]) -> pd.DataFrame:
    cols = [c for c in metrics if c in df.columns]
    if not cols:
        return pd.DataFrame()
    long = df[id_cols + cols].melt(id_vars=id_cols, value_vars=cols, var_name="metric", value_name="value")
    long = long[pd.to_numeric(long["value"], errors="coerce").notna()].copy()
    long["value"] = pd.to_numeric(long["value"], errors="coerce")
    return long


def load_cell_eval_long() -> pd.DataFrame:
    pieces = []
    df = safe_read_csv(CELL_EVAL_LONG)
    if df is not None:
        # Keep only non-Stack known hvg2000 models from this summary.
        model_map = {"ST+HVG": "ST+HVG", "CellFlow": "CellFlow", "Perturbation mean": "Perturbation mean", "Context mean": "Context mean"}
        df = df[df["model"].isin(model_map)].copy()
        df["gene_space"] = "hvg2000"
        df["metric_source"] = "cell_eval"
        df["heldout"] = df["heldout"].map(normalize_heldout_name)
        if "cytokine" not in df.columns and "perturbation" in df.columns:
            df["cytokine"] = df["perturbation"].astype(str)
        pieces.append(df)

    # Add PerturbDiff cell-eval files directly.
    for task, root in PERTURBDIFF_CELL_EVAL.items():
        for path in sorted(root.glob("*_results.csv")):
            if path.name.endswith("_agg_results.csv"):
                continue
            heldout = path.name[:-len("_results.csv")]
            sub = safe_read_csv(path)
            if sub is None:
                continue
            sub["heldout"] = normalize_heldout_name(heldout)
            sub = add_source_cols(sub, "PerturbDiff", task, "cell_eval", "hvg2000", path)
            pieces.append(sub)

    if not pieces:
        return pd.DataFrame()
    wide = pd.concat(pieces, ignore_index=True, sort=False)
    id_cols = ["model", "task", "heldout", "cytokine", "gene_space", "metric_source", "source_file"]
    return records_from_wide(wide, CELL_EVAL_METRICS, id_cols)


def load_plus_metrics() -> pd.DataFrame:
    pieces = []
    for model, dname in COMPLETED_MODELS.items():
        for task in TASK_ORDER:
            root = COMPLETED_PLUS / dname / task
            for module, fname, metrics in [
                ("delta", "cell_eval_plus_delta_metrics.csv", DELTA_METRICS),
                ("distribution", "cell_eval_plus_distribution_metrics.csv", DIST_METRICS),
                ("de_recovery", "cell_eval_plus_de_recovery_metrics.csv", DE_PLUS_METRICS),
            ]:
                path = root / module / fname
                df = safe_read_csv(path)
                if df is None:
                    continue
                if "log2_delta_norm_ratio" in df.columns and "abs_log2_delta_norm_ratio" not in df.columns:
                    df["abs_log2_delta_norm_ratio"] = pd.to_numeric(df["log2_delta_norm_ratio"], errors="coerce").abs()
                df = add_source_cols(df, model, task, f"cell_eval_plus_{module}", "hvg2000", path)
                id_cols = ["model", "task", "heldout", "cytokine", "gene_space", "metric_source", "source_file"]
                pieces.append(records_from_wide(df, metrics, id_cols))

    for model, dname in PENDING_MODELS.items():
        tasks = TASK_ORDER if model == "PerturbDiff" else ["donor"]
        for task in tasks:
            root = PENDING_PLUS / dname / task
            gene_space = "hvg2000" if model == "PerturbDiff" else "native_full_protein"
            for module, fname, metrics in [
                ("delta", "cell_eval_plus_delta_metrics.csv", DELTA_METRICS),
                ("distribution", "cell_eval_plus_distribution_metrics.csv", DIST_METRICS),
                ("de_recovery", "cell_eval_plus_de_recovery_metrics.csv", DE_PLUS_METRICS),
            ]:
                path = root / module / fname
                df = safe_read_csv(path)
                if df is None:
                    continue
                if "log2_delta_norm_ratio" in df.columns and "abs_log2_delta_norm_ratio" not in df.columns:
                    df["abs_log2_delta_norm_ratio"] = pd.to_numeric(df["log2_delta_norm_ratio"], errors="coerce").abs()
                df = add_source_cols(df, model, task, f"cell_eval_plus_{module}", gene_space, path)
                id_cols = ["model", "task", "heldout", "cytokine", "gene_space", "metric_source", "source_file"]
                pieces.append(records_from_wide(df, metrics, id_cols))
    if not pieces:
        return pd.DataFrame()
    return pd.concat([p for p in pieces if not p.empty], ignore_index=True, sort=False)


def best_value_per_condition(long: pd.DataFrame) -> pd.DataFrame:
    # Prefer Cell-Eval+ for metrics it recomputes/fixes; use native cell-eval for PDS and classic metrics.
    priority = {
        "cell_eval_plus_delta": 3,
        "cell_eval_plus_distribution": 3,
        "cell_eval_plus_de_recovery": 3,
        "cell_eval": 2,
    }
    df = long.copy()
    df["source_priority"] = df["metric_source"].map(priority).fillna(1)
    df = df.sort_values("source_priority", ascending=False)
    keep_cols = ["model", "task", "heldout", "cytokine", "gene_space", "metric"]
    return df.drop_duplicates(keep_cols, keep="first").drop(columns=["source_priority"])


def summarize_context_macro(best: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    cond = best.groupby(["task", "model", "gene_space", "heldout", "metric"], as_index=False)["value"].mean()
    task_model = cond.groupby(["task", "model", "gene_space", "metric"], as_index=False).agg(
        mean=("value", "mean"),
        sd=("value", "std"),
        median=("value", "median"),
        n_heldout=("heldout", "nunique"),
        worst=("value", "min"),
        best=("value", "max"),
    )
    # For low-good metrics, worst/best are reversed semantically; add explicit columns.
    for metric, meta in METRIC_META.items():
        mask = task_model["metric"].eq(metric)
        if meta["direction"] == "low":
            vals = cond[cond["metric"].eq(metric)].groupby(["task", "model", "gene_space"])["value"]
            lohi = vals.agg(best_value="min", worst_value="max").reset_index()
        else:
            vals = cond[cond["metric"].eq(metric)].groupby(["task", "model", "gene_space"])["value"]
            lohi = vals.agg(best_value="max", worst_value="min").reset_index()
        if not lohi.empty:
            idx = task_model[mask].set_index(["task", "model", "gene_space"]).index
            map_best = lohi.set_index(["task", "model", "gene_space"])["best_value"]
            map_worst = lohi.set_index(["task", "model", "gene_space"])["worst_value"]
            task_model.loc[mask, "directional_best"] = [map_best.get(k, np.nan) for k in idx]
            task_model.loc[mask, "directional_worst"] = [map_worst.get(k, np.nan) for k in idx]
    return cond, task_model


def model_sort_key(model: str) -> int:
    return MODEL_ORDER.index(model) if model in MODEL_ORDER else len(MODEL_ORDER)


def plot_bar_points(cond: pd.DataFrame, task: str, gene_space: str, metrics: List[str], out: Path):
    sub = cond[(cond["task"].eq(task)) & (cond["gene_space"].eq(gene_space)) & (cond["metric"].isin(metrics))].copy()
    if sub.empty:
        return
    models = sorted(sub["model"].unique(), key=model_sort_key)
    fig, axes = plt.subplots(len(metrics), 1, figsize=(max(8, len(models) * 1.1), 3.0 * len(metrics)), squeeze=False)
    rng = np.random.default_rng(42)
    for ax, metric in zip(axes[:, 0], metrics):
        d = sub[sub["metric"].eq(metric)]
        means = d.groupby("model")["value"].mean().reindex(models)
        sems = d.groupby("model")["value"].sem().reindex(models).fillna(0)
        x = np.arange(len(models))
        ax.bar(x, means.values, yerr=sems.values, color="#7aa6c2", edgecolor="#263238", linewidth=0.7, alpha=0.72, capsize=3)
        for i, model in enumerate(models):
            vals = d[d["model"].eq(model)]["value"].dropna().values
            jitter = rng.normal(0, 0.045, size=len(vals))
            ax.scatter(np.full(len(vals), i) + jitter, vals, s=28, color="#263238", alpha=0.75, zorder=3)
        label = METRIC_META.get(metric, {}).get("label", metric)
        direction = METRIC_META.get(metric, {}).get("direction", "")
        ax.set_title(f"{task} / {gene_space}: {label} ({'higher better' if direction=='high' else 'lower better' if direction=='low' else ''})")
        ax.set_xticks(x)
        ax.set_xticklabels(models, rotation=25, ha="right")
        ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(out, dpi=220)
    plt.close(fig)


def plot_radar(task_model: pd.DataFrame, task: str, gene_space: str, metrics: List[str], out: Path):
    sub = task_model[(task_model["task"].eq(task)) & (task_model["gene_space"].eq(gene_space)) & (task_model["metric"].isin(metrics))].copy()
    if sub.empty:
        return
    models = sorted(sub["model"].unique(), key=model_sort_key)
    labels = [METRIC_META[m]["label"] for m in metrics if m in sub["metric"].unique()]
    used_metrics = [m for m in metrics if m in sub["metric"].unique()]
    score_rows = []
    for m in used_metrics:
        vals = sub[sub["metric"].eq(m)].set_index("model")["mean"]
        vmin, vmax = vals.min(), vals.max()
        if not np.isfinite(vmin) or not np.isfinite(vmax) or math.isclose(vmin, vmax):
            norm = vals * 0 + 0.5
        elif METRIC_META[m]["direction"] == "low":
            norm = (vmax - vals) / (vmax - vmin)
        else:
            norm = (vals - vmin) / (vmax - vmin)
        for model, value in norm.items():
            score_rows.append({"task": task, "gene_space": gene_space, "model": model, "metric": m, "score_0_1": value})
    scores = pd.DataFrame(score_rows)
    if scores.empty:
        return
    angles = np.linspace(0, 2*np.pi, len(used_metrics), endpoint=False).tolist()
    angles += angles[:1]
    fig = plt.figure(figsize=(8.5, 8.5))
    ax = fig.add_subplot(111, polar=True)
    colors = plt.cm.tab10(np.linspace(0, 1, max(3, len(models))))
    for color, model in zip(colors, models):
        vals = scores[scores["model"].eq(model)].set_index("metric").reindex(used_metrics)["score_0_1"].fillna(0).tolist()
        vals += vals[:1]
        ax.plot(angles, vals, linewidth=2.0, label=model, color=color)
        ax.fill(angles, vals, alpha=0.10, color=color)
    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(labels, fontsize=10)
    ax.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax.set_ylim(0, 1.0)
    ax.set_title(f"Radar summary: {task} / {gene_space}\nPer-metric min-max normalized among comparable models", pad=22)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=2, frameon=True)
    fig.tight_layout()
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    scores.to_csv(out.with_suffix(".scores.csv"), index=False)


def plot_heldout_delta(cond: pd.DataFrame, task: str, gene_space: str, metrics: List[str], baseline: str, out: Path):
    sub = cond[(cond["task"].eq(task)) & (cond["gene_space"].eq(gene_space)) & (cond["metric"].isin(metrics))].copy()
    if sub.empty or baseline not in set(sub["model"]):
        return
    base = sub[sub["model"].eq(baseline)][["heldout", "metric", "value"]].rename(columns={"value": "baseline_value"})
    d = sub[sub["model"].ne(baseline)].merge(base, on=["heldout", "metric"], how="inner")
    if d.empty:
        return
    d["diff"] = d["value"] - d["baseline_value"]
    # For low-good metrics, invert so positive still means better than baseline.
    low_metrics = {m for m in metrics if METRIC_META.get(m, {}).get("direction") == "low"}
    d.loc[d["metric"].isin(low_metrics), "diff"] *= -1
    models = sorted(d["model"].unique(), key=model_sort_key)
    fig, axes = plt.subplots(len(metrics), 1, figsize=(max(8, len(models) * 1.1), 2.8 * len(metrics)), squeeze=False)
    for ax, metric in zip(axes[:, 0], metrics):
        dm = d[d["metric"].eq(metric)]
        piv = dm.pivot_table(index="heldout", columns="model", values="diff", aggfunc="mean").reindex(columns=models)
        x = np.arange(len(models))
        means = piv.mean(axis=0)
        sems = piv.sem(axis=0).fillna(0)
        ax.axhline(0, color="#333333", linewidth=0.8)
        ax.bar(x, means.values, yerr=sems.values, capsize=3, color="#c98c5a", edgecolor="#263238", alpha=0.72)
        for j, heldout in enumerate(piv.index):
            ax.plot(x, piv.loc[heldout].values, marker="o", linewidth=1.0, alpha=0.55, label=heldout if j < 8 else None)
        ax.set_xticks(x)
        ax.set_xticklabels(models, rotation=25, ha="right")
        ax.set_title(f"{task}: improvement over {baseline}, {METRIC_META.get(metric, {}).get('label', metric)}")
        ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(out, dpi=220)
    plt.close(fig)


def plot_context_heatmap(cond: pd.DataFrame, task: str, gene_space: str, metric: str, out: Path):
    sub = cond[(cond["task"].eq(task)) & (cond["gene_space"].eq(gene_space)) & (cond["metric"].eq(metric))].copy()
    if sub.empty:
        return
    piv = sub.pivot_table(index="heldout", columns="model", values="value", aggfunc="mean")
    piv = piv.reindex(columns=sorted(piv.columns, key=model_sort_key))
    fig, ax = plt.subplots(figsize=(1.3 * len(piv.columns) + 2, 0.55 * len(piv.index) + 2.4))
    im = ax.imshow(piv.values, aspect="auto", cmap="viridis")
    ax.set_xticks(np.arange(len(piv.columns)))
    ax.set_xticklabels(piv.columns, rotation=35, ha="right")
    ax.set_yticks(np.arange(len(piv.index)))
    ax.set_yticklabels(piv.index)
    ax.set_title(f"Held-out heterogeneity: {task} / {METRIC_META.get(metric, {}).get('label', metric)}")
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            val = piv.values[i, j]
            if np.isfinite(val):
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8, color="white" if val < np.nanmean(piv.values) else "black")
    fig.colorbar(im, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(out, dpi=220)
    plt.close(fig)


def plot_cytokine_strength(best: pd.DataFrame, task: str, gene_space: str, out: Path):
    # Real delta norm is used as cytokine/context response strength.
    strength = best[(best["task"].eq(task)) & (best["gene_space"].eq(gene_space)) & (best["metric"].eq("delta_norm_real"))][
        ["model", "heldout", "cytokine", "value"]
    ].rename(columns={"value": "delta_norm_real"})
    # Use one model-independent reference per heldout/cytokine; real norm should be nearly identical across models.
    strength_ref = strength.groupby(["heldout", "cytokine"], as_index=False)["delta_norm_real"].median()
    plot_metrics = ["pearson_delta", "delta_cosine_similarity", "energy_distance_pca", "covariance_corr_pca"]
    mdf = best[(best["task"].eq(task)) & (best["gene_space"].eq(gene_space)) & (best["metric"].isin(plot_metrics))]
    d = mdf.merge(strength_ref, on=["heldout", "cytokine"], how="inner")
    if d.empty:
        return pd.DataFrame()
    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), squeeze=False)
    for ax, metric in zip(axes.ravel(), plot_metrics):
        dm = d[d["metric"].eq(metric)]
        for model in sorted(dm["model"].unique(), key=model_sort_key):
            s = dm[dm["model"].eq(model)]
            ax.scatter(s["delta_norm_real"], s["value"], s=18, alpha=0.55, label=model)
            if len(s) >= 3 and s["delta_norm_real"].nunique() > 1:
                corr = s[["delta_norm_real", "value"]].corr(method="spearman").iloc[0, 1]
                rows.append({"task": task, "gene_space": gene_space, "model": model, "metric": metric, "spearman_with_real_delta_norm": corr, "n": len(s)})
        ax.set_xlabel("real delta norm (response strength)")
        ax.set_ylabel(METRIC_META.get(metric, {}).get("label", metric))
        ax.set_title(metric)
        ax.grid(alpha=0.25)
    handles, labels = axes[0,0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="upper center", ncol=3, frameon=True)
    fig.suptitle(f"Cytokine/context response strength vs metrics: {task} / {gene_space}", y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return pd.DataFrame(rows)


def table_to_md(df: pd.DataFrame, max_rows: int = 20) -> str:
    if df.empty:
        return "无可用数据。"
    sub = df.head(max_rows).copy()
    fmt = sub.copy()
    for col in fmt.columns:
        if pd.api.types.is_numeric_dtype(fmt[col]):
            fmt[col] = fmt[col].map(lambda x: "" if pd.isna(x) else f"{x:.4f}")
        else:
            fmt[col] = fmt[col].map(lambda x: "" if pd.isna(x) else str(x))
    headers = [str(c) for c in fmt.columns]
    rows = fmt.astype(str).values.tolist()
    widths = [len(h) for h in headers]
    for row in rows:
        widths = [max(w, len(v)) for w, v in zip(widths, row)]
    def line(vals):
        return "| " + " | ".join(str(v).ljust(w) for v, w in zip(vals, widths)) + " |"
    sep = "| " + " | ".join("-" * w for w in widths) + " |"
    return "\n".join([line(headers), sep] + [line(row) for row in rows])


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    FIGDIR.mkdir(parents=True, exist_ok=True)

    cell_eval_long = load_cell_eval_long()
    plus_long = load_plus_metrics()
    all_long = pd.concat([cell_eval_long, plus_long], ignore_index=True, sort=False)
    all_long = all_long[all_long["model"].ne("Stack")].copy()
    all_long.to_csv(OUTDIR / "metric_long_all_nonstack.csv", index=False)

    best = best_value_per_condition(all_long)
    best.to_csv(OUTDIR / "metric_long_preferred_nonstack.csv", index=False)
    cond, task_model = summarize_context_macro(best)
    cond.to_csv(OUTDIR / "metric_context_macro_by_heldout.csv", index=False)
    task_model.to_csv(OUTDIR / "metric_task_model_context_macro_summary.csv", index=False)

    # Main hvg2000 figures.
    radar_metrics = [
        "discrimination_score_cosine", "pearson_delta", "spearman_delta", "delta_cosine_similarity",
        "abs_log2_delta_norm_ratio", "overlap_at_100", "signed_recovery_at_100", "recovery_at_N_real",
        "energy_distance_pca", "mmd_rbf_pca", "covariance_corr_pca",
    ]
    bar_metrics = ["pearson_delta", "spearman_delta", "overlap_at_100", "signed_recovery_at_100", "energy_distance_pca", "covariance_corr_pca"]
    diff_metrics = ["pearson_delta", "overlap_at_100", "energy_distance_pca", "covariance_corr_pca"]

    cytokine_corrs = []
    for task in TASK_ORDER:
        plot_radar(task_model, task, "hvg2000", radar_metrics, FIGDIR / f"radar_{task}_hvg2000.png")
        plot_bar_points(cond, task, "hvg2000", bar_metrics, FIGDIR / f"bar_points_{task}_hvg2000.png")
        plot_heldout_delta(cond, task, "hvg2000", diff_metrics, "Perturbation mean", FIGDIR / f"heldout_delta_vs_perturbation_mean_{task}_hvg2000.png")
        plot_context_heatmap(cond, task, "hvg2000", "pearson_delta", FIGDIR / f"heldout_heatmap_pearson_delta_{task}_hvg2000.png")
        c = plot_cytokine_strength(best, task, "hvg2000", FIGDIR / f"cytokine_strength_vs_metrics_{task}_hvg2000.png")
        if not c.empty:
            cytokine_corrs.append(c)

    # Native ST+SE donor supplementary figure.
    plot_bar_points(cond, "donor", "native_full_protein", ["pearson_delta", "spearman_delta", "energy_distance_pca", "covariance_corr_pca"], FIGDIR / "bar_points_donor_stse_native_full_protein.png")

    corr_df = pd.concat(cytokine_corrs, ignore_index=True) if cytokine_corrs else pd.DataFrame()
    corr_df.to_csv(OUTDIR / "cytokine_strength_metric_spearman_correlations.csv", index=False)

    # Compact summary tables.
    selected_summary = task_model[
        (task_model["gene_space"].eq("hvg2000")) & task_model["metric"].isin(radar_metrics)
    ].pivot_table(index=["task", "model"], columns="metric", values="mean", aggfunc="mean").reset_index()
    selected_summary["model_order"] = selected_summary["model"].map(lambda x: model_sort_key(str(x)))
    selected_summary = selected_summary.sort_values(["task", "model_order"]).drop(columns="model_order")
    selected_summary.to_csv(OUTDIR / "main_hvg2000_task_model_summary_wide.csv", index=False)

    # Heterogeneity: per heldout spread across cytokines for structural metrics.
    hetero_metrics = ["delta_norm_real", "pearson_delta", "energy_distance_pca", "covariance_corr_pca"]
    hetero = best[(best["gene_space"].eq("hvg2000")) & best["metric"].isin(hetero_metrics)].groupby(
        ["task", "model", "heldout", "metric"], as_index=False
    ).agg(mean=("value", "mean"), sd=("value", "std"), q25=("value", lambda s: s.quantile(0.25)), q75=("value", lambda s: s.quantile(0.75)), n=("value", "count"))
    hetero.to_csv(OUTDIR / "heldout_heterogeneity_by_metric.csv", index=False)

    # Report.
    figs = sorted(FIGDIR.glob("*.png"))
    coverage = all_long.groupby(["task", "model", "gene_space", "metric_source"], as_index=False).agg(n_rows=("value", "size"))
    coverage["model_order"] = coverage["model"].map(lambda x: model_sort_key(str(x)))
    coverage = coverage.sort_values(["task", "gene_space", "model_order", "metric_source"]).drop(columns="model_order")

    md = []
    md.append("# Parse-PBMC 非 Stack 模型指标阶段性比较\n")
    md.append("生成时间：2026-08-18\n")
    md.append("\n## 1. 数据范围与可比性\n")
    md.append("本报告只整理目前已经完成的非 Stack 结果。主比较使用 `hvg2000` common gene space，包括 `ST+HVG`、`CellFlow`、`PerturbDiff`、`Perturbation mean`、`Context mean`。`ST+SE native` donor 结果来自 full/protein native space，只作为补充，不与 hvg2000 主表直接排名。\n")
    md.append("指标优先级规则：同一指标同时存在 Cell-Eval 与 Cell-Eval+ 时，优先使用 Cell-Eval+ 的修订版本；PDS、经典 Overlap、PR/ROC 等 Cell-Eval 原生指标仍来自 Cell-Eval。\n")
    md.append("\n## 2. 指标层次\n")
    md.append("- Perturbation identity：`discrimination_score_cosine`，衡量预测响应在真实扰动库中能否检索到正确扰动。\n")
    md.append("- Global effect：`pearson_delta`、`spearman_delta`、`delta_cosine_similarity`、`abs_log2_delta_norm_ratio`，分别反映 delta 线性一致性、排序一致性、方向一致性、扰动强度缩放偏差。\n")
    md.append("- DEG recovery：`overlap_at_100`、`signed_recovery_at_100`、`recovery_at_N_real`，反映 top DEG 找回、方向正确的找回、真实 DEG 数量自适应找回。\n")
    md.append("- Distribution recovery：`energy_distance_pca`、`mmd_rbf_pca`、`sliced_wasserstein_pca`、`covariance_corr_pca`，反映预测细胞分布与真实分布在 frozen PCA 空间中的距离和协方差结构一致性。\n")
    md.append("\n## 3. 覆盖情况\n")
    md.append(table_to_md(coverage, 40) + "\n")
    md.append("\n## 4. 主表：hvg2000 context-macro mean\n")
    md.append(table_to_md(selected_summary, 20) + "\n")
    md.append("\n## 5. 图形汇总\n")
    for fig in figs:
        rel = fig.relative_to(OUTDIR)
        md.append(f"![{fig.stem}]({rel.as_posix()})\n")
    md.append("\n## 6. 初步解读\n")
    md.append("- 主图中的柱状图以 held-out donor/celltype 为离散点，柱高是 context macro mean，误差条是 across-context SEM；因此不会让大细胞数 context 主导结论。\n")
    md.append("- 雷达图是同一 task、同一 hvg2000 gene space 内的 per-metric min-max 归一化，只用于比较相对 profile，不应解释为绝对分数。\n")
    md.append("- Donor 异质性主要看每个 donor 的点位分散和 heatmap；如果某模型在不同 donor 上方向一致，说明 donor zero-shot 更稳。\n")
    md.append("- Celltype 异质性主要看四个 held-out celltype 的点位差异；celltype task 通常更受细胞组成和 response 强度差异影响，不能只看总体均值。\n")
    md.append("- Cytokine 强度用 `delta_norm_real` 表征；强 response 下相关性提高而 distribution distance 也可能升高，说明模型能抓到方向但难完整恢复分布；弱 response 下 norm ratio 与相关性会更不稳定。\n")
    md.append("\n## 7. 输出文件\n")
    md.append("- `metric_long_all_nonstack.csv`：所有读取到的 long-format 指标。\n")
    md.append("- `metric_long_preferred_nonstack.csv`：按优先级去重后的推荐指标。\n")
    md.append("- `metric_context_macro_by_heldout.csv`：每个 held-out context 的 macro 指标。\n")
    md.append("- `metric_task_model_context_macro_summary.csv`：模型 x 任务汇总。\n")
    md.append("- `main_hvg2000_task_model_summary_wide.csv`：主指标宽表。\n")
    md.append("- `cytokine_strength_metric_spearman_correlations.csv`：cytokine response strength 与结构/全局指标的相关性。\n")

    (OUTDIR / "parse_pbmc_nonstack_metric_stage_report_zh.md").write_text("\n".join(md), encoding="utf-8")
    print(f"wrote {OUTDIR}")

if __name__ == "__main__":
    main()
