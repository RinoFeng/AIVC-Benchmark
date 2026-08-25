#!/usr/bin/env python3
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/data/zyfeng/State/tmp/matplotlib_cache")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

OUT = Path("/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_protein_hvg2000_20260804_cell_eval_comparison")
OUT.mkdir(parents=True, exist_ok=True)

ROOT = Path("/data/zyfeng/State/results")

SOURCES = [
    {
        "task": "donor",
        "model": "ST+HVG",
        "kind": "state",
        "dir": ROOT / "state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k/eval_best.ckpt",
    },
    {
        "task": "celltype",
        "model": "ST+HVG",
        "kind": "state",
        "dir": ROOT / "state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k/eval_best.ckpt",
    },
    {
        "task": "donor",
        "model": "CellFlow",
        "kind": "cellflow",
        "dir": ROOT / "cellflow/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/donor8_train1_val3_test_zeroshot/seed_42/state_matched_official_embeddings_pca/cell_eval_full_by_donor",
    },
    {
        "task": "celltype",
        "model": "CellFlow",
        "kind": "cellflow",
        "dir": ROOT / "cellflow/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/state_matched_official_embeddings_pca/cell_eval_full_by_celltype",
    },
    {
        "task": "donor",
        "model": "Context mean",
        "kind": "baseline",
        "dir": ROOT / "baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/context_mean",
    },
    {
        "task": "celltype",
        "model": "Context mean",
        "kind": "baseline",
        "dir": ROOT / "baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/celltype13_train1_val4_test_zeroshot/seed_42/context_mean",
    },
    {
        "task": "donor",
        "model": "Perturbation mean",
        "kind": "baseline",
        "dir": ROOT / "baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/perturbation_mean",
    },
    {
        "task": "celltype",
        "model": "Perturbation mean",
        "kind": "baseline",
        "dir": ROOT / "baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/celltype13_train1_val4_test_zeroshot/seed_42/perturbation_mean",
    },
]

METRIC_INFO = {
    "pearson_delta": {"direction": "higher", "label": "Pearson delta"},
    "mse": {"direction": "lower", "label": "MSE"},
    "mae": {"direction": "lower", "label": "MAE"},
    "mse_delta": {"direction": "lower", "label": "MSE delta"},
    "mae_delta": {"direction": "lower", "label": "MAE delta"},
    "overlap_at_N": {"direction": "higher", "label": "Overlap@N_real"},
    "overlap_at_50": {"direction": "higher", "label": "Overlap@50"},
    "overlap_at_100": {"direction": "higher", "label": "Overlap@100"},
    "overlap_at_200": {"direction": "higher", "label": "Overlap@200"},
    "overlap_at_500": {"direction": "higher", "label": "Overlap@500"},
    "precision_at_N": {"direction": "higher", "label": "Precision@N_real"},
    "precision_at_50": {"direction": "higher", "label": "Precision@50"},
    "precision_at_100": {"direction": "higher", "label": "Precision@100"},
    "precision_at_200": {"direction": "higher", "label": "Precision@200"},
    "precision_at_500": {"direction": "higher", "label": "Precision@500"},
    "pr_auc": {"direction": "higher", "label": "DE PR-AUC"},
    "roc_auc": {"direction": "higher", "label": "DE ROC-AUC"},
    "de_direction_match": {"direction": "higher", "label": "DE direction"},
    "de_spearman_lfc_sig": {"direction": "higher", "label": "DE LFC Spearman"},
    "discrimination_score_cosine": {"direction": "higher", "label": "PDS cosine"},
    "discrimination_score_l2": {"direction": "higher", "label": "PDS L2"},
    "discrimination_score_l1": {"direction": "higher", "label": "PDS L1"},
    "pearson_edistance": {"direction": "higher", "label": "Pearson e-distance"},
    "clustering_agreement": {"direction": "higher", "label": "Clustering agreement"},
}
CORE = [
    "pearson_delta", "mae", "mse", "overlap_at_N", "overlap_at_100", "precision_at_N", "precision_at_100", "pr_auc", "roc_auc",
    "de_direction_match", "de_spearman_lfc_sig", "discrimination_score_cosine",
]

COUNT_FILES = {
    "celltype": (Path("/data/zyfeng/State/results/summary/parse_pbmc_split_design_20260803/celltype_full_counts_pca_centrality.csv"), "cell_type"),
    "donor": (Path("/data/zyfeng/State/results/summary/parse_pbmc_split_design_20260803/donor_full_counts_pca_centrality.csv"), "donor"),
}


def sanitize_context(name: str) -> str:
    return name.replace("_results.csv", "").replace("_agg_results.csv", "").replace("-", "/")


def read_source(src: dict) -> tuple[list[pd.DataFrame], list[pd.DataFrame], list[dict]]:
    res_rows, agg_rows, missing = [], [], []
    d = Path(src["dir"])
    if not d.exists():
        missing.append({**src, "reason": "missing_dir"})
        return res_rows, agg_rows, missing
    files = sorted(d.glob("*_results.csv"))
    files = [f for f in files if not f.name.endswith("_agg_results.csv")]
    if not files:
        missing.append({**src, "reason": "no_results_csv"})
    for f in files:
        ctx = sanitize_context(f.name)
        df = pd.read_csv(f)
        df["task"] = src["task"]
        df["model"] = src["model"]
        df["kind"] = src["kind"]
        df["heldout"] = ctx
        df["source_file"] = str(f)
        res_rows.append(df)
    for f in sorted(d.glob("*_agg_results.csv")):
        ctx = sanitize_context(f.name)
        df = pd.read_csv(f)
        df["task"] = src["task"]
        df["model"] = src["model"]
        df["kind"] = src["kind"]
        df["heldout"] = ctx
        df["source_file"] = str(f)
        agg_rows.append(df)
    return res_rows, agg_rows, missing


all_res, all_agg, missing = [], [], []
for s in SOURCES:
    r, a, m = read_source(s)
    all_res.extend(r); all_agg.extend(a); missing.extend(m)

long = pd.concat(all_res, ignore_index=True) if all_res else pd.DataFrame()
agg_raw = pd.concat(all_agg, ignore_index=True) if all_agg else pd.DataFrame()
long.to_csv(OUT / "all_cell_eval_results_long.csv", index=False)
agg_raw.to_csv(OUT / "all_cell_eval_agg_results_raw.csv", index=False)
pd.DataFrame(missing).to_csv(OUT / "missing_or_excluded_sources.csv", index=False)

metric_cols = [c for c in METRIC_INFO if c in long.columns]
summary_rows = []
for (task, model, heldout), g in long.groupby(["task", "model", "heldout"], dropna=False):
    row = {"task": task, "model": model, "heldout": heldout, "n_perturbations": int(len(g))}
    for c in metric_cols:
        vals = pd.to_numeric(g[c], errors="coerce")
        row[f"{c}_mean"] = float(vals.mean())
        row[f"{c}_median"] = float(vals.median())
    summary_rows.append(row)
heldout_summary = pd.DataFrame(summary_rows)

for task_name, (count_file, key_col) in COUNT_FILES.items():
    if count_file.exists() and not heldout_summary.empty:
        counts = pd.read_csv(count_file)
        if key_col in counts.columns and "n_cells" in counts.columns:
            count_map = counts.set_index(key_col)["n_cells"].to_dict()
            mask = heldout_summary["task"] == task_name
            heldout_summary.loc[mask, "n_cells"] = heldout_summary.loc[mask, "heldout"].map(count_map)

heldout_summary.to_csv(OUT / "heldout_model_metric_summary.csv", index=False)

macro_rows = []
for (task, model), g in heldout_summary.groupby(["task", "model"], dropna=False):
    row = {"task": task, "model": model, "n_heldout": int(g["heldout"].nunique())}
    for c in metric_cols:
        col = f"{c}_mean"
        if col in g:
            row[f"{c}_context_macro_mean"] = float(g[col].mean())
            info = METRIC_INFO[c]["direction"]
            row[f"{c}_worst_context"] = float(g[col].min() if info == "higher" else g[col].max())
            row[f"{c}_best_context"] = float(g[col].max() if info == "higher" else g[col].min())
    macro_rows.append(row)
macro = pd.DataFrame(macro_rows)
macro.to_csv(OUT / "task_model_context_macro_summary.csv", index=False)

weighted_rows = []
if "n_cells" in heldout_summary.columns:
    for (task, model), g in heldout_summary.groupby(["task", "model"], dropna=False):
        row = {"task": task, "model": model, "n_heldout": int(g["heldout"].nunique())}
        valid_weights = pd.to_numeric(g["n_cells"], errors="coerce")
        row["total_weight_n_cells"] = float(valid_weights.sum()) if valid_weights.notna().any() else np.nan
        for c in metric_cols:
            col = f"{c}_mean"
            if col not in g:
                continue
            vals = pd.to_numeric(g[col], errors="coerce")
            ok = vals.notna() & valid_weights.notna() & (valid_weights > 0)
            row[f"{c}_cell_count_weighted_mean"] = float(np.average(vals[ok], weights=valid_weights[ok])) if ok.any() else np.nan
        weighted_rows.append(row)
weighted = pd.DataFrame(weighted_rows)
weighted.to_csv(OUT / "task_model_cell_count_weighted_summary.csv", index=False)

# Rank table on core metrics. Higher rank_score means better.
rank_rows = []
for task, g in macro.groupby("task"):
    rg = g[["task", "model"]].copy()
    score = np.zeros(len(rg), dtype=float)
    n = 0
    for c in CORE:
        col = f"{c}_context_macro_mean"
        if col not in g:
            continue
        vals = pd.to_numeric(g[col], errors="coerce")
        if vals.notna().sum() < 2:
            continue
        ascending = METRIC_INFO[c]["direction"] == "lower"
        ranks = vals.rank(ascending=ascending, method="average")
        # Convert so larger is better.
        score += (len(vals) + 1 - ranks).to_numpy()
        rg[f"rank_{c}"] = (len(vals) + 1 - ranks).to_numpy()
        n += 1
    rg["mean_rank_score"] = score / max(n, 1)
    rg["n_ranked_metrics"] = n
    rank_rows.append(rg)
ranks = pd.concat(rank_rows, ignore_index=True) if rank_rows else pd.DataFrame()
ranks.to_csv(OUT / "task_model_rank_summary_core_metrics.csv", index=False)

sns.set_theme(style="whitegrid", context="talk")
model_order = ["ST+HVG", "CellFlow", "Context mean", "Perturbation mean"]
palette = {"ST+HVG": "#2f6f9f", "CellFlow": "#c76f2e", "Context mean": "#7b8d42", "Perturbation mean": "#8a5a9e"}

# Per heldout core metric bars.
for task in sorted(long["task"].unique()):
    for metric in CORE:
        col = f"{metric}_mean"
        if col not in heldout_summary:
            continue
        df = heldout_summary[heldout_summary["task"] == task].copy()
        if df.empty or df[col].notna().sum() == 0:
            continue
        plt.figure(figsize=(max(10, 1.2 * df["heldout"].nunique()), 5.5))
        ax = sns.barplot(data=df, x="heldout", y=col, hue="model", hue_order=model_order, palette=palette, errorbar=None)
        ax.set_title(f"Parse-PBMC {task}: {METRIC_INFO[metric]['label']} by held-out context")
        ax.set_xlabel("held-out context")
        ax.set_ylabel(METRIC_INFO[metric]["label"])
        ax.tick_params(axis="x", rotation=25)
        ax.legend(title="model", bbox_to_anchor=(1.02, 1), loc="upper left")
        plt.tight_layout()
        plt.savefig(OUT / f"{task}_{metric}_by_heldout_model.png", dpi=220)
        plt.close()

# Horizontal model comparison compact grid for selected metrics.
plot_metrics = [m for m in ["pearson_delta", "mae", "overlap_at_N", "overlap_at_100", "precision_at_N", "precision_at_100", "pr_auc", "de_direction_match", "discrimination_score_cosine"] if f"{m}_context_macro_mean" in macro]
for task in sorted(macro["task"].unique()):
    df = macro[macro["task"] == task].copy()
    fig, axes = plt.subplots(len(plot_metrics), 1, figsize=(10, 2.4 * len(plot_metrics)), sharex=False)
    if len(plot_metrics) == 1:
        axes = [axes]
    for ax, metric in zip(axes, plot_metrics):
        col = f"{metric}_context_macro_mean"
        d = df[["model", col]].dropna().copy()
        d["model"] = pd.Categorical(d["model"], categories=model_order, ordered=True)
        d = d.sort_values("model")
        sns.barplot(data=d, y="model", x=col, palette=palette, hue="model", dodge=False, legend=False, ax=ax)
        ax.set_title(METRIC_INFO[metric]["label"] + f" ({METRIC_INFO[metric]['direction']} better)")
        ax.set_xlabel("context macro mean")
        ax.set_ylabel("")
    fig.suptitle(f"Parse-PBMC {task}: model comparison across cell-eval metrics", y=1.002)
    plt.tight_layout()
    plt.savefig(OUT / f"{task}_model_comparison_core_metrics.png", dpi=220, bbox_inches="tight")
    plt.close()

# Heatmap normalized scores.
for task in sorted(macro["task"].unique()):
    df = macro[macro["task"] == task].set_index("model")
    heat = []
    labels = []
    for metric in plot_metrics:
        col = f"{metric}_context_macro_mean"
        vals = pd.to_numeric(df[col], errors="coerce")
        if vals.notna().sum() < 2:
            continue
        vmin, vmax = vals.min(), vals.max()
        if np.isclose(vmin, vmax):
            scaled = vals * 0 + 0.5
        else:
            scaled = (vals - vmin) / (vmax - vmin)
        if METRIC_INFO[metric]["direction"] == "lower":
            scaled = 1 - scaled
        heat.append(scaled.reindex(model_order))
        labels.append(METRIC_INFO[metric]["label"])
    if heat:
        hdf = pd.DataFrame(heat, index=labels).T
        plt.figure(figsize=(1.2 * len(labels) + 3, 4.8))
        ax = sns.heatmap(hdf, annot=True, fmt=".2f", cmap="viridis", vmin=0, vmax=1, linewidths=.5)
        ax.set_title(f"Parse-PBMC {task}: normalized model scores (1=best per metric)")
        ax.set_xlabel("metric")
        ax.set_ylabel("model")
        plt.xticks(rotation=35, ha="right")
        plt.tight_layout()
        plt.savefig(OUT / f"{task}_normalized_score_heatmap.png", dpi=220)
        plt.close()

# Write markdown summary.

def df_to_md(df: pd.DataFrame, floatfmt: str = ".4f") -> str:
    if df.empty:
        return "(empty)"
    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    nd = int(floatfmt.strip('.f')) if floatfmt.startswith('.') and floatfmt.endswith('f') else 4
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if isinstance(v, (float, np.floating)):
                vals.append("NA" if pd.isna(v) else f"{float(v):.{nd}f}")
            else:
                vals.append(str(v))
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)

def fmt(x, nd=3):
    if pd.isna(x): return "NA"
    return f"{x:.{nd}f}"

lines = []
lines.append("# Parse-PBMC context zero-shot cell-eval 阶段性比较\n")
lines.append("生成时间：2026-08-13\n")
lines.append("\n## 纳入范围\n")
lines.append("纳入：State ST+HVG、CellFlow、context mean baseline、perturbation mean baseline。\n")
lines.append("排除：State ST+SE，因为当前仅训练和预测基本完成，full cell-eval 结果未完整落地，避免与已完成模型混比。\n")
lines.append("\n## 输出文件\n")
lines.append(f"- 统一长表：`{OUT / 'all_cell_eval_results_long.csv'}`\n")
lines.append(f"- held-out 汇总：`{OUT / 'heldout_model_metric_summary.csv'}`\n")
lines.append(f"- task/model context macro 汇总：`{OUT / 'task_model_context_macro_summary.csv'}`\n")
lines.append(f"- task/model cell-count weighted 补充汇总：`{OUT / 'task_model_cell_count_weighted_summary.csv'}`\n")
lines.append(f"- 核心指标排名：`{OUT / 'task_model_rank_summary_core_metrics.csv'}`\n")
lines.append("\n## 核心结论\n")
for task in sorted(macro["task"].unique()):
    lines.append(f"\n### {task}\n")
    sub = macro[macro["task"] == task].copy()
    cols = ["pearson_delta", "mae", "overlap_at_N", "overlap_at_100", "precision_at_N", "precision_at_100", "pr_auc", "de_direction_match", "discrimination_score_cosine"]
    table_cols = ["model"]
    for c in cols:
        cc = f"{c}_context_macro_mean"
        if cc in sub:
            table_cols.append(cc)
    show = sub[table_cols].copy()
    rename = {f"{c}_context_macro_mean": METRIC_INFO[c]["label"] for c in cols if f"{c}_context_macro_mean" in show}
    show = show.rename(columns=rename)
    lines.append(df_to_md(show, floatfmt=".4f"))
    lines.append("\n")
    if task in set(ranks["task"]):
        rr = ranks[ranks["task"] == task].sort_values("mean_rank_score", ascending=False)
        lines.append("核心指标平均排名分数（越高越好）：\n")
        lines.append(df_to_md(rr[["model", "mean_rank_score", "n_ranked_metrics"]], floatfmt=".3f"))
        lines.append("\n")

    if not weighted.empty and task in set(weighted["task"]):
        ws = weighted[weighted["task"] == task].copy()
        wcols = ["model"]
        for c in cols:
            cc = f"{c}_cell_count_weighted_mean"
            if cc in ws:
                wcols.append(cc)
        wshow = ws[wcols].copy()
        wrename = {f"{c}_cell_count_weighted_mean": METRIC_INFO[c]["label"] for c in cols if f"{c}_cell_count_weighted_mean" in wshow}
        wshow = wshow.rename(columns=wrename)
        lines.append("按 held-out context 细胞数加权的补充表（不作为主排名）：\n")
        lines.append(df_to_md(wshow, floatfmt=".4f"))
        lines.append("\n")
lines.append("\n## 图表\n")
for f in sorted(OUT.glob("*.png")):
    lines.append(f"- `{f}`\n")
lines.append("\n## 解释注意\n")
lines.append("- `MAE/MSE` 是 lower better；大多数 correlation/overlap/precision/PDS 是 higher better。\n")
lines.append("- `Overlap@N_real` / `Precision@N_real` 使用每个 perturbation 在 real-vs-control DE 中的显著 DE 数量作为 N；虽然所有模型都在同一个 2000 HVG 空间评估，但 N 会随 perturbation 和 held-out context 的真实 DE 数量变化，不等同于固定 `Overlap@2000`，也不会天然相同。\n")
lines.append("- 主结论默认使用 context macro mean，即每个 held-out donor/celltype 等权。这对 zero-shot 泛化更合适，避免大 celltype 或大 donor 因细胞数多而主导总分。\n")
lines.append("- cell-count weighted 表只作为补充敏感性分析，回答“按细胞总体平均”的问题；如果它和 macro 结论不同，应优先解释 context 异质性，而不是直接用 weighted 结果替代主结论。\n")
lines.append("- donor 和 celltype 是不同泛化难度，不能直接把两个任务的绝对值混成一个总分。\n")
lines.append("- baseline 结果用于判断模型是否真正超过简单均值策略；如果模型只在 PDS 上高但 MAE/DE 低，需要谨慎解释。\n")
lines.append("- ST+SE full cell-eval 未纳入本阶段横向主图，后续完成后应复用同一脚本追加。\n")
(OUT / "parse_pbmc_context_zeroshot_cell_eval_stage_summary_zh.md").write_text("\n".join(lines))

print(f"Wrote {OUT}")
