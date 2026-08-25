#!/usr/bin/env python
"""Analyze whether fixed DE top-K choices are appropriate for Parse-PBMC."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


BASE = Path("/data/zyfeng/State/results/summary/parse_pbmc_all_completed_metrics_report_20260819")
FIGDIR = BASE / "figures"
TOPK_DIR = BASE / "de_topk_choice"
TOPK_DIR.mkdir(parents=True, exist_ok=True)

MODEL_ORDER = [
    "Context mean",
    "Perturbation mean",
    "CellFlow",
    "PerturbDiff",
    "ST+HVG",
    "ST+SE",
    "Stack matched",
]
STANDARD_MODELS = [m for m in MODEL_ORDER if m != "Stack matched"]
TOPKS = [50, 100, 200, 500]


def model_order(model: str) -> int:
    return MODEL_ORDER.index(model) if model in MODEL_ORDER else 999


def fmt(x: float) -> str:
    if pd.isna(x):
        return ""
    if abs(x) >= 100:
        return f"{x:.1f}"
    return f"{x:.3f}"


def md_table(df: pd.DataFrame, max_rows: int = 60) -> str:
    if df.empty:
        return "无可用数据。"
    sub = df.head(max_rows).copy()
    for c in sub.columns:
        if pd.api.types.is_numeric_dtype(sub[c]):
            sub[c] = sub[c].map(fmt)
        else:
            sub[c] = sub[c].map(lambda x: "" if pd.isna(x) else str(x))
    headers = list(sub.columns)
    rows = sub.astype(str).values.tolist()
    widths = [len(h) for h in headers]
    for row in rows:
        widths = [max(w, len(v)) for w, v in zip(widths, row)]
    line = lambda vals: "| " + " | ".join(str(v).ljust(w) for v, w in zip(vals, widths)) + " |"
    sep = "| " + " | ".join("-" * w for w in widths) + " |"
    return "\n".join([line(headers), sep] + [line(r) for r in rows])


def de_real_distribution(long_all: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    # Main distribution: common HVG, standard full-prediction models only.
    main = long_all[
        (long_all["gene_space"].eq("hvg2000"))
        & (long_all["protocol"].eq("standard_full_prediction"))
        & (long_all["model"].isin(STANDARD_MODELS))
        & (long_all["metric"].isin(["n_real_sig", "de_nsig_counts_real"]))
    ].copy()
    # Median over models protects against duplicated real-DE rows and small
    # numerical/reporting differences between model-specific Cell-Eval outputs.
    cond = (
        main.groupby(["task", "heldout", "cytokine", "metric"], as_index=False)["value"]
        .median()
        .rename(columns={"value": "n_real_de"})
    )
    cond["source_scope"] = "common_hvg2000_standard"

    stack = long_all[
        (long_all["gene_space"].eq("hvg2000"))
        & (long_all["protocol"].eq("matched_stratified_sampled"))
        & (long_all["metric"].isin(["n_real_sig", "de_nsig_counts_real"]))
    ].copy()
    if not stack.empty:
        stack = (
            stack.groupby(["task", "heldout", "cytokine", "metric"], as_index=False)["value"]
            .median()
            .rename(columns={"value": "n_real_de"})
        )
        stack["source_scope"] = "stack_matched_sampled_hvg2000"
        cond_all = pd.concat([cond, stack], ignore_index=True, sort=False)
    else:
        cond_all = cond

    rows = []
    for (scope, task, metric), d in cond_all.groupby(["source_scope", "task", "metric"]):
        vals = d["n_real_de"].dropna().astype(float)
        if vals.empty:
            continue
        rec = {
            "source_scope": scope,
            "task": task,
            "metric": metric,
            "n_conditions": len(vals),
            "mean": vals.mean(),
            "sd": vals.std(),
            "min": vals.min(),
            "q10": vals.quantile(0.10),
            "q25": vals.quantile(0.25),
            "median": vals.median(),
            "q75": vals.quantile(0.75),
            "q90": vals.quantile(0.90),
            "q95": vals.quantile(0.95),
            "max": vals.max(),
        }
        for k in TOPKS:
            rec[f"frac_Nreal_le_{k}"] = (vals <= k).mean()
            rec[f"frac_Nreal_ge_{k}"] = (vals >= k).mean()
        rows.append(rec)
    stats = pd.DataFrame(rows)
    return cond_all, stats


def plot_de_real_distribution(cond: pd.DataFrame) -> None:
    main = cond[(cond["source_scope"].eq("common_hvg2000_standard")) & (cond["metric"].eq("n_real_sig"))]
    if main.empty:
        main = cond[(cond["source_scope"].eq("common_hvg2000_standard")) & (cond["metric"].eq("de_nsig_counts_real"))]
    tasks = [t for t in ["donor", "celltype"] if t in main["task"].unique()]
    fig, axes = plt.subplots(len(tasks), 2, figsize=(17, 6.2 * len(tasks)), dpi=170)
    if len(tasks) == 1:
        axes = np.array([axes])
    for i, task in enumerate(tasks):
        vals = main[main["task"].eq(task)]["n_real_de"].dropna().astype(float).to_numpy()
        ax = axes[i, 0]
        bins = np.linspace(0, max(500, np.nanpercentile(vals, 98)), 45)
        ax.hist(vals, bins=bins, color="#4C78A8", alpha=0.78, edgecolor="white")
        for k, c in zip(TOPKS, ["#666666", "#E45756", "#54A24B", "#B279A2"]):
            ax.axvline(k, linestyle="--", linewidth=2.0, color=c, label=f"Top {k}")
        ax.set_title(f"{task}: real DE count distribution", fontsize=17)
        ax.set_xlabel("N_real significant DE genes", fontsize=13)
        ax.set_ylabel("Condition count", fontsize=13)
        ax.tick_params(labelsize=11)
        ax.grid(axis="y", alpha=0.25)
        ax.legend(fontsize=11, frameon=True)

        ax = axes[i, 1]
        xs = np.sort(vals)
        ys = np.arange(1, len(xs) + 1) / len(xs)
        ax.plot(xs, ys, color="#4C78A8", linewidth=2.5)
        for k, c in zip(TOPKS, ["#666666", "#E45756", "#54A24B", "#B279A2"]):
            ax.axvline(k, linestyle="--", linewidth=2.0, color=c)
            ax.text(k, 0.04, f"{k}", rotation=90, va="bottom", ha="right", fontsize=11, color=c)
        ax.set_title(f"{task}: ECDF of N_real", fontsize=17)
        ax.set_xlabel("N_real significant DE genes", fontsize=13)
        ax.set_ylabel("Fraction of conditions <= x", fontsize=13)
        ax.tick_params(labelsize=11)
        ax.grid(alpha=0.25)
    fig.suptitle("Common 2000HVG standard runs: real DE count vs fixed top-K", fontsize=22, y=0.995)
    fig.tight_layout(rect=[0.02, 0.02, 0.99, 0.96])
    fig.savefig(TOPK_DIR / "real_de_count_distribution_ecdf_common_hvg2000.png", bbox_inches="tight")
    plt.close(fig)


def topk_metric_curves(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    metrics = {
        "overlap": {50: "overlap_at_50", 100: "overlap_at_100", 200: "overlap_at_200", 500: "overlap_at_500"},
        "precision": {50: "precision_at_50", 100: "precision_at_100", 200: "precision_at_200", 500: "precision_at_500"},
        "signed_recovery": {50: "signed_recovery_at_50", 100: "signed_recovery_at_100", 200: "signed_recovery_at_200"},
    }
    for kind, kmap in metrics.items():
        for k, metric in kmap.items():
            d = summary[
                (summary["gene_space"].eq("hvg2000"))
                & (summary["metric"].eq(metric))
                & (summary["model"].isin(MODEL_ORDER))
            ].copy()
            if d.empty:
                continue
            d["top_k"] = k
            d["topk_metric_family"] = kind
            rows.append(d)
    return pd.concat(rows, ignore_index=True, sort=False) if rows else pd.DataFrame()


def plot_topk_curves(curves: pd.DataFrame) -> None:
    if curves.empty:
        return
    for task in ["donor", "celltype"]:
        fig, axes = plt.subplots(1, 3, figsize=(21, 6.8), dpi=170)
        for ax, family in zip(axes, ["overlap", "precision", "signed_recovery"]):
            sub = curves[(curves["task"].eq(task)) & (curves["topk_metric_family"].eq(family))]
            if sub.empty:
                ax.axis("off")
                continue
            for model in [m for m in MODEL_ORDER if m in sub["model"].unique()]:
                d = sub[sub["model"].eq(model)].sort_values("top_k")
                ax.errorbar(d["top_k"], d["mean"], yerr=d["sd"], marker="o", linewidth=2.2, capsize=4, label=model)
            ax.set_title(f"{family.replace('_', ' ').title()} across top-K", fontsize=16)
            ax.set_xlabel("Top-K", fontsize=13)
            ax.set_ylabel("Context macro mean", fontsize=13)
            ax.set_xticks(TOPKS)
            ax.tick_params(labelsize=11)
            ax.grid(alpha=0.25)
        handles, labels = axes[0].get_legend_handles_labels()
        if handles:
            fig.legend(handles, labels, loc="center right", bbox_to_anchor=(0.995, 0.52), ncol=1, fontsize=11, frameon=True)
        fig.suptitle(f"{task}: DE recovery sensitivity to fixed top-K", fontsize=21, y=0.98)
        fig.tight_layout(rect=[0.02, 0.02, 0.86, 0.92])
        fig.savefig(TOPK_DIR / f"topk_metric_curves_{task}_common_hvg2000.png", bbox_inches="tight")
        plt.close(fig)


def choose_recommendation(stats: pd.DataFrame) -> pd.DataFrame:
    rows = []
    main = stats[(stats["source_scope"].eq("common_hvg2000_standard")) & (stats["metric"].eq("n_real_sig"))]
    if main.empty:
        main = stats[(stats["source_scope"].eq("common_hvg2000_standard")) & (stats["metric"].eq("de_nsig_counts_real"))]
    for _, r in main.iterrows():
        median = r["median"]
        q25 = r["q25"]
        frac_le_100 = r.get("frac_Nreal_le_100", np.nan)
        frac_ge_200 = r.get("frac_Nreal_ge_200", np.nan)
        if median >= 450:
            rec = "Top100 as strict-core main; add Top500/N_real in supplement"
        elif median >= 200 and frac_le_100 < 0.35:
            rec = "Top100 as strict-core main; add Top200/Top500/N_real in supplement"
        elif median >= 100:
            rec = "Top100 main is reasonable; keep N_real adaptive as co-primary"
        else:
            rec = "Top50 or N_real adaptive is safer; Top100 may include many non-DE genes"
        rows.append(
            {
                "task": r["task"],
                "median_Nreal": median,
                "q25_Nreal": q25,
                "q75_Nreal": r["q75"],
                "frac_Nreal_le_100": frac_le_100,
                "frac_Nreal_ge_200": frac_ge_200,
                "recommendation": rec,
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    long_all = pd.read_csv(BASE / "metric_long_all_completed.csv")
    summary = pd.read_csv(BASE / "metric_task_model_context_macro_summary.csv")
    cond, stats = de_real_distribution(long_all)
    curves = topk_metric_curves(summary)
    rec = choose_recommendation(stats)

    cond.to_csv(TOPK_DIR / "real_de_count_by_condition.csv", index=False)
    stats.to_csv(TOPK_DIR / "real_de_count_distribution_stats.csv", index=False)
    curves.to_csv(TOPK_DIR / "topk_metric_curves_common_hvg2000.csv", index=False)
    rec.to_csv(TOPK_DIR / "topk_recommendation.csv", index=False)

    plot_de_real_distribution(cond)
    plot_topk_curves(curves)

    md = []
    md.append("# Parse-PBMC DE Top-K 选择分析")
    md.append("")
    md.append("口径：主分析使用 common 2000HVG、standard full-prediction 的真实 DE 数分布；Stack matched-sampled 因采样口径不同，只在 CSV 中保留补充，不进入主推荐。")
    md.append("")
    md.append("## N_real 分布统计")
    md.append(md_table(stats[stats["source_scope"].eq("common_hvg2000_standard")], 20))
    md.append("")
    md.append("## Top-K 推荐")
    md.append(md_table(rec, 10))
    md.append("")
    md.append("## 图")
    md.append("![real_de_count_distribution_ecdf_common_hvg2000](real_de_count_distribution_ecdf_common_hvg2000.png)")
    md.append("")
    for task in ["donor", "celltype"]:
        md.append(f"![topk_metric_curves_{task}_common_hvg2000](topk_metric_curves_{task}_common_hvg2000.png)")
    md.append("")
    md.append("## 解读")
    md.append("- `Top100` 的意义是严格 core DEG recovery：只看最强的一小段真实响应，避免 weak/noisy DEG 影响。")
    md.append("- 如果大部分 `N_real` 明显大于 100，`Top100` 不代表完整 DEG 恢复，而是 high-effect core 恢复。")
    md.append("- `Top200` 是中间敏感性分析；在当前 Parse-PBMC common 2000HVG 结果里，`N_real` 中位数更接近 500 而不是 200。")
    md.append("- `Top500` 更适合作为 broad DEG recovery 的固定 K 补充，尤其 celltype 的 `N_real` 中位数约 500；但它会引入更多弱效应/噪声 gene，且在小 `N_real` condition 中会超出真实显著 DE 规模。")
    md.append("- `recovery_at_N_real` 适合作为自适应补充，因为它随真实 DE 数变化；但不同 condition 难度和噪声也会被带入。")
    md.append("- 建议主表保留 `signed_recovery_at_100` 或 `overlap_at_100`，同时报告 `recovery_at_N_real`；supplementary 放 Top50/Top200/Top500 曲线。若后续需要 broad signed recovery，建议补充实现 `signed_recovery_at_500`。")
    (TOPK_DIR / "de_topk_choice_analysis_zh.md").write_text("\n\n".join(md) + "\n", encoding="utf-8")

    print(TOPK_DIR)
    print(rec.to_string(index=False))


if __name__ == "__main__":
    main()
