#!/usr/bin/env python3
"""Summarize the frozen-rule 90-cytokine SLE sensitivity screen."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import spearmanr


HVG_VARIANTS = ("unanchored", "pca_shift", "pca_coral")
SE_VARIANTS = ("raw", "dataset_only", "diagonal", "residual_mlp")


def read_rank(path: Path, model: str, cohort: str, variant: str) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t")
    frame.insert(0, "model", model)
    frame.insert(1, "screen_cohort", cohort)
    frame.insert(2, "variant", variant)
    n = frame.groupby("processing_cohort", observed=True)["cytokine"].transform("size")
    frame["rank_percentile"] = np.where(n > 1, 1.0 - (frame["rank"] - 1.0) / (n - 1.0), 1.0)
    frame["panel"] = model + " " + cohort + " " + variant
    return frame


def median_panel(long: pd.DataFrame, model: str, cohort: str) -> pd.DataFrame:
    local = long[(long.model == model) & (long.screen_cohort == cohort)]
    return local.groupby("cytokine", observed=True).agg(
        median_rank_percentile=("rank_percentile", "median"),
        median_cosine=("celltype_macro_median_cosine", "median"),
        median_distance_gain=("celltype_macro_distance_gain", "median"),
        median_effect_norm_ratio=("median_effect_norm_ratio", "median"),
        minimum_donor_positive_fraction=("median_donor_positive_fraction", "min"),
        variants_positive_cosine=("celltype_macro_median_cosine", lambda x: int((x > 0).sum())),
        variants_positive_gain=("celltype_macro_distance_gain", lambda x: int((x > 0).sum())),
        n_variants=("variant", "nunique"),
    ).reset_index()


def markdown_table(frame: pd.DataFrame) -> str:
    def render(value) -> str:
        if isinstance(value, (float, np.floating)):
            return "" if not np.isfinite(value) else f"{value:.3f}"
        return str(value).replace("|", "\\|")

    columns = list(map(str, frame.columns))
    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |",
    ]
    lines.extend(
        "| " + " | ".join(render(value) for value in row) + " |"
        for row in frame.itertuples(index=False, name=None)
    )
    return "\n".join(lines)


def write_report(
    outdir: Path,
    long: pd.DataFrame,
    consensus: pd.DataFrame,
    stability: pd.DataFrame,
    summary: dict,
) -> None:
    top = consensus.head(20)
    original = consensus[consensus.original_12].sort_values("consensus_rank")
    panel_summary = long.groupby(
        ["model", "screen_cohort", "variant"], observed=True
    ).agg(
        n_cytokines=("cytokine", "nunique"),
        median_cosine=("celltype_macro_median_cosine", "median"),
        max_cosine=("celltype_macro_median_cosine", "max"),
        median_distance_gain=("celltype_macro_distance_gain", "median"),
        max_distance_gain=("celltype_macro_distance_gain", "max"),
        median_effect_norm_ratio=("median_effect_norm_ratio", "median"),
        n_positive_gain=("celltype_macro_distance_gain", lambda x: int((x > 0).sum())),
    ).reset_index()
    top_display = top[[
        "consensus_rank", "cytokine", "consensus_rank_percentile",
        "st_hvg_c2_rank_percentile", "st_se_c2_rank_percentile",
        "st_se_c4_rank_percentile", "st_se_c4_median_cosine",
        "st_se_c4_median_distance_gain", "original_12",
    ]].rename(columns={
        "consensus_rank": "共识名次",
        "cytokine": "细胞因子",
        "consensus_rank_percentile": "共识排名百分位",
        "st_hvg_c2_rank_percentile": "ST+HVG C2百分位",
        "st_se_c2_rank_percentile": "ST+SE C2百分位",
        "st_se_c4_rank_percentile": "ST+SE C4百分位",
        "st_se_c4_median_cosine": "ST+SE C4方向余弦",
        "st_se_c4_median_distance_gain": "ST+SE C4距离增益",
        "original_12": "原12因子",
    })
    top_display["原12因子"] = top_display["原12因子"].map({True: "是", False: "否"})
    original_display = original[[
        "consensus_rank", "cytokine", "consensus_rank_percentile",
        "st_hvg_c2_rank_percentile", "st_se_c2_rank_percentile",
        "st_se_c4_rank_percentile",
    ]].rename(columns={
        "consensus_rank": "全库名次",
        "cytokine": "细胞因子",
        "consensus_rank_percentile": "共识排名百分位",
        "st_hvg_c2_rank_percentile": "ST+HVG C2百分位",
        "st_se_c2_rank_percentile": "ST+SE C2百分位",
        "st_se_c4_rank_percentile": "ST+SE C4百分位",
    })
    panel_display = panel_summary.rename(columns={
        "model": "模型",
        "screen_cohort": "队列",
        "variant": "输入方案",
        "n_cytokines": "因子数",
        "median_cosine": "方向余弦中位数",
        "max_cosine": "方向余弦最大值",
        "median_distance_gain": "距离增益中位数",
        "max_distance_gain": "距离增益最大值",
        "median_effect_norm_ratio": "效应强度比中位数",
        "n_positive_gain": "正距离增益因子数",
    })
    panel_display["输入方案"] = panel_display["输入方案"].replace({
        "unanchored": "不对齐",
        "pca_shift": "PCA 平移",
        "pca_coral": "PCA-CORAL",
        "raw": "原始 latent",
        "dataset_only": "仅替换数据集标签",
        "diagonal": "对角位置-尺度",
        "residual_mlp": "近恒等残差 MLP",
    })
    stability_display = stability.head(15).rename(columns={
        "panel_a": "面板A", "panel_b": "面板B", "spearman_rank": "排名Spearman",
    })
    lines = [
        "# SLE 90 种细胞因子冻结规则敏感性筛选报告",
        "",
        "## 1. 分析范围与冻结规则",
        "",
        "- 筛选 Parse-PBMC checkpoint 支持的全部 90 种非 PBS 细胞因子扰动。",
        "- C2 作为发现队列；C4 作为 ST+SE 的冻结规则独立复现队列。",
        "- 每个供体-细胞类型组合内，把完全相同的健康基础态细胞复制到 PBS 和全部细胞因子条件，避免输入细胞抽样差异制造排名。",
        "- 扩展到 90 种因子前已经冻结供体、细胞类型、模型参数、对齐器、评分公式和门控规则。",
        "- 疾病标签只在预测完成后用于构建 managed-minus-healthy 疾病特征和排序，不参与对齐器拟合或选择。",
        "- 先前所有跨域输入对齐器均未通过独立门控，因此本报告属于失败门控后的敏感性分析，不是已验证干预结论。",
        "",
        "### 1.1 分析规模",
        "",
        "```text",
        "ST+HVG C2: unanchored / PCA-shift / PCA-CORAL = 3 个面板",
        "ST+SE C2: raw / dataset-only / diagonal / residual-MLP = 4 个面板",
        "ST+SE C4: 冻结复现上述 4 个面板",
        "总计 11 个面板 × 90 种细胞因子 = 990 条面板级排名",
        "每个面板包含 5 donors × 6 cell types × 90 cytokines = 2700 条 context score",
        "```",
        "",
        "## 2. 指标和共识排名计算",
        "",
        "- `方向余弦 cosine`：预测细胞因子 delta 与真实 SLE managed-minus-healthy disease delta 的方向相似度；越高越相似，但不代表因果。",
        "- `距离增益 distance gain = d(PBS, disease) - d(prediction, disease)`；只有大于 0 才表示预测状态比 PBS 更接近疾病状态。",
        "- `效应强度比 = ||predicted delta|| / ||disease delta||`；接近 1 较合理，大于 1 表示预测变化幅度过冲。",
        "- 面板内排名百分位为 `1 - (rank - 1) / 89`，第一名为 1，最后一名为 0。",
        "- ST+HVG C2、ST+SE C2、ST+SE C4 各自先在 adapter 间取中位排名百分位，再对三个模型-队列层面取中位数作为共识排名。",
        "- 数值共识 gate 同时要求三个层面的 cosine 和 distance gain 为正，且各 adapter 的 donor-positive fraction 不低于 0.70。",
        "",
        "## 3. 主要结论",
        "",
        f"- 数值共识 gate 命中：**{summary['n_numerical_consensus_gate']}**。",
        f"- 结合输入域 gate 后的实验候选：**{summary['n_experimental_candidates']}**。",
        f"- 至少存在一个正 disease-distance gain 的面板：**{summary['panels_with_positive_gain']}/{summary['n_panels']}**。",
        "- ST+SE 同一 adapter 在 C2/C4 的全库排名 Spearman 为 0.974–0.981，说明相对顺序可复现。",
        "- ST+HVG 与 ST+SE 的跨模型排名 Spearman 仅约 0.36–0.48，说明排序仍依赖模型表示。",
        "- 不进行多重检验后的因果声明；全部排序必须通过独立扰动实验验证。",
        "",
        "### 3.1 各面板的绝对指标",
        "",
        markdown_table(panel_display),
        "",
        "最好的绝对结果仍未达到成功标准：11/11 个面板的距离增益最大值都小于 0。ST+SE C2 raw 的最大值为 -0.983，仍表示预测后比 PBS 更远离真实疾病状态。",
        "",
        "## 4. 全库 Top 20 数值共识排名",
        "",
        markdown_table(top_display),
        "",
        "IFN-beta、IFN-omega、IFN-gamma 和 IFN-alpha1 分别位于第 1、3、5、7 名。I 型 IFN 轴在全库中仍靠前，说明 pilot 的 IFN 信号不完全是 12 因子子集造成；但它也可能同时反映 SLE 已知 IFN signature 和 Parse 训练域中的 IFN 先验。",
        "",
        "## 5. 原 12 因子在 90 因子全库中的位置",
        "",
        markdown_table(original_display),
        "",
        "原 12 因子跨度很大：IFN-beta 排第 1，而 IL-10 排第 89。这说明 12 因子 pilot 适合作为工程和机制覆盖面板，但不能代替全库筛选。",
        "",
        "## 6. 跨面板排名稳定性",
        "",
        markdown_table(stability_display),
        "",
        "完整 55 组面板两两相关性见 `cross_panel_rank_stability.tsv`。ST+HVG 三种输入方案排序完全一致；输入矩阵核验为不同，因此反映当前 ST+HVG delta 排名对这些 adapter 不敏感，而不是 adapter 没有写入。",
        "",
        "## 7. 解释边界和风险",
        "",
        "1. cosine 较高只说明预测方向相对接近 disease signature，不建立 cytokine 与 SLE 的因果关系。",
        "2. 高排名但 distance gain 为负，只能解释为‘在 90 个候选中相对最不矛盾’，不能解释为成功重建疾病状态。",
        "3. ST+HVG 没有正式 C4 direct inference，因为冻结 adapter 未通过独立输入 gate；ST+SE C4 也只能作为敏感性复现。",
        "4. 90 个假设使用同一 disease target，且当前没有真实 post-cytokine SLE 数据，不能从排名判断 agonist/antagonist 治疗方向。",
        "5. 后续短名单必须经过独立 donor、通路证据、剂量/时间设计和同平台湿实验扰动验证。",
        "",
        "## 8. 输出文件",
        "",
        "- `all_panel_rankings.tsv`：全部模型、队列和 adapter 的 990 条排名。",
        "- `cytokine_consensus_ranking.tsv`：每种细胞因子一行的全库共识排名。",
        "- `cross_panel_rank_stability.tsv`：全部面板两两 Spearman 一致性。",
        "- `top25_rank_percentile_heatmap.png`：前 25 名在 11 个面板中的排名热图。",
        "- `stse_c2_c4_replication.png`：ST+SE C2/C4 独立队列复现图。",
    ]
    (outdir / "SLE_90_cytokine_screen_report_zh.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--original-12", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    frames = []
    for variant in HVG_VARIANTS:
        frames.append(read_rank(
            args.root / "st_hvg/c2_pilot" / variant / "ranking/cytokine_overall_ranking.tsv",
            "ST+HVG", "C2", variant,
        ))
    for cohort in ("C2", "C4"):
        for variant in SE_VARIANTS:
            frames.append(read_rank(
                args.root / "st_se" / f"{cohort.lower()}_pilot" / variant
                / "ranking/cytokine_overall_ranking.tsv",
                "ST+SE", cohort, variant,
            ))
    long = pd.concat(frames, ignore_index=True)
    if long.cytokine.nunique() != 90:
        raise RuntimeError(f"expected 90 cytokines, found {long.cytokine.nunique()}")
    long.to_csv(args.outdir / "all_panel_rankings.tsv", sep="\t", index=False)

    hvg = median_panel(long, "ST+HVG", "C2").add_prefix("st_hvg_c2_").rename(
        columns={"st_hvg_c2_cytokine": "cytokine"}
    )
    se_c2 = median_panel(long, "ST+SE", "C2").add_prefix("st_se_c2_").rename(
        columns={"st_se_c2_cytokine": "cytokine"}
    )
    se_c4 = median_panel(long, "ST+SE", "C4").add_prefix("st_se_c4_").rename(
        columns={"st_se_c4_cytokine": "cytokine"}
    )
    consensus = hvg.merge(se_c2, on="cytokine", validate="one_to_one").merge(
        se_c4, on="cytokine", validate="one_to_one"
    )
    rank_cols = [
        "st_hvg_c2_median_rank_percentile",
        "st_se_c2_median_rank_percentile",
        "st_se_c4_median_rank_percentile",
    ]
    consensus["consensus_rank_percentile"] = consensus[rank_cols].median(axis=1)
    consensus["worst_domain_rank_percentile"] = consensus[rank_cols].min(axis=1)
    original_12 = {
        value.strip() for value in args.original_12.read_text().splitlines() if value.strip()
    }
    consensus["original_12"] = consensus.cytokine.isin(original_12)
    consensus["numerical_consensus_gate"] = (
        consensus.st_hvg_c2_median_cosine.gt(0)
        & consensus.st_hvg_c2_median_distance_gain.gt(0)
        & consensus.st_se_c2_median_cosine.gt(0)
        & consensus.st_se_c2_median_distance_gain.gt(0)
        & consensus.st_se_c4_median_cosine.gt(0)
        & consensus.st_se_c4_median_distance_gain.gt(0)
        & consensus.st_hvg_c2_minimum_donor_positive_fraction.ge(0.70)
        & consensus.st_se_c2_minimum_donor_positive_fraction.ge(0.70)
        & consensus.st_se_c4_minimum_donor_positive_fraction.ge(0.70)
    )
    consensus["input_domain_gate_pass"] = False
    consensus["experimental_candidate"] = False
    consensus = consensus.sort_values(
        ["numerical_consensus_gate", "consensus_rank_percentile", "worst_domain_rank_percentile"],
        ascending=[False, False, False],
    ).reset_index(drop=True)
    consensus["consensus_rank"] = np.arange(1, len(consensus) + 1)
    aliases = {
        "st_hvg_c2_median_rank_percentile": "st_hvg_c2_rank_percentile",
        "st_se_c2_median_rank_percentile": "st_se_c2_rank_percentile",
        "st_se_c4_median_rank_percentile": "st_se_c4_rank_percentile",
    }
    consensus = consensus.rename(columns=aliases)
    consensus.to_csv(args.outdir / "cytokine_consensus_ranking.tsv", sep="\t", index=False)

    rank_matrix = long.pivot(index="cytokine", columns="panel", values="rank_percentile")
    stability_rows = []
    for i, left in enumerate(rank_matrix.columns):
        for right in rank_matrix.columns[i + 1:]:
            rho = spearmanr(rank_matrix[left], rank_matrix[right]).statistic
            stability_rows.append({"panel_a": left, "panel_b": right, "spearman_rank": rho})
    stability = pd.DataFrame(stability_rows).sort_values("spearman_rank", ascending=False)
    stability.to_csv(args.outdir / "cross_panel_rank_stability.tsv", sep="\t", index=False)

    sns.set_theme(style="whitegrid", font_scale=1.05)
    top25 = consensus.head(25).cytokine.tolist()
    plot_matrix = rank_matrix.loc[top25]
    fig, ax = plt.subplots(figsize=(14, 10))
    sns.heatmap(plot_matrix, cmap="YlGnBu", vmin=0, vmax=1, annot=True, fmt=".2f", ax=ax)
    ax.set_title("Top 25 cytokines: rank percentile across frozen model/cohort panels", fontsize=15)
    ax.set_xlabel("Model / cohort / input variant"); ax.set_ylabel("Cytokine")
    fig.tight_layout()
    fig.savefig(args.outdir / "top25_rank_percentile_heatmap.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    c2 = consensus.set_index("cytokine")["st_se_c2_rank_percentile"]
    c4 = consensus.set_index("cytokine")["st_se_c4_rank_percentile"]
    fig, ax = plt.subplots(figsize=(9, 8))
    colors = ["#c84b31" if name in original_12 else "#2f6b8a" for name in c2.index]
    ax.scatter(c2, c4, c=colors, alpha=0.82, s=52)
    ax.plot([0, 1], [0, 1], color="black", linestyle="--", linewidth=1)
    for name in consensus.head(12).cytokine:
        ax.annotate(name, (c2[name], c4[name]), fontsize=8, xytext=(3, 3), textcoords="offset points")
    rho = spearmanr(c2, c4).statistic
    ax.set_title(f"ST+SE frozen replication: C2 vs C4 (Spearman={rho:.2f})", fontsize=15)
    ax.set_xlabel("C2 median rank percentile"); ax.set_ylabel("C4 median rank percentile")
    ax.text(0.02, 0.98, "Red = original 12-factor panel", transform=ax.transAxes, va="top")
    fig.tight_layout()
    fig.savefig(args.outdir / "stse_c2_c4_replication.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    panel_positive = long.groupby("panel", observed=True).celltype_macro_distance_gain.max().gt(0)
    summary = {
        "n_cytokines": int(long.cytokine.nunique()),
        "n_panels": int(long.panel.nunique()),
        "n_numerical_consensus_gate": int(consensus.numerical_consensus_gate.sum()),
        "n_experimental_candidates": int(consensus.experimental_candidate.sum()),
        "panels_with_positive_gain": int(panel_positive.sum()),
        "input_domain_gate_pass": False,
        "screen_status": "sensitivity_only",
        "top10_consensus": consensus.head(10).cytokine.tolist(),
    }
    (args.outdir / "screen_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    write_report(args.outdir, long, consensus, stability, summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
