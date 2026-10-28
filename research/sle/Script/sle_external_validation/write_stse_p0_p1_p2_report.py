#!/usr/bin/env python3
"""Write the reproducible Chinese report for the ST+SE P0/P1/P2 screen."""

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
    "raw": "P0 原始 latent",
    "dataset_only": "P0 仅换 dataset code",
    "diagonal": "P1 对角位置-尺度",
    "residual_mlp": "P2 近恒等残差",
}
PLOT_LABELS = {
    "raw": "P0 raw",
    "dataset_only": "P0 dataset-only",
    "diagonal": "P1 diagonal",
    "residual_mlp": "P2 residual",
}


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def fmt(value: float, digits: int = 3) -> str:
    return f"{value:.{digits}f}"


def markdown_table(frame: pd.DataFrame) -> str:
    clean = frame.fillna("").astype(str).map(lambda value: value.replace("|", "\\|"))
    header = "| " + " | ".join(clean.columns) + " |"
    divider = "| " + " | ".join("---" for _ in clean.columns) + " |"
    rows = ["| " + " | ".join(row) + " |" for row in clean.to_numpy()]
    return "\n".join([header, divider, *rows])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    stse = args.root / "st_se"
    c2 = pd.read_csv(stse / "summary_c2/all_variant_cytokine_rankings.tsv", sep="\t")
    c4 = pd.read_csv(stse / "summary_c4/all_variant_cytokine_rankings.tsv", sep="\t")
    c2_gate = pd.DataFrame([
        {"variant": variant, **read_json(stse / f"c2_advanced_latent_adapter_fit/{variant}/independent_validation_summary.json")}
        for variant in VARIANTS
    ])
    c4_gate = pd.read_csv(stse / "c4_external_gate/external_cohort_gate_summary.tsv", sep="\t")

    gate_table = []
    for cohort, frame in (("C2 独立 donor", c2_gate), ("C4 独立 cohort", c4_gate)):
        for _, row in frame.iterrows():
            gate_table.append({
                "验证集": cohort, "方案": LABELS[row.variant],
                "profile r": fmt(row.median_after_profile_pearson),
                "norm ratio": fmt(row.median_after_norm_ratio),
                "donor geometry": fmt(row.median_donor_distance_preservation),
                "domain AUC (2048/2058)": f"{row.domain_separability_auc:.3f}/{row.full2058_domain_separability_auc:.3f}",
                "cell-type F1": fmt(row.parse_to_sle_celltype_macro_f1),
                "通过": "是" if bool(row.gate_pass) else "否",
            })
    gate_table = pd.DataFrame(gate_table)

    rank_summary = []
    for cohort, frame in (("C2", c2), ("C4", c4)):
        for variant in VARIANTS:
            local = frame[frame.variant.eq(variant)].sort_values("rank")
            rank_summary.append({
                "cohort": cohort, "方案": LABELS[variant],
                "Top 4": ", ".join(local.head(4).cytokine),
                "max cosine": fmt(local.celltype_macro_median_cosine.max()),
                "best gain": fmt(local.celltype_macro_distance_gain.max()),
                "median effect ratio": fmt(local.median_effect_norm_ratio.median()),
                "严格候选数": int(local.experimental_candidate.astype(bool).sum()),
            })
    rank_summary = pd.DataFrame(rank_summary)

    stability = []
    for variant in VARIANTS:
        joined = c2[c2.variant.eq(variant)][["cytokine", "rank"]].merge(
            c4[c4.variant.eq(variant)][["cytokine", "rank"]], on="cytokine", suffixes=("_c2", "_c4")
        )
        stability.append({
            "比较": f"{LABELS[variant]}: C2 vs C4",
            "rank Spearman": float(spearmanr(joined.rank_c2, joined.rank_c4).statistic),
        })
    hvg = pd.read_csv(
        args.root / "st_hvg/c2_pilot/unanchored/ranking/cytokine_overall_ranking.tsv", sep="\t"
    )[["cytokine", "rank"]]
    se_raw = c2[c2.variant.eq("raw")][["cytokine", "rank"]]
    joined = hvg.merge(se_raw, on="cytokine", suffixes=("_hvg", "_se"))
    stability.append({
        "比较": "ST+HVG raw vs ST+SE raw (C2)",
        "rank Spearman": float(spearmanr(joined.rank_hvg, joined.rank_se).statistic),
    })
    stability = pd.DataFrame(stability)

    plot_frames = []
    for cohort, frame in (("C2", c2), ("C4", c4)):
        local = frame.copy()
        local["column"] = cohort + " | " + local.variant.map(PLOT_LABELS)
        plot_frames.append(local)
    plot = pd.concat(plot_frames, ignore_index=True)
    order = c2[c2.variant.eq("raw")].sort_values("rank").cytokine.tolist()
    columns = [f"{cohort} | {PLOT_LABELS[variant]}" for cohort in ("C2", "C4") for variant in VARIANTS]
    cosine = plot.pivot(index="cytokine", columns="column", values="celltype_macro_median_cosine").reindex(index=order, columns=columns)
    gain = plot.pivot(index="cytokine", columns="column", values="celltype_macro_distance_gain").reindex(index=order, columns=columns)
    sns.set_theme(style="white", font_scale=1.05)
    fig, axes = plt.subplots(1, 2, figsize=(19, 8), constrained_layout=True)
    sns.heatmap(cosine, cmap="vlag", center=0, annot=True, fmt=".2f", ax=axes[0], cbar_kws={"label": "cosine"})
    sns.heatmap(gain, cmap="rocket_r", annot=True, fmt=".1f", ax=axes[1], cbar_kws={"label": "distance gain"})
    axes[0].set_title("Alignment with managed-minus-healthy disease direction", fontsize=15)
    axes[1].set_title("Distance gain over healthy baseline (>0 required)", fontsize=15)
    for axis in axes:
        axis.set_xlabel(""); axis.set_ylabel("Cytokine" if axis is axes[0] else "")
        axis.tick_params(axis="x", labelrotation=35, labelsize=9)
    figure = stse / "ST_SE_P0_P1_P2_C2_C4_cytokine_diagnostics.png"
    fig.savefig(figure, dpi=220, bbox_inches="tight")
    plt.close(fig)

    stress_rows = []
    for method in ("diagonal", "residual_mlp"):
        input_summary = read_json(stse / f"parse_model_stress/{method}/model_stress_input_summary.json")
        model_summary = read_json(stse / f"parse_model_stress/{method}/comparison/model_stress_test_summary.json")
        stress_rows.append({
            "方案": LABELS[method],
            "biological latent 往返误差": f"{input_summary['median_relative_biological_recovery_error']:.2e}",
            "dataset code 往返误差": fmt(input_summary["median_relative_dataset_recovery_error"]),
            "delta Pearson": fmt(model_summary["median_predicted_delta_pearson"]),
            "delta cosine": fmt(model_summary["median_predicted_delta_cosine"]),
            "cytokine rank rho": fmt(model_summary["median_cytokine_rank_spearman"]),
            "模型压力测试": "通过" if model_summary["model_stress_test_pass"] else "失败",
        })
    stress = pd.DataFrame(stress_rows)
    stability_display = stability.copy()
    stability_display["rank Spearman"] = stability_display["rank Spearman"].map(lambda x: f"{x:.3f}")

    report = f"""# SLE 外部数据直接进入 ST+SE 的 P0/P1/P2 执行报告

生成日期：2026-09-02

## 1. 本轮问题与结论

本轮不是继续做 Parse-PBMC benchmark，而是测试：**Science SLE healthy PBMC 能否直接进入已训练的 ST+SE，并据此对 12 个 cytokine 做虚拟筛选。**

结论分成两层：

1. **相对排序有重复性。** C2 和完全冻结规则后的 C4 均把 IFN-beta、IFN-omega、IFN-alpha1、IFN-gamma 排在前列；C2/C4 排名相关为 {stability.iloc[:4]['rank Spearman'].min():.3f}–{stability.iloc[:4]['rank Spearman'].max():.3f}。
2. **绝对预测可信度没有过 gate。** 四种输入方案的 domain AUROC 均远高于 0.70；所有 cytokine 的 distance gain 都为负，预测 effect norm 通常是疾病 signature 的 2–5 倍。因此当前结果只能叫“模型先验驱动的探索性排序”，不能作为已验证的 SLE cytokine 因果或药效结论。

严格实验候选数：**0**。可以把 IFN 轴作为带阳性/阴性对照的小规模验证优先级，但不能据此直接确定激动或抑制方向。

## 2. P0/P1/P2 定义

| 优先级 | 输入方案 | 具体操作 | 要回答的问题 |
|---|---|---|---|
| P0-a | 原始 latent | SLE 经冻结 SE encoder 得到 2058 维 `X_state`，不校正直接进入 State | 完全不知道训练域先验时，模型原始外推会怎样 |
| P0-b | biological + Parse dataset code | 2048 维 biological latent 不变，仅替换最后 10 维 dataset embedding | 域差异是否主要来自 dataset code |
| P1 | 对角位置-尺度 adapter | 按 cell type 对 2048 维分别做均值平移和标准差缩放；强度仅由 healthy/PBS gate 选择 | 简单、可解释的 latent 对齐是否足够 |
| P2 | 近恒等 residual adapter | 64-PC 空间内训练小型残差 MLP，并用 identity/geometry 约束 | 轻量非线性对齐是否优于逐维缩放 |

所有 adapter 只使用 **C2 healthy + Parse PBS**，不读取 SLE managed/flare 标签。5 名 C2 pilot donor 完全留出；C4 不重新拟合。

## 3. 数据与执行合同

- 发现集：C2；pilot donors 为 `IGTB1542, IGTB1650, IGTB256, IGTB498, IGTB508`。
- 独立复现：C4；donors 为 `HC-006, HC-009, HC-011, HC-014, HC-019`。
- 细胞类型：CD14 Mono、CD16 Mono、CD4 Naive、CD4 Memory、B Naive、NK。
- 干预：12 cytokines + PBS；每个 donor × cell type 固定 64 个相同 healthy basal cells，并克隆到全部条件。
- 每个 cohort：30 contexts、24,960 virtual rows、390 pseudobulk groups。
- Frozen ST+SE：输入 2058 维 `X_state`，输出 18,308 protein-coding genes。
- 排名不用于 adapter 选参，避免用疾病标签泄漏。

## 4. 输入 Gate

Gate 要求：profile Pearson ≥0.80，norm ratio 在 [0.75, 1.25]，donor geometry ≥0.90，6/6 cell types 通过，cell-type F1 ≥0.80，并且 biological 与 full latent 的 domain AUROC 均 ≤0.70。

{markdown_table(gate_table)}

关键解释：

- P1 的 C2/C4 profile 分别达到 0.924/0.902，norm ratio 也合理，但 domain AUROC 仍为 0.911–1.000。**均值对齐成功不等于域差异消失。**
- P2 在 C2/C4 的 profile 只有 0.751/0.698，未达到 0.80。
- P0-b 与 P0-a 的 biological gate 完全相同，说明仅替换 dataset code 不能修复 2048 维 biological latent 的域差异。

## 5. Cytokine 预测结果

![C2/C4 cytokine diagnostics](ST_SE_P0_P1_P2_C2_C4_cytokine_diagnostics.png)

{markdown_table(rank_summary)}

四个指标的含义：

- `cosine`：预测 cytokine delta 与真实 managed-minus-healthy disease delta 的方向一致性；高于 0 只表示方向部分一致。
- `distance gain = 1 - ||pred_delta - disease_delta|| / ||disease_delta||`：必须高于 0，才表示预测状态比原 healthy 更接近 disease signature。
- `effect norm ratio`：预测扰动强度 / 真实 disease signature 强度；接近 1 才合理。
- donor consistency：不同 healthy donor 是否得到同方向结果，避免由单个 donor 驱动。

本轮虽然 IFN 排名靠前，但所有 best gain 仍为负，且 effect norm 偏大。因此它们只能作为“建议优先做实验核验的模型假设”，不是可靠的疾病模拟。

## 6. 排名复现与跨模型一致性

{markdown_table(stability_display)}

C2→C4 的高相关支持排序可重复；ST+HVG 与 ST+SE raw 的相关为 {stability.iloc[-1]['rank Spearman']:.3f}，说明两个模型有共同信号，但也不是完全一致。由于二者都来自 Parse 训练域，共识仍可能反映训练数据中的 cytokine 先验，而非 SLE 特异因果。

## 7. Parse 域模型压力测试

{markdown_table(stress)}

- P1 的 biological latent 往返几乎精确；P2 最大 biological 往返误差约 0.14%。
- 最后 10 维 dataset code 的中位相对误差为 56.1%，说明 dataset-code replacement 不是严格可逆的轻微改动。
- 尽管如此，frozen-State 的 cytokine delta Pearson/cosine 仍约 0.941，effect-size 排名 rho 约 0.990，因此 P1/P2 的主要模型响应排序未被数值实现破坏。
- 该压力测试通过只证明“实现稳定”，不能替代 SLE 外部输入 gate。

## 8. 分方案风险判断

| 方案 | 可保留的价值 | 主要风险 | 当前地位 |
|---|---|---|---|
| P0 raw | 最大程度保留患者 latent；C2/C4 排名稳定 | 强 OOD，domain AUROC 接近 1；effect 过强 | 首选 sensitivity reference，不作确认性结论 |
| P0 dataset-only | 检验 dataset code 的作用 | gain/effect 通常更差，dataset code 改动不可忽略 | 不推荐作为主输入 |
| P1 diagonal | profile/norm 最接近 Parse，解释性最好 | 仍高度可分，可能只对齐低阶矩而掩盖结构差异 | 可作为第二条 sensitivity branch |
| P2 residual | 几何保持好，可表达轻量非线性 | profile/norm 未过 gate，未改善绝对疾病距离 | 不优于 P1，不建议升级为主方案 |

## 9. 最终候选与下一步

严格候选为空。建议下一步不是继续调 adapter 直到“看起来通过”，而是：

1. 实验上以 IFN-beta、IFN-omega、IFN-alpha1、IFN-gamma 为高优先级假设，同时加入 BAFF/IL-21、无关 cytokine 和 PBS 对照。
2. 采用多个剂量和时间点，分别检验 agonism 与 inhibition；当前“更接近 disease”不能直接翻译成治疗方向。
3. 获取少量同平台 SLE healthy cytokine perturbation 数据，直接校准外部 response，而不是只校准 basal state。
4. 把 adapter 与候选规则保持冻结；新数据只做验证，不继续按 disease similarity 调参。

## 10. 关键文件

- Adapter 与独立 gate：`{stse / 'c2_advanced_latent_adapter_fit'}`
- C2 prediction/ranking：`{stse / 'c2_pilot'}`
- C4 frozen replication：`{stse / 'c4_pilot'}`
- C4 external gate：`{stse / 'c4_external_gate'}`
- Parse model stress：`{stse / 'parse_model_stress'}`
- 汇总图：`{figure}`
- 主执行日志：`{args.root / 'logs'}`
"""
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(report)
    print(args.output)


if __name__ == "__main__":
    main()
