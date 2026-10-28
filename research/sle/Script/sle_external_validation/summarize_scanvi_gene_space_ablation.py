#!/usr/bin/env python3
"""Summarize the frozen gene-space ablation and its stop/go decision."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


LABELS = {
    "observed_hvg1840": "Observed-HVG (1,840)",
    "balanced6000": "Balanced genes (6,000)",
    "full_overlap17521": "Full overlap (17,521)",
}


def args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    return parser.parse_args()


def fmt(value: float, digits: int = 3) -> str:
    return f"{value:.{digits}f}"


def main() -> None:
    cfg = args()
    root = cfg.root
    prep = json.loads((root / "data/PREPARATION_COMPLETE.json").read_text())
    gate_cfg = json.loads((root / "parse_internal_gate.json").read_text())
    final = json.loads((root / "FINAL_DECISION.json").read_text())
    internal = pd.read_csv(root / "parse_internal_gate.tsv", sep="\t")

    mapping_rows = []
    movement_rows = []
    for branch in internal["branch"]:
        mapping_dir = root / branch / "sle_mapping_shared_encoder"
        qc = pd.read_csv(mapping_dir / "mapping_qc.tsv", sep="\t")
        complete = json.loads((mapping_dir / "COMPLETE.json").read_text())
        qc.insert(0, "branch", branch)
        mapping_rows.append(qc)
        movement_rows.append({"branch": branch, **complete["latent_movement"]})
    mapping = pd.concat(mapping_rows, ignore_index=True)
    movement = pd.DataFrame(movement_rows)
    mapping.to_csv(root / "sle_mapping_combined_qc.tsv", sep="\t", index=False)
    movement.to_csv(root / "sle_mapping_latent_movement.tsv", sep="\t", index=False)

    baselines = gate_cfg["baseline_metrics"]
    metrics = list(baselines)
    normalized = internal.set_index("branch")[metrics].copy()
    for metric in metrics:
        normalized[metric] /= baselines[metric]
    normalized.to_csv(root / "parse_internal_metrics_relative_to_baseline.tsv", sep="\t")

    colors = {"observed_hvg1840": "#2B6F8A", "balanced6000": "#D8872C", "full_overlap17521": "#437A4E"}
    fig, axes = plt.subplots(2, 2, figsize=(15, 10), constrained_layout=True)
    x = np.arange(len(metrics))
    width = 0.24
    for i, branch in enumerate(internal["branch"]):
        axes[0, 0].bar(x + (i - 1) * width, normalized.loc[branch], width, label=LABELS[branch], color=colors[branch])
    axes[0, 0].axhline(0.9, color="#B23A3A", linestyle="--", linewidth=2, label="Frozen gate (90% baseline)")
    axes[0, 0].set_xticks(x, ["Top-5", "MRR", "Geometry", "Effect norm", "Cell-type F1"], rotation=18)
    axes[0, 0].set_ylabel("Ratio to historical 2,000-HVG baseline")
    axes[0, 0].set_title("A. Parse held-out perturbation retention")
    axes[0, 0].legend(fontsize=9)

    c4 = mapping[mapping.cohort_group.eq("C4_frozen")]
    plot_specs = [
        (axes[0, 1], "domain_auroc", "Domain AUROC (lower is better)", 0.85),
        (axes[1, 0], "label_transfer_macro_f1", "Cell-type label transfer F1 (higher is better)", 0.80),
        (axes[1, 1], "median_centroid_distance", "Median cell-type centroid distance (lower is better)", None),
    ]
    positions = np.arange(len(internal))
    for ax, metric, title, threshold in plot_specs:
        before = c4[c4.stage.eq("before")].set_index("branch").loc[internal.branch, metric]
        after = c4[c4.stage.eq("after")].set_index("branch").loc[internal.branch, metric]
        ax.plot(positions, before, "o--", color="#808080", linewidth=2, markersize=7, label="Before adapter")
        ax.plot(positions, after, "o-", color="#B23A3A", linewidth=2.5, markersize=8, label="After adapter")
        if threshold is not None:
            ax.axhline(threshold, color="#333333", linestyle=":", linewidth=1.8, label=f"Gate {threshold:g}")
        ax.set_xticks(positions, ["1,840", "6,000", "17,521"])
        ax.set_xlabel("Gene space")
        ax.set_title(title)
        ax.legend(fontsize=9)
    fig.suptitle("Gene-space ablation: internal retention passes, frozen C4 mapping fails", fontsize=17, weight="bold")
    fig.savefig(root / "gene_space_ablation_gate_summary.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    skipped = {
        "status": "skipped_by_pre_registered_gate",
        "reason": "No gene-space branch passed frozen C4 SLE mapping gates.",
        "eligible_branches": final["state_retraining_eligible_branches"],
        "state_retraining_executed": False,
        "cytokine_90_prediction_executed": False,
        "required_to_resume": "A mapping contract must pass Parse retention and frozen C4 validation without using disease labels for selection.",
    }
    (root / "STATE_90_CYTOKINE_SKIPPED.json").write_text(json.dumps(skipped, ensure_ascii=False, indent=2) + "\n")

    internal_rows = []
    for row in internal.itertuples(index=False):
        internal_rows.append(
            f"| {LABELS[row.branch]} | {fmt(row.top5_accuracy)} | {fmt(row.mrr)} | "
            f"{fmt(row.geometry_spearman)} | {fmt(row.effect_norm_spearman)} | "
            f"{fmt(row.cell_type_macro_f1)} | {'通过' if row.internal_gate_pass else '未通过'} |"
        )
    c4_rows = []
    for branch in internal.branch:
        subset = c4[c4.branch.eq(branch)].set_index("stage")
        move = movement[movement.branch.eq(branch)].iloc[0]
        c4_rows.append(
            f"| {LABELS[branch]} | {fmt(move.median_latent_l2_movement)} | "
            f"{fmt(subset.loc['before', 'domain_auroc'], 4)} -> {fmt(subset.loc['after', 'domain_auroc'], 4)} | "
            f"{fmt(subset.loc['before', 'cross_domain_knn'], 5)} -> {fmt(subset.loc['after', 'cross_domain_knn'], 5)} | "
            f"{fmt(subset.loc['before', 'label_transfer_macro_f1'])} -> {fmt(subset.loc['after', 'label_transfer_macro_f1'])} | "
            f"{fmt(subset.loc['before', 'median_centroid_distance'])} -> {fmt(subset.loc['after', 'median_centroid_distance'])} | 未通过 |"
        )

    report = f"""# scANVI gene-space 消融与 SLE 冻结验证报告

生成日期：2026-09-24

## 1. 结论

三种 gene space 均通过 Parse-PBMC held-out donor 的内部扰动保留 gate，但均未通过 SLE C4 冻结映射 gate。因此流程按预注册规则停在第 6 步，**没有重训 State，也没有生成新的 90 cytokine 排名**。扩大到 17,521 genes 可提升 Parse 内部 cytokine 检索，但不能消除 Parse/SLE 域分离。

![gate summary](gene_space_ablation_gate_summary.png)

## 2. 数据与无泄漏合同

- Parse：{prep['parse_cells']:,} cells；六类共同 cell type；三种 gene space 使用同一细胞集合。
- SLE：{prep['sle_cells']:,} cells。
- balanced-6k gene selection 只使用 Parse training-donor PBS ({prep['parse_balanced_gene_fit_cells']:,} cells) 与 SLE C1-C3 Healthy ({prep['sle_balanced_gene_fit_cells']:,} cells)。
- C4 未参与 gene selection、adapter fit 或参数选择；Managed/Flare 等 disease cells 未参与适配。
- gene spaces：observed-HVG 1,840；balanced genes 6,000；full overlap 17,521。
- latent dimension：128；scVI 100 epochs；scANVI 30 epochs。
- SLE adapter：只用 C1-C3 Healthy，15 epochs，lr=1e-4；冻结 expression、decoder first layer、classifier 与 dropout，只开放受限 BN adaptation。

## 3. Parse 内部扰动保留

gate：五项指标均需达到历史 2,000-HVG scANVI-128 独立 Parse donor baseline 的 90%。

| Gene space | Top-5 | MRR | response geometry Spearman | effect-norm Spearman | cell-type macro-F1 | Gate |
|---|---:|---:|---:|---:|---:|---|
{chr(10).join(internal_rows)}

解释：Top-5/MRR 随 gene 数增加而提高，说明更多基因帮助区分 cytokine；但 response geometry 与 effect-norm 的排序一致性略降，说明额外基因并非只增加有效扰动信号。

## 4. SLE C4 冻结验证

![C4 mapping UMAP by domain](sle_c4_mapping_umap_by_domain.png)

![C4 mapping UMAP by cell type](sle_c4_mapping_umap_by_celltype.png)

UMAP 固定抽样合同：每个 gene space 使用 Parse PBS 与 C4 Healthy 各 6 个 cell types × 最多 1,000 cells，即每域最多 6,000 cells；before/after 使用完全相同的细胞。每个 gene space 将 Parse、before 和 after 联合拟合一次 UMAP，因此同一行左右坐标可直接比较；不同 gene space 的 UMAP 分别拟合，不能比较其轴位置。

| Gene space | latent 中位位移 | domain AUROC | cross-domain KNN | label-transfer F1 | centroid distance | Gate |
|---|---:|---:|---:|---:|---:|---|
{chr(10).join(c4_rows)}

判定依据：domain AUROC <=0.85 且至少改善 0.05；cross-domain KNN >=0.01 且改善；label-transfer F1 >=0.80；cell-type purity >=0.85；centroid distance 改善；adapter 必须产生非零 latent 位移。

三分支均满足“adapter 确实改变 latent”和 cell-type purity，但域 AUROC 仍约为 1、跨域邻居接近 0、label transfer 未达 0.80，且 centroid distance 变差。由此可见：gene-space 缺失不是主要瓶颈，当前共享 BN adapter 无法把 SLE Healthy 映射到 Parse reference，同时保持可接受的 cell identity transfer。

## 5. 流程状态

1. 1,840 observed-HVG：完成。
2. 6,000 balanced-gene：完成。
3. 17,521 full-overlap：完成。
4. Parse 内部扰动保留比较：完成，三者均通过。
5. 仅映射内部 gate 通过分支：完成，三者均被映射。
6. C4 冻结验证：完成，三者均未通过。
7. State 重训与 90 cytokine：按 gate 停止，未执行。

## 6. 文件与可追溯性

- 总入口：`/data/zyfeng/State/Script/sle_external_validation/run_scanvi_gene_space_ablation.sh`
- 数据准备：`prepare_scanvi_gene_space_ablation.py`
- Parse gate：`decide_scanvi_gene_space_internal_gate.py`
- C4 mapping：`map_scanvi_gene_space_frozen_c4.py`
- 内部指标：`parse_internal_gate.tsv/json`
- 映射指标：`sle_mapping_combined_qc.tsv`
- 最终决策：`FINAL_DECISION.json`
- 第 7 步停止记录：`STATE_90_CYTOKINE_SKIPPED.json`

## 7. 旧结果说明

各分支原有 `sle_mapping/` 使用“单一 query batch + 冻结 encoder BN”，其 before/after latent 完全相同，是无效技术分支，不用于结论。当前报告只使用 `sle_mapping_shared_encoder/`，该合同在所有分支均产生真实 latent 位移。
"""
    (root / "scanvi_gene_space_ablation_report_zh.md").write_text(report)


if __name__ == "__main__":
    main()
