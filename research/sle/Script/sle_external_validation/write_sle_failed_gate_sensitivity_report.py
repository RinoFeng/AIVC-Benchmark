#!/usr/bin/env python3
"""Write the Chinese audit report for failed-gate SLE sensitivity predictions."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


LABELS = {
    "unanchored": "未校正",
    "mean_shift": "全量均值平移",
    "detection_aware": "检测率感知缩放",
    "conservative_hurdle": "保守 hurdle（只 thinning）",
    "hurdle_quantile": "hurdle + 正值分位数映射",
}


def pct(value: float) -> str:
    return f"{100 * value:.2f}%"


def value(frame: pd.DataFrame, column: str) -> float:
    return float(frame[column].max())


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scenario-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--canonical-log", type=Path, required=True)
    args = parser.parse_args()

    sensitivity = args.scenario_root / "failed_gate_sensitivity"
    comparison = sensitivity / "comparison"
    summary = read_tsv(comparison / "treatment_summary.tsv")
    ranks = read_tsv(comparison / "pairwise_cytokine_rank_stability.tsv")
    raw = read_tsv(comparison / "pairwise_raw_prediction_delta_summary.tsv")
    consensus = read_tsv(comparison / "cross_treatment_top3_cytokine_consensus.tsv")

    mean_input = read_tsv(sensitivity / "mean_shift" / "state_input_application_audit.tsv")
    mean_inverse = read_tsv(sensitivity / "mean_shift" / "predictions" / "inverse_transform_audit.tsv")
    detection_input = read_tsv(sensitivity / "detection_aware" / "state_input_application_audit.tsv")
    detection_inverse = read_tsv(sensitivity / "detection_aware" / "predictions" / "inverse_transform_audit.tsv")
    hurdle_input = read_tsv(sensitivity / "conservative_hurdle" / "state_input_application_audit.tsv")
    hurdle_ref = read_tsv(sensitivity / "conservative_hurdle" / "reference_application_audit.tsv")
    quantile_input = read_tsv(sensitivity / "hurdle_quantile" / "state_input_application_audit.tsv")
    quantile_ref = read_tsv(sensitivity / "hurdle_quantile" / "reference_application_audit.tsv")

    mode = summary.set_index("mode")
    robust = consensus[consensus["n_treatments_top3"] == 5].copy()
    robust_lines = [
        f"- `{row.cell_type}`：`{row.cytokine}`，五种处理均进入 Top-3，中位名次 {row.median_rank:.1f}。"
        for row in robust.itertuples()
    ]

    result_rows = []
    for key in LABELS:
        row = mode.loc[key]
        result_rows.append(
            f"| {LABELS[key]} | {row.evaluation_coordinate} | "
            f"{row.cosine_disease_delta_median:.3f} | {row.spearman_disease_delta_median:.3f} | "
            f"{row.signed_recovery_at_100_median:.3f} | {row.pred_delta_norm_median:.3f} | "
            f"{'通过' if bool(row.positive_control_passed) else '未通过'} |"
        )

    report = f"""# ST+HVG SLE failed-gate 强制预测敏感性分析

日期：2026-09-01  
场景：Cohort 2，managed vs healthy  
状态：**仅限失败门控后的工程敏感性分析，不属于通过验证的外部预测。**

## 1. 为什么仍然执行预测

五种 domain treatment 均未通过预先定义的独立 donor gate。由于 State pseudobulk 推理速度较快，本轮在不修改正式安全门控的前提下，使用独立目录强制执行全部方案，用于回答：

1. 模型输出是否对处理方法高度敏感。
2. 是否存在跨处理仍然稳定的细胞因子排序。
3. 哪些看似改善的结果可能由截断、稀疏化或非线性映射人为产生。

明确禁止把本报告中的任一方案称为“已验证 SLE 虚拟干预结果”。

## 2. 执行范围与可复现性

执行了五种处理：

```text
unanchored
mean_shift
detection_aware
conservative_hurdle
hurdle_quantile
```

每种处理均预测 120 个 healthy donor × cell-type context、PBS 加 12 个细胞因子，共 1560 个 pseudobulk 输出；疾病方向评估排除 PBS 后得到 1440 行，五种处理合计 7200 行。

执行命令：

```bash
ACKNOWLEDGE_FAILED_GATE_RISK=1 \
STATE_PREDICT_NUM_WORKERS=0 \
bash /data/zyfeng/State/Script/sle_external_validation/run_sle_state_hvg_failed_gate_sensitivity.sh
```

完整日志：`{args.canonical_log}`

## 3. 结果总览

| 处理 | 评估坐标 | Disease-delta cosine 中位数 | Spearman 中位数 | Signed recovery@100 中位数 | 预测 delta norm 中位数 | IFN 阳性对照 |
|---|---|---:|---:|---:|---:|---|
{chr(10).join(result_rows)}

关键解释：

- `conservative_hurdle` 和 `hurdle_quantile` 的 disease cosine 约为 0.20，高于未校正方案，但它们在 **映射后的 Parse-like 坐标** 中与同样映射过的疾病参考比较。
- 其余三种方案在原始 SLE 坐标中比较。因此上表不是共同坐标排行榜，不能据数值高低判定 hurdle 方法更准确。
- 五种处理均通过 IFN 排序阳性对照，说明模型输出保留了部分已知 SLE/IFN 方向信号；该结果只支持“存在探索性机制信号”，不支持完整状态预测可靠。

## 4. 每种处理的具体风险

### 4.1 未校正

- 既有 gate：healthy SLE 与 Parse PBS 的中位 Pearson 约 0.336，norm ratio 约 2.09，6/6 cell-type strata 均失败。
- 本轮 disease cosine 中位数仅 `{mode.loc['unanchored', 'cosine_disease_delta_median']:.3f}`。
- 风险：模型接收严重超出训练控制域的输入，绝对预测状态和距离均不可信。
- 允许用途：OOD 失败参考；观察某些排序是否意外保留。

### 4.2 全量均值平移

- 映射健康输入时最大值截断比例：`{pct(value(mean_input, 'fraction_values_clipped'))}`。
- 预测逆变换回 SLE 坐标时最大截断比例：`{pct(value(mean_inverse, 'fraction_values_clipped'))}`。
- 虽然拟合后控制均值 Pearson 接近 1，但这是由显式均值对齐构造出来的，不是独立预测能力。
- 风险：大量负值或越界值被裁为 0/14，可人为制造差异表达、改变 delta 方向并擦除真实 SLE 特征。
- 结论：五种方案中风险最高之一，不应据其数值作生物结论。

### 4.3 检测率感知缩放

- 输入和逆变换最大截断比例分别为 `{pct(value(detection_input, 'fraction_values_clipped'))}` 和 `{pct(value(detection_inverse, 'fraction_values_clipped'))}`。
- 优点：没有边界截断，保留了单调结构。
- 既有 gate：校正后 Pearson 仍约 0.319，norm ratio 仍约 2.02，仅少数基因被调整。
- 与未校正模型输出的 raw delta cosine 中位数为 `{raw.set_index(['mode_left','mode_right']).loc[('unanchored','detection_aware'), 'median_cosine_raw_delta']:.3f}`。
- 风险：结果近似未校正并不代表稳健，而更可能说明校正幅度不足，残余 OOD 仍占主导。

### 4.4 保守 hurdle

- 健康输入最大正值 thinning 比例：`{pct(value(hurdle_input, 'fraction_positive_values_thinned'))}`。
- 疾病参考最大正值 thinning 比例：`{pct(value(hurdle_ref, 'fraction_positive_values_thinned'))}`。
- 优点：不把原始 0 插补为正值，避免凭空制造表达。
- 风险：接近一半正值在最受影响分层中被不可逆置零，没有可信逆变换；疾病方向只能在同样映射后的坐标中解释。

### 4.5 Hurdle + 正值单调分位数映射

- 输入/参考最大 thinning 比例分别为 `{pct(value(quantile_input, 'fraction_positive_values_thinned'))}` / `{pct(value(quantile_ref, 'fraction_positive_values_thinned'))}`。
- 输入/参考最大分位数饱和比例分别为 `{pct(value(quantile_input, 'saturation_fraction'))}` / `{pct(value(quantile_ref, 'saturation_fraction'))}`。
- 既有 stress test：映射恢复测试通过，但 frozen State 模型 stress 未通过。
- 风险：在大规模信息删除后又对部分正值做非线性重排；虽然边缘分布更像 Parse，donor 几何和模型 delta 可被改变。

## 5. 跨处理稳定性

### 5.1 原始模型 delta 不稳定

- 未校正 vs detection-aware 的 raw delta cosine 中位数为 `{raw.set_index(['mode_left','mode_right']).loc[('unanchored','detection_aware'), 'median_cosine_raw_delta']:.3f}`，二者几乎相同。
- conservative hurdle vs hurdle+quantile 为 `{raw.set_index(['mode_left','mode_right']).loc[('conservative_hurdle','hurdle_quantile'), 'median_cosine_raw_delta']:.3f}`，说明同一 hurdle 家族内部较稳定。
- 跨处理家族多数仅为 0.07–0.53，说明完整基因 delta 向量强烈依赖预处理假设。

因此，当前不能声称模型已经可靠恢复 SLE 外部样本的完整扰动表达签名。

### 5.2 细胞因子排序相对稳定

- 五种处理两两之间的 cytokine rank Spearman 范围为 `{ranks['spearman_cytokine_rank'].min():.3f}`–`{ranks['spearman_cytokine_rank'].max():.3f}`。
- 排序稳定性明显高于完整 delta 向量稳定性，说明模型更可能支持粗粒度候选排序，而不是精确表达恢复。

五种处理均进入 Top-3 的信号：

{chr(10).join(robust_lines)}

这些信号主要属于 I 型 IFN，符合 SLE 的已知干扰素轴，但仍可能同时受到疾病参考本身 IFN signature 很强、模型训练扰动库结构以及处理方法的共同影响。

## 6. 当前可用结论

### 可以说

- 强制预测验证了结果对 domain treatment 明显敏感。
- 五种方案均重复恢复 I 型 IFN 相关候选的前列排序，适合作为后续湿实验优先级假设。
- 现阶段模型更接近“机制方向和候选排序工具”，尚不是可信的个体化完整细胞状态生成器。

### 不可以说

- 不可称任一处理通过了外部验证。
- 不可跨 SLE-original 与 Parse-like 坐标比较绝对 disease cosine 高低。
- 不可把均值平移后的高控制 Pearson 当作预测准确率。
- 不可把 hurdle 方案较高的 disease score 当作完整表达恢复证据。
- 不可依据当前结果直接做药物靶点或临床决策。

## 7. 后续分析

`delta-signature transfer` 已单独登记为后续低基线依赖分析：

`/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm/DELTA_SIGNATURE_TRANSFER_FUTURE_ANALYSIS_20260901_zh.md`

其目标是先在 Parse-PBMC 内得到真实/预测的 cytokine-minus-PBS delta，再与 SLE disease-minus-healthy delta 比较。该路线可弱化绝对基线不兼容，但只能解释为跨数据集机制方向迁移，不能替代患者细胞状态生成验证。

## 8. 关键产物

- 汇总：`{comparison / 'treatment_summary.tsv'}`
- 风险登记：`{comparison / 'treatment_risk_register.tsv'}`
- 排序稳定性：`{comparison / 'pairwise_cytokine_rank_stability.tsv'}`
- 原始 delta 稳定性：`{comparison / 'pairwise_raw_prediction_delta_summary.tsv'}`
- 五方案 Top-3 共识：`{comparison / 'cross_treatment_top3_cytokine_consensus.tsv'}`
- 全量评分：`{comparison / 'all_treatment_disease_direction_scores.tsv'}`
"""
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(report)
    print(json.dumps({
        "output": str(args.output),
        "n_treatments": len(summary),
        "n_all_treatment_top3_signals": len(robust),
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
