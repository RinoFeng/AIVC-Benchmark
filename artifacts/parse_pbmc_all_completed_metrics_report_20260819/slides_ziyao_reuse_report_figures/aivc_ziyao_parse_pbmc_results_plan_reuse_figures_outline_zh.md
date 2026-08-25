# AIVC 项目汇报：ziyao 部分修订大纲

## 总页数控制

- 建议全稿采用下限配置：背景 2 页 + 课题设计 4 页 + 何进结果方法 4 页 + ziyao 8 页 = 18 页。
- ziyao 部分为 8 页：Parse-PBMC 结果与总结 6 页，计划 2 页。
- 建议 ziyao 讲述 9-11 分钟，全场控制在 30 分钟内。
- 本版不重绘报告数据图，直接复用阶段报告原始 PNG；PPT 只增加中文结论、研发解释和口径边界。

## 指标解释框架

按附件中的六层框架读取结果，而不是把所有指标压成一个总分：

1. Perturbation identity：是否识别出正确干预，核心为 PDS。
2. Global effect：总体变化方向、排序和强度是否正确，核心为 Pearson/Spearman delta、delta cosine、norm bias。
3. DEG recovery：是否找回关键响应基因且方向正确，核心为 Overlap/Signed@K、Recovery@N_real、PR-AUC。
4. Distribution recovery：是否恢复单细胞分布和变异结构，核心为 Energy、MMD、SWD、covariance。
5. Biological mechanism：通路与机制是否正确，当前尚未形成正式主结果。
6. Robustness / uncertainty：是否跨 donor/cell type 稳定，当前用 held-out 点、误差条和 worst-context 表达，正式 uncertainty 尚待补齐。

## 逐页排版与讲述

| 页 | 标题 | 复用原图 | 讲述重点 | 建议时长 |
|---:|---|---|---|---:|
| R1 | 公平主比较总体版图 | donor/celltype common-HVG 雷达图 | 模型能识别干预和总体方向，但 DEG、分布和稳健性不同步；雷达是相对分，不是准确率。 | 1.2 min |
| R2 | 新 donor 结果 | donor 带原始点柱状图 | ST+SE / ST+HVG 跨 donor 较稳；可做候选排序，不能输出精确 biomarker。 | 1.2 min |
| R3 | 新 cell type 结果 | celltype 带原始点柱状图 | PDS/总体方向尚可，但 Signed@100 低且简单 baseline 很强，说明条件特异机制未学稳。 | 1.2 min |
| R4 | DEG 证据边界 | N_real ECDF + donor/celltype Top-K 曲线 | Top100 是强效应核心，Top500/N_real 是广义恢复；显著 DE 数不是越多越好，需防过度检出。 | 1.3 min |
| R5 | 异质性与 cytokine 强度 | donor/celltype cytokine strength 原图 | 强响应通常更容易恢复；弱响应与新 cell type 风险更大，必须报告 held-out spread/worst-context。 | 1.0 min |
| R6 | 阶段总结 | 模型能力表 | 每个模型按能力层给出“优势、可用点、风险”；common 2000HVG 主比较，native-space 仅能力上限。 | 1.5 min |
| P1 | Benchmark 完善 | 无数据图，三栏路线图 | 补全转录组、Tahoe、独立验证；冻结 gene space/PCA/manifest；建立 Go/No-Go 阈值。 | 1.1 min |
| P2 | 研发应用 | IBD anti-TNF 四步闭环 | 治疗前患者 + 干预 → 预测治疗后 → 患者级验证；同时评价药效、细胞选择性和安全。 | 1.3 min |

## 面向药企早研的统一表述

- 当前可支持：候选干预粗筛、相对排序、总体响应方向和跨条件失败风险识别。
- 当前可生成假设：受影响基因集合、潜在通路和细胞选择性，需要独立实验确认。
- 当前不能支持：精确 biomarker panel、毒性/安全窗、剂量时间依赖、患者 responder 和临床疗效结论。
- Common 2000HVG 回答“同一张试卷谁更强”；native-space 回答“各自原生流程能力上限”，两者不能混排。
- Stack matched-sampled 属于特殊 protocol，只作为补充证据，不与 standard full-prediction 简单等价。

## 结果页核心数字

- Donor common-HVG：ST+SE PDS 0.79，Pearson delta 0.35，Signed recovery@100 0.155，Recovery@N_real 0.482。
- Celltype common-HVG：ST+SE PDS 0.95，Pearson delta 0.41，但 Signed recovery@100 仅 0.053；简单 perturbation mean 在 DEG 层仍有竞争力。
- N_real 中位数：donor 658，celltype 497。因此 Top100 适合严格核心，Top500/N_real 适合广义恢复。
- CellFlow donor 预测显著 DE 接近整个 HVG2000，说明显著性 recall 可能由过度检出驱动，不能单独解读为机制恢复。
