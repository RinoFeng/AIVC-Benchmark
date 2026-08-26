# AIVC 项目汇报：ziyao 部分修订大纲

## 总页数控制

- 建议全稿采用紧凑配置：背景 2 页 + 课题设计 4 页 + 何进结果方法 4 页 + ziyao 10 页 = 20 页。
- ziyao 部分为 10 页：Parse-PBMC 结果 8 页，结论/不足/计划合并 1 页，研发应用 1 页。
- 建议 ziyao 讲述 11-13 分钟，全场控制在 30 分钟内。
- 本版包含比较对象示意页、含 Stack 的 12 指标雷达图、baseline 阴影柱状图、held-out context 四层折线矩阵，以及“结论 + 不足 + 未来计划”三栏收束页。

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
| R1 | 比较对象说明 | 两个流程示意图 | 解释 Context/Perturbation mean 的真实公式，以及 ST+HVG 与 ST+SE 的输入表示、输出空间和成本差异。 | 1.2 min |
| R2 | 公平主比较总体版图 | donor/celltype 12 指标雷达图 | Stack 展示已有 8 项，4 个 PCA 分布指标留空；雷达是任务内相对分，不是准确率。 | 1.2 min |
| R3 | 新 donor 结果 | baseline 阴影 + held-out 点柱状图 | ST+SE / ST+HVG 跨 donor 较稳；可做候选排序，不能输出精确 biomarker。 | 1.2 min |
| R4 | 新 cell type 结果 | baseline 阴影 + held-out 点柱状图 | PDS/总体方向尚可，但 Signed@100 低且简单 baseline 很强，说明条件特异机制未学稳。 | 1.2 min |
| R5 | Held-out context 四层差异 | donor/celltype × 四层指标折线矩阵 | 单独展示每个 donor/cell type 的 PDS、Pearson Δ、Signed@100 与 Energy；baseline 用灰带和粗虚线突出，Stack Energy 保持 N/A。 | 1.2 min |
| R6 | DEG 证据边界 | N_real ECDF + donor/celltype Top-K 曲线 | Top100 是强效应核心，Top500/Nreal 是广义恢复；显著 DE 数不是越多越好。 | 1.3 min |
| R7 | 异质性与 cytokine 强度 | donor/celltype cytokine strength 原图 | 强响应通常更容易恢复；弱响应与新 cell type 风险更大。 | 1.0 min |
| R8 | 不同 cytokine 的可预测性 | cytokine 因素散点图 | Pearson 层多数超过 baseline，但 celltype Signed@100 仅 1%；样本量不是主要解释因素。 | 1.2 min |
| R9 | 阶段总结与下一步 | 当前结论 / 主要不足 / 未来计划三栏 | ST+SE 当前整体最好；同时明确数据、口径、资源和验证缺口，并给出剂量、时间、few-shot、Tahoe 与外部验证路线。 | 1.8 min |
| P1 | 研发应用 | IBD anti-TNF 四步闭环 | 治疗前患者 + 干预 → 预测治疗后 → 患者级验证；同时评价药效、细胞选择性和安全。 | 1.3 min |

## 面向药企早研的统一表述

- 当前可支持：候选干预粗筛、相对排序、总体响应方向和跨条件失败风险识别。
- 当前可生成假设：受影响基因集合、潜在通路和细胞选择性，需要独立实验确认。
- 当前不能支持：精确 biomarker panel、毒性/安全窗、剂量时间依赖、患者 responder 和临床疗效结论。
- Common 2000HVG 回答“同一张试卷谁更强”；native-space 回答“各自原生流程能力上限”，两者不能混排。
- Stack matched-sampled 属于特殊 protocol，只作为补充证据，不与 standard full-prediction 简单等价。

## 结果页核心数字

- Donor common-HVG：ST+SE PDS 0.79，Pearson delta 0.35，Signed recovery@100 0.155，Recovery@N_real 0.482。
- Celltype common-HVG：ST+SE PDS 0.95，Pearson delta 0.41，但 Signed recovery@100 仅 0.053；简单 perturbation mean 在 DEG 层仍有竞争力。
- Context 稳健性：ST+SE Pearson delta 在 donor 间为 0.285-0.386（范围约 0.10），在 celltype 间为 0.305-0.603（范围约 0.30）；celltype PDS 仍高，但四个 context 中 Perturbation mean 的 Signed@100 均高于 ST+SE，且 pDC 的 ST+SE Energy 上升到 1.65。
- Cytokine 层：ST+SE 的 Pearson delta 在 donor/celltype 分别对 73%/97% cytokine 超过较强 baseline；Signed@100 对应为 98%/1%。
- 训练/测试细胞数与 Pearson 增益相关性弱；donor 中真实 DEG 数与 Pearson 增益 rho=0.44，而 celltype 中仅 0.02。
- N_real 中位数：donor 658，celltype 497。因此 Top100 适合严格核心，Top500/N_real 适合广义恢复。
- CellFlow donor 预测显著 DE 接近整个 HVG2000，说明显著性 recall 可能由过度检出驱动，不能单独解读为机制恢复。
