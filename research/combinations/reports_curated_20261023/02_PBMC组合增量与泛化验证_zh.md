# PBMC 组合预测后续验证：第二因子增量、标签敏感性与跨 donor 泛化

整理日期：2026-10-23。对应原报告：`pbmc_followup_20261022/report/PBMC组合增量与标签敏感性报告_zh.md`。

本报告承接[组合预测主结果](01_组合预测主结果与评测说明_zh.md)，不是新增数据集。前 3 步诊断已完成；后续多种子、留一 donor、编码对照共 **52/52 项训练、预测与评测完成**，总日志于 2026-10-22 18:27:02 记录 ALL COMPLETE。

## 1. 核心结论

**“预测 AB 总表达接近真实”与“预测 B 在 A 上增加了什么”是两个问题。** 三个组合都包含 IFN-β，仅恢复 IFN-β 主效应就可能取得较好的总响应指标，因此后续重点检查第二因子增量。

| 证据层次 | 当前结论 | 不应进一步推断什么 |
|---|---|---|
| 同背景 CODEX LOCO 条件均值 | 增量 RMSE 从零增量基线 0.0825 改善到 0.0778，约 5.7%；多种子方向一致 | 不是三个组合、所有 donor/类型都成功 |
| CODEX Gaussian 抽样 | 同一模型增量 RMSE 为 0.1091，明显较差 | 平均响应有效，不代表细胞分布生成有效 |
| CellFlow | 总响应可以较好，但第二因子增量仍未稳定超过忽略 B | 高 cosine 或超过加和不等于学会组合特异作用 |
| 标签检查 | 两模型能随组合标签改变输出，没有完全塌缩 | “输出不同”不等于“方向、幅度都对” |
| 留一 donor | 两模型在三个留出 donor 的 LOCO 增量平均收益均为负 | 同背景增量收益不能直接外推为新患者泛化能力 |

## 2. 数据、任务与测试顺序

数据仍为 Dong/CINEMA-OT PBMC：H1/H2/H3，Day 2/7，三个组合 IFNb+IL-6、IFNb+TNFa、IFNb+IFNg。训练库含 6 个单因子。它不是 Parse-PBMC。

| 步骤 | 输入与划分 | 实际测试内容 | 完成情况 |
|---|---|---|---|
| 1. 第二因子增量 | 复用 v2 singles / 三折 LOCO 冻结预测 | 比较总响应、B 增量、非加和交互；分开条件均值与抽样输出 | 完成 |
| 2. 分层定位 | 同一套预测，按组合、donor、day、cell type 分层 | 定位收益是否由少数类型或时间主导 | 完成 |
| 3. 标签敏感性 | 冻结 singles 模型；所有标签使用完全相同 control | 组合标签换了，预测是否有正确且足够大的改变；检查 AB/BA | 完成 |
| 4. 多种子/早期 checkpoint | seed=42/123/2026；2 模型×4 折×3 seeds | 检查训练随机性、早期选择和平均响应估计 | 24/24 项 |
| 5. 留一 donor | H1/H2/H3 依次留出；2 模型×4 折×3 donors | 同时检验组合泛化和新 donor 泛化 | 24/24 项 |
| 编码对照 known_type_day | CellFlow，已知 donor 条件下改用 type/day 编码，4 折 | 分离 donor 留出效应与条件编码变化效应 | 4/4 项 |

“4 折”是 singles 一次训练加三个 LOCO；不是四个生物学重复。固定 100k 与 selected100k 是同一次训练的不同 checkpoint 结果，也不重复计为独立训练。

### 2.1 前四步沿用的划分

采用 v2 PBMC 固定索引：singles 训练/验证只有对照和单因子，三个组合全部为测试；LOCO 完全排除一个目标组合，训练/验证可见其他两个组合的不同细胞。完整细胞数与验证抽样规则见[主报告第 3 节](01_组合预测主结果与评测说明_zh.md)。

全库 total10000/log1p；2,000 基因与 PCA100 仅由训练对照/单因子确定。前两步沿用每组最多 500 个预测细胞；标签检查统一最多 128 个 control。

四臂 C/A/B/AB 均至少 20 细胞为主分析：每档 99 个组合×context 中 63 个进入主分析，覆盖 B、CD4 T、CD8 T、Monocyte、NK。低支持组保留，不能把未进入主分析解读为模型预测为零。

### 2.2 留一 donor 的更严格规则

以留出 H1 为例：

```text
H2/H3 的训练对照及允许的处理组
  -> 选基因、拟合 PCA、训练模型
H2/H3 的独立验证细胞
  -> 选择 checkpoint
H1 的对照
  -> 只在最终推理时作为输入
H1 的单因子及组合真实处理细胞
  -> 只用于评测，不用于拟合、调参或构建可部署基线
```

singles 仍不允许任何组合响应训练；LOCO 目标组合在训练 donor 中也排除。因此测试不是简单地“换一个 donor 再预测训练过的同一组合”。

跨 donor 的可部署基线使用 **训练 donor 中同 day/type 的真实单因子 delta，先逐 donor 计算，再对 donor 等权平均**。不能使用留出 donor 的真实单因子响应给基线加信息。评测真实增量仍需留出 donor 的真实 A 和 AB，这是评价真值，不是预测输入。

每个留 donor 折重新选择特征/PCA；应比较同折相对基线的配对收益，不把不同折的原始 RMSE 直接解释成统一尺度的“患者难度”。缺匹配臂时基线记 NaN，模型预测保留但不进入配对收益主表。已记录的缺支持案例包括 H3 / Day7 / Monocyte / IFNb+TNFa。

CellFlow 该实验使用 type/day 条件编码，避免给新 donor 使用从未训练的 one-hot 维度。另做已知 donor 的同编码对照，不能把全部性能变化归因于 donor 生物学差异。

## 3. 三层效应：总响应、增量与交互

令 A=IFN-β，B=IL-6、TNF-α 或 IFN-γ，C 为对应背景对照。均值均在固定 log 表达空间计算。

| 层次 | 真实量 | 预测量 | 核心问题 |
|---|---|---|---|
| 总响应 Δ | μAB−μC | mean(pred_AB)−μC | 组合整体造成的改变是否准确 |
| 第二因子增量 J | μAB−μA | mean(pred_AB)−mean(pred_A) | 在 IFN-β 之上，加入 B 后发生了什么 |
| 内在交互 I | μAB−μA−μB+μC | mean(pred_AB)−mean(pred_A)−mean(pred_B)+mean(input_C) | 是否恢复了不能由两个单因子直接相加解释的部分 |

这三项不应合成一个不透明总分。总响应可以由强主效应驱动；增量可以非零但仍是简单加和；交互残差可能因单因子误差相互抵消而看似准确。

### 3.1 本报告新增指标字典

| 字段 | 公式/计算思路 | 如何判断 | 边界与关联 |
|---|---|---|---|
| response_rmse | RMSE(Δ̂,Δ) | 低好 | 即主报告 delta_rmse 的总响应口径 |
| response_gain_vs_IFNb / additive | 基线总响应误差−模型总响应误差 | 正值好 | 与 response_rmse 不独立 |
| increment_rmse | RMSE(Ĵ,J) | 低好 | 同时包含预测 AB 与预测 A 的误差 |
| increment_cosine | cosine(Ĵ,J) | 高好 | 不检验幅度，真实 J 很弱时不稳 |
| zero_increment_rmse | RMSE(0,J) | 忽略第二因子时的误差参照 | 同支持集下，等于搬用真实 IFN-β-only 的总响应误差 |
| gain_vs_ignore_B / increment_gain | zero_increment_rmse−increment_rmse | 正值才表示学到了比“B 不产生额外变化”更好的增量 | 后者是后续汇总表中的字段名；零增量是诊断基准，不是一套额外训练的模型 |
| 加和增量基线 | 用真实 δB=μB−μC 预测 J | 检查是否超越直接增加 B 的单独效应 | 主背景可用训练单因子；留 donor 时只能用训练 donor 单因子构建可部署版本 |
| interaction_gain | RMSE(0,I)−RMSE(I_hat,I) | 正值好 | 主报告 gain_vs_zero_interaction；不能代替总响应/增量 |

方向和幅度都应看；CODEX 的 conditional_mean 为解码器期望表达，sampled 包含额外 Gaussian 抽样。CellFlow 的 sampled 是不同 source control 经 transport 的输出，不是同一种 Gaussian decoder 噪声。

主报告中的 signed effect recovery、分布距离、DE 指标定义仍适用，但本报告不新增 DE 生物学结论；PCA 重建问题尚未解决。

## 4. 条件均值与抽样输出为什么给出不同结论

| 模型 | 任务 | 输出口径 | 增量 RMSE | 零增量 RMSE | 增量收益 | 内在交互收益 |
|---|---|---|---:|---:|---:|---:|
| CODEX | LOCO | 条件均值 | 0.0778 | 0.0825 | +0.0047 | +0.0349 |
| CODEX | LOCO | Gaussian 抽样 | 0.1091 | 0.0825 | −0.0266 | −0.0032 |
| CODEX | singles | 条件均值 | 0.1085 | 0.0825 | −0.0260 | +0.0088 |
| CODEX | singles | Gaussian 抽样 | 0.1335 | 0.0825 | −0.0510 | −0.0238 |
| CellFlow | LOCO | transport | 0.1050 | 0.0825 | −0.0225 | +0.0007 |
| CellFlow | singles | transport | 0.1155 | 0.0825 | −0.0330 | −0.0155 |

![条件均值与抽样比较](figures/pbmc_mean_vs_sampled.png)

图1：检查评价中生成噪声的影响。CODEX LOCO 条件均值出现小幅增益，说明此前仅用有限生成细胞均值会混入噪声；但不能因此删除抽样表现差的事实。平均响应和细胞异质性是两个不同能力。

## 5. 收益来自哪些组合、患者背景与细胞类型

CODEX LOCO 条件均值增量收益：IFNb+IL-6 为 +0.0096，IFNb+IFNg 为 +0.0070，IFNb+TNFa 为 −0.0025。只有部分组合改善。

| 分层 | CODEX LOCO 条件均值增量收益 | 解读 |
|---|---:|---|
| H1 | +0.0116 | 同背景有收益 |
| H2 | −0.0021 | 没有超过忽略 B |
| H3 | +0.0045 | 同背景小幅收益 |
| B | +0.0084 | 平均有收益 |
| CD4 T | +0.0051 | 平均有收益 |
| CD8 T | +0.0105 | 平均有收益 |
| Monocyte | −0.0401 | 明显失败点，不能被整体均值掩盖 |
| NK | +0.0098 | 平均有收益 |
| Day2 | −0.0030 | 未超过基线 |
| Day7 | +0.0075 | 有收益，但不是未见时间外推实验 |

这是分别沿不同轴汇总的表，不能把 donor、类型、day 行混起来再平均。每个背景内存在不同支持度；CellFlow 在上述三个 donor、五类细胞的平均增量收益均为负。

![按背景拆开的增量收益](figures/pbmc_increment_context_heatmap.png)

图2：每行是组合×donor/day/type，蓝色正值表示增量优于忽略 B，橙红负值表示更差。**该历史图沿用抽样输出，不是上表 CODEX 条件均值**；它用于定位抽样口径下的失败背景，不与上表逐值混读。

![各组合与增量基线](figures/pbmc_increment_baselines.png)

图3：查看不同组合的增量误差是否超过零增量/加和增量基线；同样保留历史抽样口径。

![逐基因增量诊断](figures/pbmc_increment_gene_scatter.png)

图4：每点一个基因，越接近对角线越好。展示的是 LOCO 历史抽样预测；真实测试 top100 用于事后误差定位，不参与训练、选基因或选 checkpoint。另有 top50 明细用于追溯，不代表独立发现了新靶点。

## 6. 同一 control 下，模型是否真的区分组合标签

仅使用冻结 singles 模型；每个 context 最多 128 个 control，全部单因子和组合使用同一批细胞及固定随机规则。CODEX 使用条件均值。AB/BA 顺序交换也检查，避免顺序或细胞抽样伪造标签差异。

要求三个组合所需的对照、单因子、组合臂均有足够细胞，因此支持集比前两步更窄；其零增量误差为 0.0767，而不是 0.0825，不能直接把两个表的变化解释为模型改善。

设 S[i,j]=cosine(第 i 个标签的预测增量, 第 j 个组合的真实增量)：

| 指标 | 定义 | 解读 |
|---|---|---|
| cosine_correct_unique | S[i,i] 严格大于另外两项才算正确；并列不算 | 三选一方向辨识率，不是标准 PDS，也不是 90 因子检索 |
| rmse_correct_unique | 正确配对的 RMSE 严格小于其他两项 | 比方向多考虑幅度；并列不算 |
| cosine_margin | S[i,i]−最大的错误配对相似度 | 正值表示正确标签有区分余量 |
| label_separation_ratio | 三个预测增量之间平均距离 / 三个真实增量之间平均距离 | <1 表示预测标签分离较小；=1 也不保证方向正确，越大不是越好 |
| correct_assignment_cosine | 三个正确配对的平均 cosine | 正确整组标签匹配的方向一致性 |
| permuted_assignment_mean | 其余 5 种非原标签排列的平均匹配 cosine | 标签打乱参照，不是独立置换检验 p 值 |

| 模型 | 增量 cosine | 增量 RMSE | 零增量 RMSE | 三选一唯一正确率 | 标签分离比例 |
|---|---:|---:|---:|---:|---:|
| CODEX | 0.1736 | 0.1085 | 0.0767 | 48.1% | 0.7657 |
| CellFlow | 0.0057 | 0.1115 | 0.0767 | 56.7% | 0.7225 |

![固定 control 的组合标签敏感性](figures/pbmc_controlled_label_heatmap.png)

图5：看对角线是否高于同一行其他列，而非只看某个格子是否为正。CellFlow 对 IFNb+IL-6 与 IFNb+TNFa 的模式较相似。热图与表格有不同分层展示/汇总顺序，最终数字以 CSV 的既定宏平均为准。

三选一率描述性高于 1/3，但三个组合共享 IFN-β，context 之间又相关，不能据此声称统计显著的机制识别。两模型均产生标签差异，但增量幅度仍差于忽略 B。

## 7. 多种子与早期 checkpoint：收益是否稳定

网络大小、原训练/验证/测试划分固定。CellFlow 在 10k/20k/30k/50k/75k/100k sampler iterations 验证；20 次梯度累积，100k 约对应 5k 次优化器更新。仅按验证选择 selected100k，不能按测试增量选择最优点。

下面统计 seed42/123/2026 的均值与**种子间样本标准差**，不是 donor 置信区间；CODEX 使用条件均值，CellFlow 使用 selected100k transport。

<!-- TABLE:EARLY -->

| 模型 | 任务 | 总响应RMSE↓ | 增量收益↑ | 内在交互收益↑ |
| --- | --- | --- | --- | --- |
| CODEX | singles | 0.1134 ± 0.0051 | -0.0320 ± 0.0052 | 0.0026 ± 0.0054 |
| CODEX | LOCO | 0.0734 ± 0.0013 | 0.0059 ± 0.0013 | 0.0359 ± 0.0011 |
| CellFlow | singles | 0.1110 ± 0.0051 | -0.0255 ± 0.0031 | -0.0069 ± 0.0047 |
| CellFlow | LOCO | 0.0922 ± 0.0013 | -0.0225 ± 0.0057 | -0.0021 ± 0.0069 |

<!-- END_TABLE:EARLY -->

CODEX LOCO 的增量收益三个种子均为正，支持同背景小幅收益并非只由 seed42 产生；但 singles 三个种子均为负。CellFlow 的增量收益两档均未转正。扩大训练预算或提前选择 checkpoint 尚未解决核心组合增量问题。

有些固定 100k 的测试结果可能比验证选点更好，但不能据测试结果回头更换选择规则；应如实保留两份结果。

## 8. 留一 donor：能否推广到新的个体

下面仅展示 LOCO，各 donor 折先在本折支持集内汇总。CODEX 为条件均值，CellFlow 为 selected100k。

<!-- TABLE:HELDOUT -->

| 留出donor | 模型 | 总响应RMSE↓ | 总响应相对IFN-β收益↑ | 总响应相对加和收益↑ | 增量收益↑ | 内在交互收益↑ |
| --- | --- | --- | --- | --- | --- | --- |
| H1 | CODEX | 0.1197 | -0.0247 | +0.0045 | -0.0037 | -0.0371 |
| H1 | CellFlow | 0.1124 | -0.0174 | +0.0119 | -0.0131 | -0.0303 |
| H2 | CODEX | 0.1254 | +0.0133 | +0.0595 | -0.0045 | -0.0200 |
| H2 | CellFlow | 0.1407 | -0.0020 | +0.0442 | -0.0091 | -0.0273 |
| H3 | CODEX | 0.1136 | +0.0326 | +0.0965 | -0.0073 | -0.0263 |
| H3 | CellFlow | 0.1275 | +0.0187 | +0.0826 | -0.0128 | -0.0283 |

<!-- END_TABLE:HELDOUT -->

三个留出 donor 上，两模型的增量收益均为负。某些 donor 的总响应已经超过训练 donor 搬用的 IFN-β-only 或加和基线，但仍不能证明恢复了患者特异的 B 增量。这里总响应基线不使用目标 donor 单因子真值，不能直接与前面同背景 IFN-β-only 的数值强弱比较。

编码对照 known_type_day 中，CellFlow LOCO selected100k 的增量收益仍为 −0.0115；所以目前失败不能简单归结为 donor one-hot 编码，但该对照也不足以确定唯一因果原因。

## 9. 当前能力判断与研究边界

| 问题 | CODEX | CellFlow |
|---|---|---|
| 能否拟合已知背景下的组合平均响应 | 修正后有能力；条件均值误差明显低于抽样均值，此处不表示完成显著性检验 | 有能力，延长预算改善部分总响应指标 |
| 仅学单因子能否可靠推出 B 的额外作用 | 尚未超过零增量主基线 | 尚未超过零增量主基线 |
| 看过其他组合后，能否恢复部分 B 增量 | 同背景条件均值出现小幅、多种子一致收益 | 尚无稳定正收益 |
| 是否可靠保留生成细胞的分布/DE | Gaussian 抽样误差仍需校准 | PCA 解码分布偏移仍需校准 |
| 是否已证明跨 donor 的组合特异泛化 | 未证明 | 未证明 |

可能原因包括：组合数量少且共享强 IFN 主效应；不同类型/时间的真实增量大小不同；模型目标更偏向整体分布而非微弱增量；CODEX 生成噪声和 CellFlow PCA 重建会影响评估。**这些是有证据支持的候选解释，不是已完成因果拆解。**

只有三个 donor，不能从细胞数推导患者层面的高统计功效。全部后续实验是在观察历史结果后开展，属于探索性复核，不应改称预注册独立确认。

## 10. 文件与复现

- [原始报告快照](evidence/PBMC_followup_original.md)、[52 项状态表](tables/pbmc_followup_status.csv)。
- [多种子完整表](tables/pbmc_followup_seed_macro.csv)、[所有后续指标](tables/pbmc_followup_all_metrics.csv)。
- [增量分组明细](tables/pbmc_increment_all_groups.csv)、[增量宏平均](tables/pbmc_increment_macro.csv)、[标签汇总](tables/pbmc_controlled_label_summary.csv)。
- [条件均值主口径 donor 表](tables/pbmc_primary_increment_by_donor.csv)、[cell type 表](tables/pbmc_primary_increment_by_cell_type.csv)、[day 表](tables/pbmc_primary_increment_by_day.csv)。
- [训练 donor 基线支持度](tables/pbmc_baseline_support.csv)、[事后 top50 基因诊断](tables/pbmc_top50_increment_genes_diagnostic.csv)。
- 原始完整训练与日志：`/data/zyfeng/CellFlow/combination_resources_20261012/pbmc_followup_20261022/`；本整理包只复制图片和小型证据表，不移动模型或数据。
