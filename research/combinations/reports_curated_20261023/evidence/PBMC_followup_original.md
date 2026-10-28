# PBMC 组合预测：增量诊断、多种子与跨 donor 后续实验

日期：2026-10-22。历史 v2 结果原样保留；本目录为独立后续实验。

## 1. 当前结论

步骤 1–3 已完成：第二因子增量、分层定位、固定 control 的标签敏感性检查。
本次主要分析 CODEX 与 CellFlow 的修订版；没有新增 SAMS 训练或性能结论。

最重要的修正是：**CODEX 的条件均值与有限细胞的 Gaussian 抽样均值，不能混为同一种平均响应能力。**
LOCO 条件均值的第二因子增量 RMSE 为 0.0778，低于忽略第二因子的 0.0825，约改善 5.7%；
同一模型用 Gaussian 抽样均值则为 0.1091。这提示生成噪声影响评价，但不证明其分布生成已经可靠。
CellFlow 的组合总响应可以有改善，但第二因子增量目前仍未稳定超过零增量基线。

## 2. 定义与可比性

令 A=IFN-beta，B=IL-6、TNF-alpha 或 IFN-gamma，C 为对应 donor/day/type 的 control。

| 层次 | 真实值 | 模型预测 | 零/简单基线回答的问题 |
|---|---|---|---|
| 总响应 | mean(AB)-mean(C) | mean(pred_AB)-mean(C) | IFNb-only：搬用 A 的效应；加和：搬用 A+B 单因子效应 |
| 第二因子增量 | mean(AB)-mean(A) | mean(pred_AB)-mean(pred_A) | 零增量：B 完全没有额外作用；加和增量：mean(B)-mean(C) |
| 交互残差 | mean(AB)-mean(A)-mean(B)+mean(C) | mean(pred_AB)-mean(pred_A)-mean(pred_B)+mean(input_C) | 零交互：单因子效应可以直接加和 |

全库归一化到 10,000 后 log1p，使用历史训练集确定的 2,000 基因。CellFlow 在训练 PCA100 中预测并解码。
这不是原始计数的算术加和，也不是药理协同/拮抗的临床证据。
CellFlow 的 PCA 重建偏差仍存在；本轮不新增基于其重建表达的 DE precision 生物学结论。

主分析要求 control、A、B、AB 四臂各至少 20 个细胞。每种任务共有 99 个组合×context，其中 63 个进入主分析，
其余低细胞/缺臂记录保留。先平均 cell type，再 day、donor、组合，避免大群体主导。
只有 3 个 donor，细胞不能当作独立生物重复；这里不报告细胞级显著性。

## 3. 第二因子增量与交互结果


| model | task | representation | increment_rmse | zero_increment_rmse | gain_vs_ignore_B | interaction_gain |
| --- | --- | --- | --- | --- | --- | --- |
| CODEX | LOCO | conditional_mean | 0.0778 | 0.0825 | 0.0047 | 0.0349 |
| CODEX | LOCO | sampled | 0.1091 | 0.0825 | -0.0266 | -0.0032 |
| CODEX | singles | conditional_mean | 0.1085 | 0.0825 | -0.0260 | 0.0088 |
| CODEX | singles | sampled | 0.1335 | 0.0825 | -0.0510 | -0.0238 |
| CellFlow | LOCO | sampled | 0.1050 | 0.0825 | -0.0225 | 0.0007 |
| CellFlow | singles | sampled | 0.1155 | 0.0825 | -0.0330 | -0.0155 |


`gain` 为基线 RMSE 减模型 RMSE，正值才表示超过基线。CellFlow 表中的 sampled 指输入细胞抽样后的 transport 输出，
不是 CODEX 那种额外 Gaussian decoder 抽样。

[条件均值与抽样均值比较](../../../../docs/local_only_research_sources.md#source-d6128b84ebb76700)

CODEX LOCO 条件均值的增量改善主要见于 IFNb+IL-6（+0.0096）和 IFNb+IFNg（+0.0070）；
IFNb+TNFa 为 -0.0025，仍未超过忽略第二因子。不能把平均提升解释为三个组合均成功。
单因子→组合任务中，CODEX 即使改用条件均值仍未超过零增量基线。
交互残差的改善与增量改善不等价：单因子预测误差可能在残差中相互抵消，须并列看总响应和增量。

### 分层定位

以下热图保留历史抽样输出口径，与上面的条件均值诊断分开解释。蓝色正值表示增量优于忽略 B；
橙红负值表示变差。每行是组合×donor/day/cell type，不是独立病人重复。

[分层增量增益](../../../../docs/local_only_research_sources.md#source-6919e6b767d1f839)

[各组合与两个基线](../../../../docs/local_only_research_sources.md#source-94c949511d3600ce)

[逐基因增量诊断](../../../../docs/local_only_research_sources.md#source-aba65f6dece89249)

逐基因图使用 LOCO 历史抽样输出，每点一个基因，越接近对角线越好。
真实测试 top100 基因仅作为事后误差定位，未用于选基因、训练或选 checkpoint。
分 donor、cell type、day 的明细见 `steps123/increment_by_*.csv`。

以下使用平均响应主口径（CODEX 条件均值、CellFlow transport），数值均为相对零增量的 RMSE 改善，正值更好：


#### Donor 差异

| donor | CODEX LOCO | CODEX singles | CellFlow LOCO | CellFlow singles |
| --- | --- | --- | --- | --- |
| H1 | 0.0116 | -0.0095 | -0.0206 | -0.0311 |
| H2 | -0.0021 | -0.0334 | -0.0243 | -0.0356 |
| H3 | 0.0045 | -0.0350 | -0.0224 | -0.0322 |

#### 细胞类型差异

| cell_type | CODEX LOCO | CODEX singles | CellFlow LOCO | CellFlow singles |
| --- | --- | --- | --- | --- |
| B | 0.0084 | 0.0019 | -0.0061 | -0.0113 |
| CD4 T | 0.0051 | -0.0452 | -0.0297 | -0.0407 |
| CD8 T | 0.0105 | -0.0267 | -0.0250 | -0.0382 |
| Monocyte | -0.0401 | -0.1057 | -0.0403 | -0.0450 |
| NK | 0.0098 | -0.0115 | -0.0207 | -0.0328 |

#### Day 差异

| day | CODEX LOCO | CODEX singles | CellFlow LOCO | CellFlow singles |
| --- | --- | --- | --- | --- |
| 2.0000 | -0.0030 | -0.0485 | -0.0286 | -0.0368 |
| 7.0000 | 0.0075 | -0.0165 | -0.0190 | -0.0310 |

每组按真实增量绝对值选出的前 50 个基因、真实值、预测值及误差，见 `steps123/top50_increment_genes_diagnostic.csv`。这是事后诊断，不用于筛选训练基因或调参。

CODEX LOCO 条件均值的收益并非人人一致：H1/H3 为正，H2 略为负；Monocyte 的增量表现明显较差。CellFlow 在当前主分析的三个 donor 和五类细胞中平均增量增益均为负。Day2/Day7 属于不同实验时间条件，不能把差异直接解释为时间泛化能力。


## 4. 相同 control 下的标签敏感性

固定 singles 模型，每个 context 使用完全相同的最多 128 个 control，分别预测各单因子和三个组合；
CODEX 使用条件均值，CellFlow 使用固定预测设置。另检查 A+B 与 B+A 顺序不变性。
主分析同时要求三个组合相关的所有臂覆盖，因此比步骤 1–2 更窄，不直接比较两个表的零增量 RMSE。


| model | increment_cosine | increment_rmse | zero_increment_rmse | cosine_correct_unique | label_separation_ratio |
| --- | --- | --- | --- | --- | --- |
| CODEX | 0.1736 | 0.1085 | 0.0767 | 0.4806 | 0.7657 |
| CellFlow | 0.0057 | 0.1115 | 0.0767 | 0.5667 | 0.7225 |


[相同 control 的标签混淆与匹配](../../../../docs/local_only_research_sources.md#source-5ea351d39733cdce)

余弦三选一正确率约为 CODEX 48.1%、CellFlow 56.7%，只是描述性高于三选一的 1/3 参照；
高度相关的三个组合、少量 donor 和非独立 context 不支持据此宣称显著机制识别。
两个模型都产生了不同标签输出，并非完全塌缩。但增量 RMSE 分别 0.1085、0.1115，仍差于零增量 0.0767。
CellFlow 的 IFNb+IL-6 与 IFNb+TNFa 在热图中的响应模式几乎相同，其标签区分能力并不均匀，
不能把总体三选一正确率理解为所有组合都有充分特异性。
**能改变输出、甚至能辨别相对方向，不意味着预测的增量幅度准确。**

## 5. 步骤 4：早期 checkpoint 与多随机种子

固定原网络大小、优化器和数据划分。CellFlow 检查 10k/20k/30k/50k/75k/100k sampler iterations，
独立验证集选择最佳点；20 次梯度累积，100k sampler iterations 不是 100k optimizer updates。
种子为 42/123/2026；四折含 singles 和三折 LOCO。
保留固定 100k 与验证集最优两份测试结果，不能按测试集选 checkpoint。
CODEX 同步进行多种子重复，平均响应主指标使用条件均值，Gaussian 抽样结果单列。

## 6. 步骤 5：留一 donor

H1/H2/H3 依次留出。每折基因选择、PCA、训练、验证均只使用另外两个 donor；
留出 donor 的 PBS 仅允许在最终推理作为输入，单因子和组合的处理细胞只用于评价。
跨 donor 基线来自训练 donor 同 day/type 的真实单因子 delta，先逐 donor 计算再等权平均，
不能搬用被留出 donor 的真实单因子效应构造基线。
若训练 donor 中没有完整匹配的单因子臂，基线明确记为缺失，保留模型预测但不纳入配对增益主表。
具体覆盖见 `audit/baseline_support.csv`，不以目标 donor 的真实处理细胞补齐基线。

CellFlow 改用 type/day 条件编码，避免为新 donor 使用未训练 one-hot 维度。
另设 known_type_day 对照，区分 donor 留出与编码变化的影响。
留一 donor 的特征空间分别由其训练 donor 确定，主比较是每折相对同空间基线的配对增益，
不把不同基因空间的原始误差直接解读为同一尺度的难度差。

步骤 4 全部完成后自动推进步骤 5；任一任务失败则写日志并停止进入下一阶段，修复后可续跑。
这些都是历史结果观察后的探索性后续实验，不宣称是此前预注册的独立确认。

## 7. 运行快照


| study | model | planned | evaluated | training_finished |
| --- | --- | --- | --- | --- |
| donor_H1 | CODEX | 4 | 4 | 4 |
| donor_H1 | CellFlow | 4 | 4 | 4 |
| donor_H2 | CODEX | 4 | 4 | 4 |
| donor_H2 | CellFlow | 4 | 4 | 4 |
| donor_H3 | CODEX | 4 | 4 | 4 |
| donor_H3 | CellFlow | 4 | 4 | 4 |
| early | CODEX | 12 | 12 | 12 |
| early | CellFlow | 12 | 12 | 12 |
| known_type_day | CellFlow | 4 | 4 | 4 |


### 已完成的后续实验（未完成折不纳入）


| study | model | seed | task | checkpoint | response_rmse | response_gain_vs_IFNb | response_gain_vs_additive | increment_rmse | increment_gain | interaction_gain |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| donor_H1 | CODEX | 42 | LOCO | . | 0.1197 | -0.0247 | 0.0045 | 0.0782 | -0.0037 | -0.0371 |
| donor_H1 | CODEX | 42 | singles | . | 0.1194 | -0.0244 | 0.0048 | 0.1086 | -0.0341 | -0.0633 |
| donor_H1 | CellFlow | 42 | LOCO | budget100k | 0.1172 | -0.0222 | 0.0070 | 0.0884 | -0.0140 | -0.0367 |
| donor_H1 | CellFlow | 42 | LOCO | selected100k | 0.1124 | -0.0174 | 0.0119 | 0.0876 | -0.0131 | -0.0303 |
| donor_H1 | CellFlow | 42 | singles | budget100k | 0.1209 | -0.0259 | 0.0033 | 0.0966 | -0.0221 | -0.0401 |
| donor_H1 | CellFlow | 42 | singles | selected100k | 0.1167 | -0.0217 | 0.0075 | 0.0921 | -0.0176 | -0.0358 |
| donor_H2 | CODEX | 42 | LOCO | . | 0.1254 | 0.0133 | 0.0595 | 0.1017 | -0.0045 | -0.0200 |
| donor_H2 | CODEX | 42 | singles | . | 0.1429 | -0.0042 | 0.0420 | 0.1212 | -0.0239 | -0.0293 |
| donor_H2 | CellFlow | 42 | LOCO | budget100k | 0.1601 | -0.0213 | 0.0249 | 0.1023 | -0.0050 | -0.0455 |
| donor_H2 | CellFlow | 42 | LOCO | selected100k | 0.1407 | -0.0020 | 0.0442 | 0.1064 | -0.0091 | -0.0273 |
| donor_H2 | CellFlow | 42 | singles | budget100k | 0.1575 | -0.0188 | 0.0274 | 0.1119 | -0.0146 | -0.0400 |
| donor_H2 | CellFlow | 42 | singles | selected100k | 0.1497 | -0.0109 | 0.0353 | 0.1131 | -0.0158 | -0.0334 |
| donor_H3 | CODEX | 42 | LOCO | . | 0.1136 | 0.0326 | 0.0965 | 0.0916 | -0.0073 | -0.0263 |
| donor_H3 | CODEX | 42 | singles | . | 0.1327 | 0.0135 | 0.0774 | 0.1126 | -0.0283 | -0.0365 |
| donor_H3 | CellFlow | 42 | LOCO | budget100k | 0.1406 | 0.0056 | 0.0695 | 0.0942 | -0.0099 | -0.0423 |
| donor_H3 | CellFlow | 42 | LOCO | selected100k | 0.1275 | 0.0187 | 0.0826 | 0.0971 | -0.0128 | -0.0283 |
| donor_H3 | CellFlow | 42 | singles | budget100k | 0.1382 | 0.0080 | 0.0719 | 0.1005 | -0.0162 | -0.0433 |
| donor_H3 | CellFlow | 42 | singles | selected100k | 0.1437 | 0.0025 | 0.0664 | 0.0975 | -0.0132 | -0.0364 |
| early | CODEX | 42 | LOCO | . | 0.0749 | 0.0077 | 0.0524 | 0.0778 | 0.0047 | 0.0349 |
| early | CODEX | 42 | singles | . | 0.1077 | -0.0252 | 0.0195 | 0.1085 | -0.0260 | 0.0088 |
| early | CODEX | 123 | LOCO | . | 0.0726 | 0.0100 | 0.0547 | 0.0767 | 0.0058 | 0.0371 |
| early | CODEX | 123 | singles | . | 0.1175 | -0.0349 | 0.0098 | 0.1180 | -0.0355 | -0.0002 |
| early | CODEX | 2026 | LOCO | . | 0.0729 | 0.0096 | 0.0544 | 0.0753 | 0.0072 | 0.0358 |
| early | CODEX | 2026 | singles | . | 0.1149 | -0.0324 | 0.0123 | 0.1171 | -0.0346 | -0.0008 |
| early | CellFlow | 42 | LOCO | budget100k | 0.0950 | -0.0125 | 0.0322 | 0.1040 | -0.0215 | 0.0010 |
| early | CellFlow | 42 | LOCO | selected100k | 0.0907 | -0.0082 | 0.0366 | 0.1019 | -0.0194 | 0.0022 |
| early | CellFlow | 42 | singles | budget100k | 0.1054 | -0.0228 | 0.0219 | 0.1118 | -0.0293 | -0.0041 |
| early | CellFlow | 42 | singles | selected100k | 0.1126 | -0.0301 | 0.0146 | 0.1085 | -0.0260 | -0.0034 |
| early | CellFlow | 123 | LOCO | budget100k | 0.0831 | -0.0006 | 0.0441 | 0.0944 | -0.0119 | 0.0095 |
| early | CellFlow | 123 | LOCO | selected100k | 0.0926 | -0.0101 | 0.0347 | 0.1016 | -0.0191 | 0.0016 |
| early | CellFlow | 123 | singles | budget100k | 0.1071 | -0.0246 | 0.0201 | 0.1175 | -0.0350 | -0.0159 |
| early | CellFlow | 123 | singles | selected100k | 0.1053 | -0.0228 | 0.0220 | 0.1047 | -0.0221 | -0.0050 |
| early | CellFlow | 2026 | LOCO | budget100k | 0.0906 | -0.0081 | 0.0367 | 0.1027 | -0.0202 | 0.0027 |
| early | CellFlow | 2026 | LOCO | selected100k | 0.0932 | -0.0107 | 0.0340 | 0.1117 | -0.0292 | -0.0101 |
| early | CellFlow | 2026 | singles | budget100k | 0.1256 | -0.0431 | 0.0016 | 0.1307 | -0.0482 | -0.0168 |
| early | CellFlow | 2026 | singles | selected100k | 0.1150 | -0.0325 | 0.0122 | 0.1108 | -0.0282 | -0.0123 |
| known_type_day | CellFlow | 42 | LOCO | budget100k | 0.0899 | -0.0074 | 0.0373 | 0.0973 | -0.0148 | 0.0093 |
| known_type_day | CellFlow | 42 | LOCO | selected100k | 0.0853 | -0.0028 | 0.0419 | 0.0940 | -0.0115 | 0.0030 |
| known_type_day | CellFlow | 42 | singles | budget100k | 0.1075 | -0.0249 | 0.0198 | 0.1051 | -0.0225 | -0.0003 |
| known_type_day | CellFlow | 42 | singles | selected100k | 0.1077 | -0.0251 | 0.0196 | 0.0993 | -0.0168 | 0.0021 |


## 8. 文件索引

- `steps123/`：前 3 步全部 CSV、PNG/PDF 和完成标记。
- `studies/`：冻结数据划分、训练专属 PCA 与特征列表。
- `runs/`：正式模型、验证记录、预测及评估。
- `engineering/`：工程烟测，不能作为性能结论。
- `logs/`：逐任务日志；`pipeline.*.log` 为总日志。
- `scripts/run_stages45.sh`：步骤 4→5 自动顺序编排，内部限 3 张 GPU。
