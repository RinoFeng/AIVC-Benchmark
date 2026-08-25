# Parse-PBMC AI 虚拟细胞评估最终阶段报告



生成日期：2026-08-20



本报告汇总当前已经完成的 Parse-PBMC unseen donor 与 unseen celltype 评测。正文把 common 2000-HVG 公平横向比较与模型 native-space 描述性比较严格分开。ST+SE celltype full-protein Cell-Eval 已纳入 native 描述表；其 Eval+ delta/DE 与 native PCA 状态单独标注，不进入 common-space 主排名。

## 1. 执行摘要



- 公平主比较：common 2000-HVG 下，ST+SE 在 donor 的干预识别、平均效应、DEG 和多数分布距离指标上整体最强；在 celltype 的干预识别和平均效应上也最强。

- 关键限制：celltype 任务中，Perturbation mean baseline 在 Top-DEG 和多项分布指标上优于所有学习模型。这说明 cytokine 的共享平均反应很强，而模型对 celltype 特异调制的恢复仍不稳定。

- 研发可信边界：现阶段结果支持把 AIVC 用于候选干预排序、响应方向判断和实验优先级压缩；尚不足以单独给出精确 DEG 清单、机制结论、安全性结论或替代湿实验。

- 异质性风险：donor 间差异小于部分 celltype 间差异；pDC 往往更难，强 response 通常更容易恢复平均方向，但不保证单细胞分布或 DEG 方向同步改善。

- DEG 口径：Top100 适合作为严格 high-effect core；Top500 与 Nreal 更适合作为广覆盖补充。仅看显著 DE 数或 recall 会被过度检出误导。

## 2. 完成范围与可比性



| 模型/空间 | donor Cell-Eval | donor Eval+ | celltype Cell-Eval | celltype Eval+ | 说明 |
| --- | --- | --- | --- | --- | --- |
| ST+HVG | 完成 | 完成 | 完成 | 完成 | native=2000HVG |
| ST+SE extracted 2000HVG | 完成 | 完成 | 完成 | 完成 | common-space 主比较 |
| ST+SE full protein | 完成 | 仅 Cell-Eval | 完成 | 待运行（无 native PCA） | donor/celltype native；无 frozen native PCA |
| CellFlow | 完成 | 完成 | 完成 | 完成 | native=2000HVG |
| PerturbDiff | 完成 | 完成 | 完成 | 完成 | native=2000HVG |
| Perturbation mean | 完成 | 完成 | 完成 | 完成 | 强基线 |
| Context mean | 完成 | 完成 | 完成 | 完成 | 弱/无干预基线 |
| Stack matched | 完成 | delta/DE 完成 | 完成 | delta/DE 完成 | 匹配采样；无 PCA 分布指标 |



主结论只使用同一 2000-HVG gene list、相同任务划分和相同 frozen evaluation PCA 的 common-space 结果。Native-space 的 gene universe、采样协议与统计功效不同，只回答模型原生配置下能得到什么，不用于严格冠军排名。



Stack 的预测细胞数来自 query/control 机制，原始 pred/real 数量不平衡。本报告只使用按真实 context × cytokine 数量匹配后的 matched-stratified 结果；它仍与 standard full-prediction 不完全等价，且未计算 PCA 分布指标。



口径修正：ST+SE donor 历史 Cell-Eval+ 运行日志显示使用了 2000-HVG gene list 和 frozen PCA，因此这些扩展指标归入 common-space。Native full-protein 只保留真正基于 18,308-gene space 产生的 Cell-Eval，以及后续明确标记为 native 的 delta/DE；不混入 common-HVG PCA distribution。

## 3. 指标分层、计算思路与冗余关系



| 能力层 | 主指标 | 计算思路 | 同层高相关/等价指标 | 方向 |
| --- | --- | --- | --- | --- |
| 干预识别 | PDS cosine | 将预测 response 与真实干预 response 库逐一计算 cosine 相似度，检查正确 cytokine 是否最匹配 | PDS L1/L2、Top-k retrieval | 越高越好 |
| 全局效应 | Pearson delta | 先算 Δ=perturbed mean-control mean，再计算 Δpred 与 Δreal 的 Pearson 相关 | Delta cosine、R²、sign match topK | 越高越好 |
| 全局效应 | Spearman delta | 对基因 delta 排名后计算秩相关 | Pearson delta、delta cosine | 越高越好 |
| 全局效应 | Delta cosine | Δpred·Δreal/(L2(Δpred)×L2(Δreal))，强调方向而弱化绝对幅度 | Pearson delta、sign match topK | 越高越好 |
| 全局效应 | abs log2 norm bias | abs(log2(L2(Δpred)/L2(Δreal)))，对 under/over response 对称计分 | delta slope、mean-absolute-delta ratio | 越低越好 |
| DEG 恢复 | Overlap@K | real/pred 按 abs(logFC) 排序，计算两个 Top-K 集合交集/K | Precision@K；固定同 K 时两者数值相同 | 越高越好 |
| DEG 恢复 | Signed recovery@K | Top-K 重叠且 logFC 方向正确的基因数/K | Overlap@K、recovered-gene directionality | 越高越好 |
| DEG 恢复 | Recovery@Nreal | K 取真实显著 DE 数 Nreal，计算 real/pred Top-Nreal 集合交集/Nreal | Precision@Nreal 与 Recall@Nreal；同集合大小时三者等价 | 越高越好 |
| DEG 恢复 | PR-AUC | 以真实显著 DE 为标签、预测显著性/效应排名为分数计算 precision-recall 曲线面积 | DE recall、precision、predicted DE count | 越高越好；受细胞数影响 |
| 分布恢复 | Energy PCA | 在 frozen PCA 中计算 2E d(X,Y)-E d(X,X')-E d(Y,Y') | Sliced Wasserstein、MMD | 越低越好 |
| 分布恢复 | MMD RBF | 固定 bandwidth 的 RBF kernel mean embedding 距离 | Energy、Sliced Wasserstein | 越低越好 |
| 分布恢复 | Sliced Wasserstein | 沿固定随机方向投影，平均一维 Wasserstein 距离 | Energy、MMD | 越低越好 |
| 分布恢复 | Covariance corr PCA | 比较 pred/real PCA covariance 矩阵上三角元素的相关性 | PC variance corr | 越高越好 |
| 稳健性 | Context macro/worst | 先按 context×cytokine 计算，再对 held-out context 等权聚合并报告最差 context | median、held-out SD、bootstrap CI | 均值高且波动小更好 |



### 3.1 当前结果中的经验相关性



下表使用 common 2000-HVG、standard full-prediction 的 condition-level 结果计算 Spearman 相关。它用于识别重复信息，不代表两个指标在定义上完全等价。



| 任务 | 能力层 | 指标 A | 指标 B | Spearman rho | 配对条件数 |
| --- | --- | --- | --- | --- | --- |
| donor | 干预识别 | PDS L1 | PDS L2 | 0.967 | 1620.000 |
| donor | 干预识别 | PDS cosine | PDS L2 | 0.678 | 1620.000 |
| donor | 全局效应 | Pearson delta | Delta cosine | 0.996 | 1620.000 |
| donor | 全局效应 | Pearson delta | Spearman delta | 0.933 | 1620.000 |
| donor | 全局效应 | Pearson delta | Sign match topK | 0.946 | 1620.000 |
| donor | DEG 恢复 | Overlap@100 | Signed@100 | 0.930 | 1620.000 |
| donor | DEG 恢复 | Overlap@100 | Overlap@200 | 0.914 | 1620.000 |
| donor | DEG 恢复 | Recovery@Nreal | Signed@Nreal | 0.916 | 1620.000 |
| donor | 分布恢复 | Energy PCA | Sliced Wasserstein | 0.990 | 1620.000 |
| donor | 分布恢复 | Energy PCA | MMD RBF | 0.967 | 1620.000 |
| donor | 分布恢复 | Covariance corr | PC variance corr | 0.814 | 1350.000 |
| celltype | 干预识别 | PDS L1 | PDS L2 | 0.969 | 2160.000 |
| celltype | 干预识别 | PDS cosine | PDS L2 | 0.775 | 2160.000 |
| celltype | 全局效应 | Pearson delta | Delta cosine | 0.999 | 2154.000 |
| celltype | 全局效应 | Pearson delta | Spearman delta | 0.878 | 2154.000 |
| celltype | 全局效应 | Pearson delta | Sign match topK | 0.927 | 2154.000 |
| celltype | DEG 恢复 | Overlap@100 | Signed@100 | 0.930 | 2160.000 |
| celltype | DEG 恢复 | Overlap@100 | Overlap@200 | 0.923 | 2160.000 |
| celltype | DEG 恢复 | Recovery@Nreal | Signed@Nreal | 0.951 | 2160.000 |
| celltype | 分布恢复 | Energy PCA | Sliced Wasserstein | 0.962 | 2154.000 |
| celltype | 分布恢复 | Energy PCA | MMD RBF | 0.611 | 2154.000 |
| celltype | 分布恢复 | Covariance corr | PC variance corr | 0.609 | 1795.000 |



主表去冗余建议：全局效应保留 Pearson delta 与 norm bias，Spearman 作为排序补充；DEG 保留 Signed@100 与 Recovery@Nreal，Overlap@100 用于直观解释；分布保留 Energy 与 covariance，MMD/Sliced Wasserstein 放补充。PDS cosine 保留为 identity 主指标，L1/L2 不重复进入主表。

## 4. Common 2000-HVG 主结果：unseen donor



| 模型 | 口径 | PDS | Pearson delta | Delta cosine | abs log2 norm bias↓ | Overlap@100 | Signed@100 | Recovery@Nreal | Energy PCA↓ | Cov corr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Context mean | standard | 0.506 | -0.006 | -0.006 | 2.409 | 0.031 | 0.014 | 0.340 | 5.685 | -- |
| Perturbation mean | standard | 0.586 | 0.101 | 0.102 | 2.455 | 0.066 | 0.054 | 0.373 | 3.564 | 0.222 |
| CellFlow | standard | 0.569 | 0.074 | 0.071 | 1.034 | 0.201 | 0.146 | 0.465 | 0.450 | 0.665 |
| PerturbDiff | standard | 0.704 | 0.107 | 0.106 | 1.993 | 0.170 | 0.122 | 0.464 | 1.472 | 0.379 |
| ST+HVG | standard | 0.778 | 0.281 | 0.281 | 0.547 | 0.182 | 0.116 | 0.474 | 0.474 | 0.858 |
| ST+SE | standard | 0.791 | 0.352 | 0.355 | 0.647 | 0.212 | 0.155 | 0.482 | 0.270 | 0.790 |
| Stack matched | matched sampled | 0.764 | 0.307 | 0.305 | 0.557 | 0.175 | 0.113 | 0.451 | -- | -- |



核心观察：

- ST+SE 的 PDS=0.791、Pearson delta=0.352、Signed@100=0.155、Recovery@Nreal=0.482、Energy PCA=0.270，综合表现最佳。

- ST+HVG 的 covariance correlation=0.858 为最高，且平均效应接近 ST+SE，说明 donor 泛化下结构恢复较稳定。

- CellFlow 的 Signed@100=0.146、Recovery@Nreal=0.465 和 Energy PCA=0.450 有竞争力，但 PDS 与平均 delta 较弱，表示 DEG 找回不等于正确恢复整体干预响应。

- PerturbDiff 的干预识别优于 CellFlow 和基线，但分布距离明显高于 State/CellFlow。



![Common 2000HVG donor radar](figures/radar_common_hvg2000_donor_complete_nonstack.png)



![Common 2000HVG donor bar and held-out points](figures/bar_points_common_hvg2000_donor.png)

## 5. Common 2000-HVG 主结果：unseen celltype



| 模型 | 口径 | PDS | Pearson delta | Delta cosine | abs log2 norm bias↓ | Overlap@100 | Signed@100 | Recovery@Nreal | Energy PCA↓ | Cov corr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Context mean | standard | 0.506 | -0.009 | -0.009 | 5.960 | 0.022 | 0.012 | 0.250 | 3.313 | -- |
| Perturbation mean | standard | 0.594 | 0.114 | 0.117 | 1.043 | 0.185 | 0.134 | 0.371 | 0.581 | 0.784 |
| CellFlow | standard | 0.520 | 0.122 | 0.119 | 2.704 | 0.180 | 0.132 | 0.355 | 4.352 | 0.593 |
| PerturbDiff | standard | 0.833 | 0.304 | 0.303 | 2.055 | 0.152 | 0.116 | 0.349 | 1.525 | 0.521 |
| ST+HVG | standard | 0.795 | 0.197 | 0.204 | 0.966 | 0.104 | 0.061 | 0.307 | 1.490 | 0.668 |
| ST+SE | standard | 0.953 | 0.410 | 0.408 | 0.987 | 0.080 | 0.053 | 0.298 | 0.929 | 0.707 |
| Stack matched | matched sampled | 0.813 | 0.074 | 0.068 | 1.230 | 0.139 | 0.076 | 0.331 | -- | -- |



核心观察：

- ST+SE 的 PDS=0.953、Pearson delta=0.410、delta cosine=0.408，说明它最能识别 cytokine 并恢复平均响应方向。

- 但 ST+SE 的 Signed@100=0.053，明显低于 Perturbation mean baseline 的 0.134；它尚不能稳定给出 celltype 特异的高置信方向性 DEG 清单。

- Perturbation mean baseline 在 Overlap@100、Signed@100、Recovery@Nreal、Energy 和 covariance 上领先，说明许多可预测信号来自跨 celltype 共享的 cytokine 平均效应。

- CellFlow 的 Top-DEG 恢复较高，但 Energy PCA=4.352，提示细胞分布形状恢复失败；不能把 DEG 指标单独解释为完整虚拟细胞模拟成功。



![Common 2000HVG celltype radar](figures/radar_common_hvg2000_celltype_complete_nonstack.png)



![Common 2000HVG celltype bar and held-out points](figures/bar_points_common_hvg2000_celltype.png)

## 6. 各模型分层评价与研发可用性



| 模型 | 干预识别 | 全局效应 | DEG 恢复 | 分布恢复 | 当前研发解读 |
| --- | --- | --- | --- | --- | --- |
| ST+SE | donor/celltype 最强 | donor/celltype 最强 | donor 强；celltype 弱 | donor 强；celltype 非最优 | 适合干预筛选和平均响应模拟；不宜直接替代 celltype 特异 DEG 验证 |
| ST+HVG | donor 强，celltype 中上 | donor 强，celltype 中等 | donor 中上，celltype 偏弱 | donor 协方差最好 | donor 泛化稳定，可作低成本主模型；跨 celltype 精细机制仍有限 |
| PerturbDiff | celltype 强，donor 中上 | celltype 第二梯队 | 中上 | celltype/donor 距离偏大 | 适合跨 celltype 候选排序；分布和强度校准需额外验证 |
| CellFlow | 偏弱 | 偏弱 | donor/celltype 较强 | donor 好，celltype 很差 | 可找回部分 DEG，但不能据此推断完整细胞分布已恢复 |
| Perturbation mean | 偏弱 | 偏弱 | celltype 最强 | celltype 多项最强 | 说明共享 cytokine 模式很强；模型必须超过该基线才证明学到条件特异效应 |
| Context mean | 弱 | 接近零 | 弱 | 弱/不完整 | 用于识别只复制基础状态的伪高分 |
| Stack matched | 有竞争力 | donor 尚可，celltype 弱 | 中等 | 未计算 | 因匹配采样和 gene overlap 口径不同，只作补充，不参与严格排名 |



这些判断是当前 benchmark 条件下的相对能力描述，不等于临床有效性或安全性验证。一个模型只有在 identity、global effect、DEG、distribution 和跨 context 稳定性均过关后，才适合进入更高风险的机制或决策场景。

## 7. Held-out donor 与 celltype 异质性



### 7.1 Pearson delta



Donor：

| 模型 | Donor3 | Donor4 | Donor6 |
| --- | --- | --- | --- |
| Perturbation mean | 0.128 | 0.067 | 0.107 |
| CellFlow | -0.046 | 0.057 | 0.210 |
| PerturbDiff | 0.046 | 0.170 | 0.107 |
| ST+HVG | 0.213 | 0.239 | 0.390 |
| ST+SE | 0.285 | 0.386 | 0.384 |



Celltype：

| 模型 | B Intermediate-Memory | CD14 Mono | CD4 Memory | pDC |
| --- | --- | --- | --- | --- |
| Perturbation mean | 0.105 | 0.028 | 0.237 | 0.087 |
| CellFlow | 0.029 | 0.124 | 0.141 | 0.192 |
| PerturbDiff | 0.237 | 0.304 | 0.430 | 0.244 |
| ST+HVG | 0.179 | 0.177 | 0.268 | 0.162 |
| ST+SE | 0.390 | 0.603 | 0.340 | 0.305 |



### 7.2 Signed recovery@100



Donor：

| 模型 | Donor3 | Donor4 | Donor6 |
| --- | --- | --- | --- |
| Perturbation mean | 0.049 | 0.035 | 0.080 |
| CellFlow | 0.144 | 0.101 | 0.193 |
| PerturbDiff | 0.131 | 0.099 | 0.137 |
| ST+HVG | 0.098 | 0.120 | 0.129 |
| ST+SE | 0.121 | 0.152 | 0.193 |



Celltype：

| 模型 | B Intermediate-Memory | CD14 Mono | CD4 Memory | pDC |
| --- | --- | --- | --- | --- |
| Perturbation mean | 0.117 | 0.139 | 0.160 | 0.119 |
| CellFlow | 0.092 | 0.144 | 0.169 | 0.124 |
| PerturbDiff | 0.091 | 0.136 | 0.129 | 0.108 |
| ST+HVG | 0.042 | 0.041 | 0.113 | 0.046 |
| ST+SE | 0.056 | 0.049 | 0.055 | 0.050 |



- Donor6 对 ST+HVG 和 CellFlow 的平均效应更容易，但 ST+SE 在三个 donor 上较稳定；ST+SE 的 Donor6 PDS 反而低于 Donor3/4，说明不同能力层的难度不一致。

- Celltype 中，ST+SE 对 CD14 Mono 的 Pearson delta 达 0.603，但 pDC 为 0.305；PerturbDiff 在 CD4 Memory 的 PDS 很高，而 pDC 明显下降。pDC 是需要重点单独验证的高风险 context。

- 仅报告总均值会掩盖失败 context；最终模型选择应同时报告 context macro、最差 context 和 held-out 点。



![Celltype Pearson heatmap](figures/heatmap_common_hvg2000_celltype_pearson_delta.png)



![Donor Pearson heatmap](figures/heatmap_common_hvg2000_donor_pearson_delta.png)

## 8. Cytokine response 强度的影响



真实 delta norm 用作 response strength。ST+SE 的 Pearson delta 与强度相关性在 donor/celltype 分别约为 0.434/0.471，说明强干预更容易恢复平均方向；但 celltype 的 Energy distance 与强度相关性约为 0.485，说明强干预同时造成更复杂的分布重塑。



因此，强 response 的平均效应高分不能自动外推为分布、机制或安全性可靠。药企场景中应把平均 response、细胞亚群分布和方向性 DEG 分开设门槛。



![Cytokine strength donor](figures/cytokine_strength_common_hvg2000_donor.png)



![Cytokine strength celltype](figures/cytokine_strength_common_hvg2000_celltype.png)

## 9. 不同 Cytokine 的可预测性与影响因素



本节以 common 2000-HVG 下的 ST+SE 为代表学习模型。每个点是一个 cytokine 在 held-out donor 或 celltype 间的宏平均；baseline 取该 cytokine 的 Context mean 与 Perturbation mean 中较高者。因此，正增益表示模型不仅获得较高分，而且真正超过了条件感知的简单规则。训练和测试细胞数来自冻结 split 所使用的原始 970 万细胞数据，不使用预测细胞数。



| 任务 | 指标 | Cytokine 数 | ST+SE 超过较强 baseline | 中位增益 | Q25 增益 | Q75 增益 |
| --- | --- | --- | --- | --- | --- | --- |
| donor | Pearson delta | 90.000 | 73.3% | 0.218 | -0.018 | 0.409 |
| donor | Signed@100 | 90.000 | 97.8% | 0.082 | 0.057 | 0.113 |
| celltype | Pearson delta | 90.000 | 96.7% | 0.269 | 0.151 | 0.369 |
| celltype | Signed@100 | 90.000 | 1.1% | -0.082 | -0.097 | -0.064 |



核心结果：

- 在平均响应方向层，ST+SE 的 Pearson delta 对 donor/celltype 分别有 73%/97% 的 cytokine 超过较强 baseline，说明大多数干预的总体转录响应具备增量可预测性。

- 在方向性核心 DEG 层，donor 的 Signed@100 有 98% cytokine 超过 baseline，但 celltype 仅 1%。新 celltype 下模型多数时候能判断整体往哪里变，却不能比跨 celltype 干预均值更可靠地给出关键基因及方向。

- 训练细胞数和测试细胞数与 Pearson 增益的相关性很弱（绝对 rho 多数小于 0.12），单纯继续增加同分布细胞数未必能解决泛化问题。

- Donor 任务中真实 DEG 数与 Pearson/Signed 增益呈中等正相关（rho=0.44/0.35），强且广泛的干预更容易学到；celltype 中对应相关性接近 0，说明细胞类型特异调制和 context shift 比 response 大小更关键。

- Celltype Signed@100 增益与训练细胞数呈负相关（rho=-0.34）。这不是因果证据，而是提醒训练量可能与 cytokine/细胞组成、效应复杂度共同混杂；不能据此简单得出减数据会更好。



| 任务 | 相对 baseline 的指标增益 | 候选影响因素 | Spearman rho | Cytokine 数 |
| --- | --- | --- | --- | --- |
| donor | Pearson delta gain | 训练细胞数 | 0.118 | 90.000 |
| donor | Pearson delta gain | 测试细胞数 | -0.072 | 90.000 |
| donor | Pearson delta gain | 真实 DEG 数 | 0.439 | 90.000 |
| celltype | Pearson delta gain | 训练细胞数 | -0.013 | 90.000 |
| celltype | Pearson delta gain | 测试细胞数 | -0.042 | 90.000 |
| celltype | Pearson delta gain | 真实 DEG 数 | 0.024 | 90.000 |
| donor | Signed@100 gain | 训练细胞数 | 0.020 | 90.000 |
| donor | Signed@100 gain | 测试细胞数 | -0.042 | 90.000 |
| donor | Signed@100 gain | 真实 DEG 数 | 0.348 | 90.000 |
| celltype | Signed@100 gain | 训练细胞数 | -0.336 | 90.000 |
| celltype | Signed@100 gain | 测试细胞数 | -0.155 | 90.000 |
| celltype | Signed@100 gain | 真实 DEG 数 | -0.012 | 90.000 |



### 超过 baseline 与未超过组的分布比较



按每个 cytokine 的 ST+SE 增益是否大于 0 分组：超过组表示 ST+SE 高于 max(Context mean, Perturbation mean)。箱线图叠加全部 cytokine 原始点；组间检验采用双侧 Mann-Whitney，并对可检验比较进行 BH-FDR 校正。



| 任务 | 因素 | 超过/未超过 n | 超过组中位数 | 未超过组中位数 | Mann-Whitney FDR q | rank-biserial |
| --- | --- | --- | --- | --- | --- | --- |
| donor | 训练细胞数 | 66/24 | 64189.000 | 61708.500 | 0.567 | 0.149 |
| donor | 测试细胞数 | 66/24 | 23045.500 | 23033.000 | 0.916 | -0.034 |
| donor | 真实 DEG 数 | 66/24 | 729.667 | 520.333 | 0.006 | 0.458 |
| celltype | 训练细胞数 | 87/3 | 54121.000 | 52546.000 | 0.916 | -0.042 |
| celltype | 测试细胞数 | 87/3 | 44092.000 | 40392.000 | 0.567 | 0.387 |
| celltype | 真实 DEG 数 | 87/3 | 488.500 | 579.250 | 0.750 | -0.234 |



Donor Pearson 层只有真实 DEG 数存在显著组间差异：超过 baseline 组中位数约 730，未超过组约 520，FDR q=0.00565，rank-biserial=0.46；训练和测试细胞数均不显著。Celltype Pearson 层三项均未见显著差异，但未超过组仅 3 个 cytokine，统计功效有限。Signed@100 的类别更极端（donor 88/2；celltype 1/89），最小组少于 3，因此仅作描述，不报告推断性 p/q 值。



![Cytokine baseline-group factor boxplots Pearson](figures/cytokine_baseline_group_factor_boxplots_pearson_delta_common_hvg2000.png)



![Cytokine baseline-group factor boxplots Signed100](figures/cytokine_baseline_group_factor_boxplots_signed_recovery_at_100_common_hvg2000.png)



| 任务 | 分组 | 代表 cytokine |
| --- | --- | --- |
| celltype | 相对较好 | IL-32-beta, IL-6, IL-1-beta, IL-10, VEGF, PRL, LT-alpha1-beta2, IL-17B |
| celltype | 相对较难 | OX40L, EGF, IL-17F, GITRL, G-CSF, IL-27, HGF, IL-31 |
| donor | 相对较好 | IL-10, IFN-beta, IFN-omega, IFN-alpha1, IL-32-beta, IL-13, IL-4, IFN-gamma |
| donor | 相对较难 | G-CSF, IL-26, IL-27, TPO, IL-36-alpha, SCF, GDNF, APRIL |



![Cytokine model versus baseline](figures/cytokine_model_vs_baseline_two_metrics_common_hvg2000.png)



![Cytokine Pearson predictability factors](figures/cytokine_predictability_factors_pearson_delta_common_hvg2000.png)



![Cytokine Signed100 predictability factors](figures/cytokine_predictability_factors_signed_recovery_at_100_common_hvg2000.png)



研发解释：对于新 donor，可优先利用强 response cytokine 做候选排序和 DEG 假设；对于新 celltype，即使总体 response 较准，也应把 celltype 特异 DEG、机制和安全性判断降级为待验证假设。模型改进重点应从单纯增加细胞数转向 context-interaction 学习、细胞组成控制、全局 cytokine holdout 和独立验证。

## 10. DEG Top-K、显著基因数与过度检出



| 任务 | 条件数 | Q25 Nreal | 中位 Nreal | Q75 Nreal | Nreal≤100 比例 | Nreal≥500 比例 |
| --- | --- | --- | --- | --- | --- | --- |
| celltype | 360.000 | 150.750 | 497.000 | 813.750 | 0.206 | 0.494 |
| donor | 270.000 | 417.500 | 658.000 | 970.500 | 0.011 | 0.685 |



- Donor 的真实显著 DE 数中位数为 658，celltype 为 497。Top100 只覆盖最强核心信号，适合严格主指标；Top500 更接近典型真实 DE 规模，适合 broad-recovery 补充；Recovery@Nreal 保留每个条件自适应规模。

- CellFlow donor 的平均 predicted significant DE 约 1995/2000，而真实约 712/2000，说明几乎把全部基因判为显著。该现象会抬高显著性 recall，但不会保证 Top-K 排序正确。

- Overlap@N 比较 real top-N 与 pred top-N 的排名集合。即使 pred 把几乎全部基因判为显著，只要高效应排序不正确，Overlap@N 仍不会达到 100%。

- p-value/FDR 强依赖细胞数；主结论优先使用 effect-size ranking、signed recovery 和 equal-cell 后续验证。



![Real DE count distribution](de_topk_choice/real_de_count_distribution_ecdf_common_hvg2000.png)



![Donor Top-K curves](de_topk_choice/topk_metric_curves_donor_common_hvg2000.png)



![Celltype Top-K curves](de_topk_choice/topk_metric_curves_celltype_common_hvg2000.png)

## 11. 每个模型 Native-space 原生水平比较



Native-space 表示每个模型按自身原始输出 gene universe 评测：ST+HVG、CellFlow、PerturbDiff 和 baseline 原生即为 2000HVG；ST+SE donor/celltype 为约 18k full-protein；Stack 为 matched native gene overlap。该视图适合看每个模型原生交付能力，但不是同 gene-space 的公平排名。



### 11.1 Donor native-space



| 模型 | 原生 gene space | 口径 | PDS | Pearson delta | Delta cosine | abs log2 norm bias↓ | Overlap@100 | Signed@100 | Recovery@Nreal | Energy PCA↓ | Cov corr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Context mean | hvg2000 | standard | 0.506 | -0.006 | -0.006 | 2.409 | 0.031 | 0.014 | 0.340 | 5.685 | -- |
| Perturbation mean | hvg2000 | standard | 0.586 | 0.101 | 0.102 | 2.455 | 0.066 | 0.054 | 0.373 | 3.564 | 0.222 |
| CellFlow | hvg2000 | standard | 0.569 | 0.074 | 0.071 | 1.034 | 0.201 | 0.146 | 0.465 | 0.450 | 0.665 |
| PerturbDiff | hvg2000 | standard | 0.704 | 0.107 | 0.106 | 1.993 | 0.170 | 0.122 | 0.464 | 1.472 | 0.379 |
| ST+HVG | hvg2000 | standard | 0.778 | 0.281 | 0.281 | 0.547 | 0.182 | 0.116 | 0.474 | 0.474 | 0.858 |
| ST+SE | native_full_protein | standard | 0.853 | 0.429 | -- | -- | 0.035 | -- | -- | -- | -- |
| Stack matched | native_stack_gene_overlap | matched sampled | 0.736 | 0.239 | 0.239 | 0.870 | 0.018 | 0.011 | 0.409 | -- | -- |



- ST+SE donor full-protein 的原生 Cell-Eval 为 PDS=0.853、Pearson delta=0.429、Overlap@100=0.0345。它在原生 identity/global effect 上最强，但 full-protein 的 Top100 候选来自约 18k gene universe，不能与 2000-HVG Top100 直接比较。

- ST+HVG 原生即为 2000HVG，PDS=0.778、Pearson delta=0.281，并具有当前可比模型中最高 covariance correlation。

- Stack native donor 的 PDS=0.736、Pearson delta=0.239，但 protocol 为 matched sampled，且没有 PCA distribution，不能据此宣布优于或弱于 standard 模型。



![Native donor core metrics](figures/bar_native_core_donor_all_available.png)



### 11.2 Celltype native-space



| 模型 | 原生 gene space | 口径 | PDS | Pearson delta | Delta cosine | abs log2 norm bias↓ | Overlap@100 | Signed@100 | Recovery@Nreal | Energy PCA↓ | Cov corr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Context mean | hvg2000 | standard | 0.506 | -0.009 | -0.009 | 5.960 | 0.022 | 0.012 | 0.250 | 3.313 | -- |
| Perturbation mean | hvg2000 | standard | 0.594 | 0.114 | 0.117 | 1.043 | 0.185 | 0.134 | 0.371 | 0.581 | 0.784 |
| CellFlow | hvg2000 | standard | 0.520 | 0.122 | 0.119 | 2.704 | 0.180 | 0.132 | 0.355 | 4.352 | 0.593 |
| PerturbDiff | hvg2000 | standard | 0.833 | 0.304 | 0.303 | 2.055 | 0.152 | 0.116 | 0.349 | 1.525 | 0.521 |
| ST+HVG | hvg2000 | standard | 0.795 | 0.197 | 0.204 | 0.966 | 0.104 | 0.061 | 0.307 | 1.490 | 0.668 |
| ST+SE | native_full_protein | standard | 0.956 | 0.364 | -- | -- | 0.006 | -- | -- | -- | -- |
| Stack matched | native_stack_gene_overlap | matched sampled | 0.848 | 0.093 | 0.091 | 1.076 | 0.021 | 0.012 | 0.335 | -- | -- |



- ST+SE celltype full-protein Cell-Eval 已完成：PDS=0.956、Pearson delta=0.364、Overlap@100=0.006。它在原生 identity/global effect 上很强，但约 18k gene universe 下 Top100 更严格，不能与 2000HVG Top100 直接比较。

- ST+SE celltype native Eval+ 状态：待运行（无 native PCA）；当前不报告 native PCA distribution，避免误用 common-HVG frozen PCA。

- 其他已完成的 standard native 模型中，PerturbDiff 的 PDS=0.833、Pearson delta=0.304；Perturbation mean 仍在多项 DEG/分布指标领先。

- Stack native celltype PDS=0.848，但 Pearson delta=0.093（native gene overlap 的正确聚合），且采用 matched sampled protocol；其高 PDS 与弱平均响应必须分层解释。Common-HVG 下对应 Pearson delta 为 0.074。



![Native celltype core metrics](figures/bar_native_core_celltype_all_available.png)



Native-space 最终使用原则：以每个模型原生结果描述可交付能力，以 common 2000-HVG 结果完成严格横向选型；两张表不合并排名。

## 12. 面向药物早期研发的可信结论



| 研发问题 | 当前可信度 | 依据 | 建议用途 |
| --- | --- | --- | --- |
| 候选干预排序 | 有条件可用 | ST+SE/PerturbDiff 的 identity 较强 | 用于缩小实验候选，不作最终 go/no-go |
| 平均药效方向 | 有条件可用 | 最佳 Pearson delta 约 0.35-0.41 | 适合作为方向性和优先级证据 |
| 精确 DEG/biomarker 清单 | 暂不可靠 | Signed@100 多为 0.05-0.16 | 必须湿实验和独立数据复核 |
| 单细胞分布/亚群重塑 | 模型和 context 依赖 | donor 部分模型较好，celltype 波动大 | 可生成假设，不宜替代单细胞验证 |
| 机制、通路与安全性 | 尚未验证 | 缺少正式 GSEA、dose-response 和 uncertainty | 不能据当前 benchmark 单独下结论 |



推荐定位是实验前筛选与实验设计助手，而不是实验替代物：先用模型缩小候选空间，再通过 matched donor/celltype 的真实实验验证 DEG、通路、剂量和安全性。

## 13. 局限与后续计划



1. 补齐 ST+SE celltype full-protein Eval+ delta/DE；native PCA distribution 需另行拟合训练参考模板后再决定是否纳入。

2. 对所有模型实施 equal-cell repeated DE，降低细胞数对 FDR、PR-AUC 和显著 DE 数的影响。

3. 增加 context-interaction 指标，直接检验模型是否超越 perturbation mean 并恢复 donor/celltype 特异调制。

4. 补 Tahoe 小分子药物、全转录组、独立验证集、剂量反应和 pathway/GSEA。

5. 增加多 seed、bootstrap paired difference、worst-context 和 uncertainty/risk-coverage。

6. 研发应用优先从已知治疗重建开始，例如 IBD anti-TNF 治疗前后单细胞状态预测；按患者切分，比较真实治疗后状态、应答者/非应答者和临床终点，再扩展到新靶点、重定位与联合用药。

## 14. 数据与产物索引



| 产物 | 相对路径 |
| --- | --- |
| 完整长表 | metric_long_all_completed.csv |
| 优先口径长表 | metric_long_preferred_completed.csv |
| Common 主表 | main_common_hvg2000_task_model_summary_wide.csv |
| Native 描述表 | main_native_space_task_model_summary_wide.csv |
| Held-out 汇总 | metric_context_macro_by_heldout.csv |
| 主指标经验相关性 | main_metric_empirical_correlations_common_hvg2000.csv |
| DE Top-K 分析 | de_topk_choice/de_topk_choice_analysis_zh.md |
| Cytokine 逐项分析 | cytokine_predictability_factors_common_hvg2000.csv |
| Cytokine 因素相关性 | cytokine_predictability_factor_correlations_common_hvg2000.csv |
| 指标框架 | ../extra_metrics_framework_20260812/extra_metrics_framework_and_scripts_zh.md |
| 完成状态 | ../parse_pbmc_eval_completion_status_20260819.md |



本报告中的均值默认以 held-out context × cytokine 为基本单元，再做 context macro 汇总；图中的点和误差用于展示 donor/celltype 间差异。所有结论均限定于当前 Parse-PBMC 数据、划分和评测参数。
