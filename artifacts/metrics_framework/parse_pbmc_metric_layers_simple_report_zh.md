# Parse-PBMC / Virtual Cell 评估指标分层简版报告

创建时间：2026-08-13

适用范围：Parse-PBMC unseen donor / unseen celltype 当前已完成或正在进行的评估，包括 State ST+HVG、CellFlow、perturbation mean baseline、context mean baseline，以及后续 ST+SE 补充评估。

## 1. 总体思路

当前评估不建议只看单一分数，而应按模型能力分层解释：

```text
Perturbation identity
-> Global effect reconstruction
-> DEG recovery
-> Distribution recovery
-> Robustness / aggregation
-> Biological mechanism / uncertainty, optional
```

其中：

| 来源 | 作用 |
|---|---|
| Cell-Eval full | 已覆盖 PDS、Pearson delta、MSE/MAE、基本 DEG overlap/precision、PR/ROC、directionality 等核心指标。 |
| Cell-Eval+ 当前脚本 | 补充 delta 方向/强度/排序指标，基于 frozen PCA 的分布指标，以及复用 cell-eval DE CSV 的扩展 DE recovery。 |
| 后续扩展 | equal-cell repeated DE、context interaction、GSEA/通路、EC50、不确定性。 |

Parse-PBMC 的主比较推荐使用 common 2000 HVG gene space，并固定 frozen PCA / MMD gamma。ST+HVG 的 `adata_pred/adata_real` 若 `var_names=0..1999`，当前脚本按 `pca_eval_genes.txt` 的位置顺序解释：

```text
column i = pca_eval_genes.txt 第 i 行 gene symbol
```

## 2. Perturbation Identity 层

目标：判断模型是否预测出了“正确 perturbation 的整体响应身份”。

| 指标 | 来源 | 反映的问题 | 方向 | 备注 |
|---|---|---|---|---|
| `discrimination_score_l1` | Cell-Eval | 用 L1 距离判断预测 response 是否最接近真实同 perturbation response。 | 高好 | PDS 类指标。 |
| `discrimination_score_l2` | Cell-Eval | 用 L2 距离做同样的 perturbation retrieval。 | 高好 | 对大幅误差更敏感。 |
| `discrimination_score_cosine` | Cell-Eval | 用 cosine 判断 response 方向是否识别正确。 | 高好 | 推荐作为主 identity 指标之一。 |

解释重点：

```text
如果 PDS 高，说明模型至少能把 perturbation identity 排对。
如果 PDS 高但 DEG/distribution 差，说明模型识别出扰动方向，但细节或单细胞分布恢复不足。
```

Top-k retrieval 与 PDS 信息高度重叠，除非需要 top-5/top-10 检索展示，否则不建议作为主表核心指标。

## 3. Global Effect Reconstruction 层

目标：评估预测的平均扰动效应 delta 是否接近真实 delta。

### 3.1 Cell-Eval 已覆盖

| 指标 | 来源 | 反映的问题 | 方向 | 备注 |
|---|---|---|---|---|
| `pearson_delta` | Cell-Eval | predicted delta 与 real delta 的线性相关。 | 高好 | 当前主指标。 |
| `mse` / `mae` | Cell-Eval | 预测表达与真实表达的绝对误差。 | 低好 | 受表达尺度影响。 |
| `mse_delta` / `mae_delta` | Cell-Eval | delta 层面的绝对误差。 | 低好 | 比直接表达误差更聚焦 perturbation effect。 |
| `pearson_edistance` | Cell-Eval | 与表达距离相关的整体一致性。 | 高好 | 辅助指标。 |

### 3.2 Cell-Eval+ 当前新增

| 指标 | 来源 | 反映的问题 | 方向 | 备注 |
|---|---|---|---|---|
| `spearman_delta` | Cell-Eval+ delta | gene-level delta 排序是否一致。 | 高好 | 弥补 Pearson 只看线性的问题。 |
| `delta_cosine_similarity` | Cell-Eval+ delta | delta 向量方向是否一致。 | 高好 | 对整体方向更直接。 |
| `delta_norm_ratio` | Cell-Eval+ delta | 预测扰动强度是否 under-response / over-response。 | 接近 1 好 | 弱 response 不稳定。 |
| `log2_delta_norm_ratio` | Cell-Eval+ delta | 对称表达强度偏差。 | 接近 0 好 | 比 ratio 更容易横向解释。 |
| `norm_ratio_valid` | Cell-Eval+ delta | real delta norm 是否足够大，norm ratio 是否可靠。 | True 更可靠 | 用于过滤弱 response。 |
| `delta_slope_origin` | Cell-Eval+ delta | 过原点的 pred delta 对 real delta 缩放系数。 | 接近 1 好 | 反映整体缩放偏差。 |
| `delta_slope` / `delta_intercept` / `delta_r2` | Cell-Eval+ delta | 带截距线性拟合，检查缩放、系统偏移和解释度。 | slope 接近 1，intercept 接近 0，R2 高好 | 对模型是否只预测均值偏移有帮助。 |
| `sign_match_real_topK` | Cell-Eval+ delta | real top-K effect genes 的 up/down 方向是否一致。 | 高好 | 比全基因 sign match 更稳。 |
| `sign_match_rate` | Cell-Eval+ delta | 全基因方向一致性。 | 高好但仅诊断 | 容易被弱变化基因稀释。 |

解释重点：

```text
pearson_delta 高但 delta_norm_ratio 低：方向对，但效应强度偏弱。
pearson_delta 高但 sign_match_real_topK 低：整体趋势对，但关键 effect genes 方向有问题。
spearman_delta 高但 Pearson 低：排序对，但幅度/线性缩放有偏差。
```

## 4. DEG Recovery 层

目标：评估模型是否恢复真实差异表达基因及其效应方向和排序。

### 4.1 Cell-Eval 已覆盖

| 指标 | 来源 | 反映的问题 | 方向 | 备注 |
|---|---|---|---|---|
| `overlap_at_50/100/200/500` | Cell-Eval | pred top-K DEG 与 real top-K DEG 的重叠。 | 高好 | 主 DEG recovery 指标。 |
| `overlap_at_N` | Cell-Eval | 按 real 显著 DEG 数量 N 的 overlap。 | 高好 | 适合不同 condition DE 数量不同的情况。 |
| `precision_at_50/100/200/500` | Cell-Eval | pred top-K 中有多少是真实 top-K DEG。 | 高好 | 当 K 固定时与 overlap 解释接近。 |
| `precision_at_N` | Cell-Eval | N 口径下的 precision。 | 高好 | 需要看 N 定义。 |
| `de_direction_match` | Cell-Eval | DE gene 的方向一致性。 | 高好 | 只在候选 DEG 上解释。 |
| `de_spearman_sig` | Cell-Eval | 显著 DEG 的排序相关。 | 高好 | 受显著性集合影响。 |
| `de_spearman_lfc_sig` | Cell-Eval | 显著 DEG 的 logFC 排序相关。 | 高好 | 更偏 effect-size ranking。 |
| `de_sig_genes_recall` | Cell-Eval | 真实显著 DE gene 被预测找回比例。 | 高好 | 受 p-value/FDR 和 cell number 影响。 |
| `pr_auc` | Cell-Eval | 用 predicted DE 排名识别真实 DE gene 的 PR-AUC。 | 高好 | 类别不均衡时比 ROC 更有解释力。 |
| `roc_auc` | Cell-Eval | 用 predicted DE 排名识别真实 DE gene 的 ROC-AUC。 | 高好 | 类别极不均衡时可能偏乐观。 |
| `de_nsig_counts_real/pred` | Cell-Eval | real/pred 显著 DEG 数量。 | 诊断 | 判断模型是否过度/不足地产生 DE。 |

### 4.2 Cell-Eval+ 当前新增

Cell-Eval+ 不重新跑 DE，而是复用已完成 full cell-eval 的 per-context `*_pred_de.csv` / `*_real_de.csv`，合并后计算：

| 指标 | 来源 | 反映的问题 | 方向 | 备注 |
|---|---|---|---|---|
| `recovery_at_N_real` | Cell-Eval+ DE recovery | pred top N_real 是否找回 real top N_real。 | 高好 | 替代旧的 precision/recall@N_real 重复表达。 |
| `signed_recovery_at_50/100/200` | Cell-Eval+ DE recovery | top-K overlap 同时要求 logFC 方向正确。 | 高好 | 比只看 overlap 更严格。 |
| `signed_recovery_at_N_real` | Cell-Eval+ DE recovery | N_real 口径下同时要求 gene overlap 和方向正确。 | 高好 | 推荐主指标。 |
| `directionality_among_recovered_at_K` | Cell-Eval+ DE recovery | 已找回 gene 中方向正确比例。 | 高好但辅助 | 单独看会偏乐观，因为只看 overlap 内。 |
| `spearman_lfc_all` | Cell-Eval+ DE recovery | 全 gene logFC 排序一致性。 | 高好 | 减少 FDR 阈值影响。 |
| `cosine_logfc_all` | Cell-Eval+ DE recovery | logFC 向量方向一致性。 | 高好 | 反映整体 effect-size 方向。 |
| `spearman_lfc_real_top_N` | Cell-Eval+ DE recovery | real top N_real genes 上 effect-size ranking 是否一致。 | 高好 | 聚焦真实重要 genes。 |
| `directionality_agreement_real_top_N` | Cell-Eval+ DE recovery | real top N_real genes 上 up/down 是否一致。 | 高好 | 比 recovered-only direction 更严格。 |

解释重点：

```text
Overlap 高但 signed_recovery 低：找到了相同 genes，但方向错。
PR-AUC 高但 spearman_lfc_all 低：显著性识别还行，但 effect size 排序差。
de_nsig_counts_pred 远大于 real：模型可能产生过多假阳性 DE。
de_nsig_counts_pred 远小于 real：模型可能 under-response。
```

注意：p-value/FDR 相关指标强烈受每个 condition 的 cell number 影响，Parse-PBMC celltype 测试集细胞数差异很大，因此最终主表更推荐 effect-size ranking 和 signed recovery，并把 p-value heavy 指标作为辅助。

## 5. Distribution Recovery 层

目标：评估模型是否恢复真实单细胞分布，而不只是恢复均值。

当前 Cell-Eval+ 使用 frozen evaluation PCA。Parse-PBMC donor 和 celltype 各有一套 PCA 模板，均从原始 processed HVG input 中构建，不用任何模型预测 fit PCA。

| 指标 | 来源 | 反映的问题 | 方向 | 备注 |
|---|---|---|---|---|
| `energy_distance_pca` | Cell-Eval+ distribution | pred 与 real 在 PCA 空间中的整体分布距离。 | 低好 | 采样计算，避免全量 O(N^2)。 |
| `mmd_rbf_pca` | Cell-Eval+ distribution | RBF kernel MMD，比较两个分布是否一致。 | 低好 | MMD gamma 已 frozen。 |
| `sliced_wasserstein_pca` | Cell-Eval+ distribution | 多投影 Wasserstein 距离，衡量分布形状差异。 | 低好 | 对分布位移/形状敏感。 |
| `covariance_corr_pca` | Cell-Eval+ distribution | pred/real PCA covariance 结构相关。 | 高好 | 看细胞间变异结构是否恢复。 |
| `pc_variance_corr` | Cell-Eval+ distribution | 各 PC 方差模式是否一致。 | 高好 | 分布方差结构诊断。 |
| `pc_variance_l1` | Cell-Eval+ distribution | PC 方差绝对差异。 | 低好 | 辅助方差指标。 |
| `pc_variance_ratio_mean` | Cell-Eval+ distribution | pred/real PC 方差比例均值。 | 接近 1 好 | 判断过度收缩或过度扩散。 |
| `nn_mixing_fraction` | Cell-Eval+ distribution | pred/real cells 在局部邻域中是否混合。 | 接近 0.5 更好 | 与采样和 k 有关。 |
| `energy_distance_pca_relative_gain_vs_control` | Cell-Eval+ distribution | 相比 control baseline，预测是否更接近 real treated。 | 高好 | 正值表示优于 control。 |
| `mmd_rbf_pca_relative_gain_vs_control` | Cell-Eval+ distribution | MMD 相对 control 的改进。 | 高好 | 推荐辅助解释。 |
| `sliced_wasserstein_pca_relative_gain_vs_control` | Cell-Eval+ distribution | Wasserstein 相对 control 的改进。 | 高好 | 推荐辅助解释。 |
| `cluster_abundance_l1/js` | Cell-Eval+ distribution | 预测/真实在局部分群中的 abundance 差异。 | 低好 | 当前是 diagnostic，不作为主排名，因为 clusters 不是全局 frozen。 |
| `clustering_agreement` | Cell-Eval | 聚类一致性。 | 高好 | Cell-Eval 已覆盖，作为辅助。 |

解释重点：

```text
Delta 指标好但 distribution 距离差：模型恢复了均值，但没有恢复单细胞异质性。
energy/MMD/Wasserstein 都差：整体分布偏离明显。
covariance_corr_pca 差：模型可能把细胞状态方差结构压平或扭曲。
relative_gain_vs_control <= 0：预测甚至没有比 untreated/control 更接近真实 treated。
```

## 6. Robustness / Aggregation 层

目标：避免大细胞数 context 或大 perturbation group 主导结论。

Parse-PBMC 尤其需要注意：celltype test 中不同 celltype 的细胞数差异很大，不建议把每个 cell 当独立重复做主表。

推荐聚合顺序：

```text
per context x cytokine
-> per cytokine macro average
-> per held-out context macro average
-> task-level macro average + bootstrap CI
```

| 汇总指标 | 反映的问题 | 推荐用途 |
|---|---|---|
| condition macro mean | 每个 context x perturbation 权重相等。 | 主表。 |
| context macro mean | 每个 held-out donor/celltype 权重相等。 | zero-shot 泛化主表。 |
| median | 对 outlier 稳健。 | 辅助。 |
| worst-context | 暴露模型失败模式。 | 必须报告。 |
| bootstrap 95% CI | 反映 context/condition 不确定性。 | 模型横向比较。 |
| paired model difference | 同一 context 上比较模型差值。 | 比直接比均值更稳。 |
| cell-count weighted mean | 随机抽测试细胞的平均表现。 | supplementary，不作为 zero-shot 主结论。 |

解释重点：

```text
如果 macro mean 差但 weighted mean 好，说明模型主要在大 celltype 上表现好。
如果 mean 好但 worst-context 很差，说明模型泛化不稳定。
```

## 7. Context-Specific Interaction 层, 后续建议

当前还未作为主脚本实现，但对解释 baseline 很重要。

目标：判断模型是否只是学到了 perturbation mean 或 context mean，而没有学到 context-specific modulation。

建议形式：

```text
delta(context, perturbation)
- mean_context delta(context, perturbation)
- mean_perturbation delta(context, perturbation)
```

可回答的问题：

```text
模型是否比 perturbation mean baseline 更能恢复特定 donor/celltype 下的响应差异？
celltype zero-shot 上模型不优于 baseline，是因为 split 太难，还是模型只学到平均扰动效应？
```

优先级：P1。

## 8. Biological Mechanism 层, 后续可选

这些指标更偏生物解释，不建议在当前主表中和模型基础性能混在一起。

| 指标 | 反映的问题 | 状态 | 难度 |
|---|---|---|---|
| preranked GSEA | pred/real logFC 排名对应的通路富集是否一致。 | 尚未实现 | 中 |
| pathway NES correlation | 通路层 effect size 是否一致。 | 尚未实现 | 中 |
| pathway direction agreement | 通路激活/抑制方向是否一致。 | 尚未实现 | 中 |
| significant pathway overlap | 显著通路集合是否重叠。 | 尚未实现 | 中 |
| EC50 | 多剂量 drug response 曲线是否能估计。 | Tahoe 特异，尚未实现 | 高 |

## 9. Uncertainty / Risk 层, 后续可选

| 指标 | 反映的问题 | 当前限制 |
|---|---|---|
| proper uncertainty loss | 模型 uncertainty 是否校准。 | 需要模型输出 uncertainty。 |
| risk-coverage error | 高置信预测是否更可靠。 | 需要 ensemble/dropout/多 seed 或显式 uncertainty。 |

当前 State/CellFlow 标准单次预测不足以严格计算这些指标。

## 10. 当前正在运行的 Cell-Eval+ 模块

当前 Parse-PBMC completed cell-eval plus 批任务针对以下模型/任务运行：

```text
State ST+HVG donor / celltype
CellFlow donor / celltype
perturbation_mean_baseline donor / celltype
context_mean_baseline donor / celltype
```

每个 pair 默认运行：

```text
delta/global effect 扩展指标
-> distribution metrics with frozen PCA
-> DE recovery metrics from merged per-context DE CSV
```

任务分组规则：

| 任务 | full adata 分组 | control 匹配 |
|---|---|---|
| donor zero-shot | `donor,cytokine` | `donor` |
| celltype zero-shot | `cell_type,cytokine` | `cell_type` |

对应脚本：

```text
/data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh
/data/zyfeng/State/Script/compute_cell_eval_plus_delta_metrics.py
/data/zyfeng/State/Script/compute_cell_eval_plus_distribution_metrics.py
/data/zyfeng/State/Script/compute_cell_eval_plus_de_recovery_metrics.py
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/run_from_manifest_sequential.sh
```

输出目录：

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/<model>/<task>/
```

## 11. 推荐最终主表指标

建议主表不要堆满所有指标，而是每层选少数关键指标：

```text
discrimination_score_cosine
pearson_delta
spearman_delta
delta_cosine_similarity
log2_delta_norm_ratio
delta_slope
sign_match_real_topK
overlap_at_100
signed_recovery_at_100
recovery_at_N_real
signed_recovery_at_N_real
pr_auc, auxiliary
energy_distance_pca
mmd_rbf_pca
sliced_wasserstein_pca
covariance_corr_pca
relative_gain_vs_control
context macro mean
worst-context
bootstrap 95% CI
```

辅助表保留：

```text
mse / mae
mse_delta / mae_delta
roc_auc
de_sig_genes_recall
de_nsig_counts_real/pred
cluster_abundance_l1/js
native-space model-specific results
```

## 12. 解释模型差异时的建议顺序

建议按下面顺序读结果：

```text
1. PDS / discrimination_score_cosine：模型是否识别对 perturbation identity。
2. pearson_delta + spearman_delta + delta_cosine：平均效应是否恢复。
3. log2_delta_norm_ratio + delta_slope：是否 under-response / over-response。
4. overlap/signed_recovery/PR-AUC：DEG 是否恢复，方向是否正确。
5. distribution metrics：是否恢复单细胞分布而非只恢复均值。
6. context macro / worst-context：zero-shot 泛化是否稳定。
7. 与 baseline 差值：模型是否学到超过 mean baseline 的 context-specific response。
```

