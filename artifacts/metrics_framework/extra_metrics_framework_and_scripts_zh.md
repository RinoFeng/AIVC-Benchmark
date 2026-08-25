# Virtual cell benchmark 额外指标框架与脚本说明

创建时间：2026-08-12  
修订时间：2026-08-13

适用任务：Parse-PBMC unseen donor / unseen celltype，Tahoe unseen cell line，以及后续 State ST+HVG、State ST+SE、CellFlow、PerturbDiff、Stack、mean baselines 的横向比较。

核心原则：不要继续堆指标，而是按模型能力分层解释，并把可比性规则固定下来。

```text
Perturbation identification
-> Global effect reconstruction
-> DEG recovery
-> Distribution recovery
-> Biological mechanism
-> Robustness / uncertainty
```

本轮修订吸收了 2026-08-13 的指标讨论意见，重点改动是：

| 改动 | 处理方式 |
|---|---|
| 跨模型必须固定 gene space | 新增 `--gene-list`，输出 `evaluation_gene_space`、`n_eval_genes`、`gene_list_hash`。 |
| ST+HVG / ST+SE / CellFlow 的 native-space 比较容易混淆 | 主表推荐 common-space；native-space 只作为模型原生配置补充。 |
| `precision_at_N_real` / `recall_at_N_real` 信息重复 | 新脚本统一为 `recovery_at_N_real`，旧列名只保留 deprecated alias。 |
| directionality 只在 overlap gene 上算会偏乐观 | 新增 `signed_recovery_at_K` 和 `signed_recovery_at_N_real`。 |
| Delta norm ratio 对弱 response 不稳定 | 新增 `log2_delta_norm_ratio`、`norm_ratio_valid`、`delta_slope/intercept/R2`。 |
| sign match 全基因容易被无变化基因稀释 | 新增 `sign_match_real_topK` 和 threshold 版本。 |
| Distribution PCA 不能每个模型单独 fit | distribution 脚本支持 `--pca-model-out` 和 `--pca-model-in`。 |
| MMD bandwidth 不能每个模型不同 | distribution 脚本支持 `--mmd-gamma` 和 `--mmd-gamma-out`。 |
| cluster abundance 需要 frozen clusters | 当前 KMeans abundance 只作为 diagnostic，不作为主排名。 |
| DE p-value 受细胞数影响很大 | 当前脚本复用 cell-eval DE CSV；严格 benchmark 后续需要 equal-cell repeated DE。 |

## 1. 强制可比性规范

### 1.1 Common-space 与 native-space

主表推荐使用 common-space benchmark。

```text
同一任务、同一批模型
-> 先确定共同 evaluation gene list
-> 所有模型的 adata_pred / adata_real 按这个 gene list 对齐
-> 所有 delta / distribution / DE-recovery 扩展指标都使用同一 gene list
```

原因：如果 ST+SE 输出 protein-coding space，ST+HVG 输出 2000 HVG，CellFlow 使用另一套 HVG，那么 native-space 指标不能直接解释为模型能力差异。它同时混入了 gene space、预处理和模型结构差异。

建议报告方式：

| 比较类型 | 用途 | 是否主表 |
|---|---|---|
| common 2000 HVG | 公平横向比较模型效果 | 是 |
| common protein-coding intersection | 若所有模型都能输出 protein-space，可作为补充 | 可选 |
| native model output | 体现完整原生配置性能 | 只做补充 |

每个扩展指标输出必须记录：

```text
evaluation_gene_space
n_eval_genes
gene_list_hash
```

### 1.2 Grouping 规则

Parse-PBMC donor zero-shot 的评估单位建议是：

```text
donor task: donor x cytokine
celltype task: cell_type x cytokine
```

如果已经把每个 donor 或 celltype 拆成单独 `adata_pred/adata_real`，则每个文件内可以只按 cytokine 分组：

```text
GROUP_COLS=cytokine
CONTROL_GROUP_COLS=空
```

如果使用 full combined adata，则必须把 held-out context 写入分组：

```text
donor full combined: GROUP_COLS=donor,cytokine ; CONTROL_GROUP_COLS=donor
celltype full combined: GROUP_COLS=cell_type,cytokine ; CONTROL_GROUP_COLS=cell_type
```

这样 delta 和 distribution 中 control response 会使用同 context 的 PBS control，而不是跨 donor 或跨 celltype 混合。

Tahoe unseen cell line 推荐：

```text
split by cell_name: GROUP_COLS=drugname_drugconc ; 每个 cell_name 单独文件
full combined: GROUP_COLS=cell_name,drugname_drugconc ; CONTROL_GROUP_COLS=cell_name
```

### 1.3 Frozen Evaluation PCA

Distribution 指标必须使用固定 evaluation PCA。

推荐流程：

```text
1. 从原始/processed evaluation input h5ad 中按任务 split 选 reference cells。
2. 保存 eval_pca.joblib。
3. 后续所有模型使用 --pca-model-in 读取同一个 PCA。
4. MMD gamma 同样保存并复用。
```

不推荐每个模型单独 fit PCA，也不推荐用 `adata_pred` fit PCA。否则 `energy_distance_pca`、`mmd_rbf_pca`、`sliced_wasserstein_pca`、`covariance_corr_pca` 处在不同坐标系，横向比较不严格。

Parse-PBMC 当前使用：

```text
/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad
```

reference policy：

```text
train_all_plus_target_controls
```

含义：

```text
train context: 使用全部 cells
val/test context: 只使用 PBS/control cells
```

这样 PCA 模板不使用模型预测，也不使用 held-out context 的 treated cells。

当前 distribution 脚本支持：

```text
--pca-model-out /path/eval_pca.joblib
--pca-model-in /path/eval_pca.joblib
--mmd-gamma-out /path/mmd_gamma.json
--mmd-gamma 0.0023
```

已生成的 Parse-PBMC 模板：

| 任务 | PCA 模板 | MMD gamma | gene list | 说明 |
|---|---|---:|---|---|
| donor zero-shot | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/eval_pca.joblib` | `0.0035575852582500666` | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/pca_eval_genes.txt` | 50 PCs，50k reference cells，解释方差和 0.4572。 |
| celltype zero-shot | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/eval_pca.joblib` | `0.003854921888775256` | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/pca_eval_genes.txt` | 50 PCs，50k reference cells，解释方差和 0.4259。 |

生成脚本：

```text
/data/zyfeng/State/Script/fit_frozen_eval_pca_from_h5ad.py
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/fit_parse_pbmc_frozen_pca_templates.sh
```

### 1.4 DE 指标口径

Cell-Eval full 的 DE 指标已经可用，但需要明确其口径：

| 项目 | 当前状态 |
|---|---|
| DE 计算来源 | cell-eval full 输出的 `pred_de.csv` / `real_de.csv`。 |
| 扩展 DE 脚本 | 只复用已有 DE CSV，不重新计算 DE。 |
| 严格 equal-cell DE | 暂未实现。 |
| 细胞数影响 | p-value、FDR、PR-AUC、ROC-AUC 会明显受每个 condition 的 cell number 影响。 |
| 更稳主指标 | effect-size ranking 指标优先于纯显著性指标。 |

因此最终报告中，DE 指标应分层解释：

| 层级 | 指标 | 推荐地位 |
|---|---|---|
| effect-size recovery | `overlap_at_100`、`signed_recovery_at_100`、`recovery_at_N_real`、`cosine_logfc_all`、`spearman_lfc_all` | 主指标 |
| significance recovery | `pr_auc`、`roc_auc`、`de_sig_genes_recall` | 辅助指标 |
| p-value heavy metrics | full DE based metrics | 需要注明受 cell number 影响 |

## 2. 指标分层与当前覆盖状态

| 能力层 | 指标 | 当前状态 | 主/辅 | 计算难度 | 说明 |
|---|---|---|---|---|---|
| Perturbation identity | Perturbation Discrimination Score / `discrimination_score_l1/l2/cosine` | cell-eval 已覆盖 | 主指标 | 中 | 判断预测 response 在真实 perturbation response 库中是否最像正确扰动。Top-k retrieval 与它信息高度重叠，除非要做 top-5/top-10 检索，否则不单独作为主指标。 |
| Global effect | `pearson_delta` | cell-eval 已覆盖 | 主指标 | 低 | 评价 predicted delta 与 real delta 的线性一致性。 |
| Global effect | `mse`, `mae`, `mse_delta`, `mae_delta` | cell-eval 已覆盖 | 辅指标 | 低 | 绝对误差，容易受表达尺度影响，但能反映 fidelity。 |
| Global effect | `spearman_delta`, `delta_cosine_similarity`, `log2_delta_norm_ratio`, `delta_slope/intercept/R2`, `sign_match_real_topK` | 新脚本覆盖 | 主/辅 | 低-中 | 补充 Pearson 不看排序、方向、强度缩放的问题。 |
| DEG recovery | `overlap_at_50/100/200/N`, `precision_at_50/100/200/N`, `de_direction_match`, `pr_auc`, `roc_auc`, `de_spearman_lfc_sig` | cell-eval 已覆盖 | 主/辅 | 高 | full cell-eval 的耗时主要在 DE。 |
| DEG recovery | `recovery_at_N_real`, `signed_recovery_at_100`, `signed_recovery_at_N_real`, `cosine_logfc_all`, `spearman_lfc_all`, `spearman_lfc_real_top_N` | 新脚本覆盖 | 主指标 | 低，前提是已有 DE CSV | 直接复用 cell-eval 输出的 `pred_de.csv/real_de.csv`，避免重复跑 DE。 |
| Distribution | `energy_distance_pca`, `mmd_rbf_pca`, `sliced_wasserstein_pca`, `covariance_corr_pca`, `nn_mixing_fraction`, PC variance metrics, relative gain vs control | 已有脚本覆盖并修订 | 辅/主取决于任务 | 中-高 | 基于固定 evaluation PCA；采样计算，避免全量 O(N^2)。 |
| Distribution diagnostic | `cluster_abundance_l1/js` | 已有脚本覆盖 | 诊断 | 中 | 当前是每个 group 内 KMeans，不是 frozen clusters。不能作为主排行榜。 |
| Visualization | UMAP | 尚未写入主脚本 | 辅 | 中 | 建议只用于展示，不作为主排行榜。需要固定 reference、seed、subsample。 |
| Context interaction | context-specific response ranking / context interaction delta | 尚未实现 | 扩展 | 中 | 用于判断模型是否只学到 perturbation mean，而没有学到 context-specific modulation。 |
| Biological mechanism | preranked GSEA、通路 NES、一致性、方向、显著性 | 尚未实现 | 扩展 | 中 | 需要 gene symbol、通路库、排名规则。建议基于 real/pred logFC 排名做。 |
| Dose-response | EC50 | 尚未实现 | Tahoe/药物特异扩展 | 高 | 需要同药物多剂量可靠覆盖；当前 Tahoe 有 dose 信息但需要整理 dose grid。 |
| Robustness | context macro、worst-context、bootstrap CI、paired model difference | 部分已有总结脚本覆盖 | 主汇总 | 低-中 | 应作为最终模型比较的 aggregation 规则。 |
| Uncertainty | Proper uncertainty loss、risk-coverage error | 尚未实现 | 扩展 | 高 | 需要模型输出 uncertainty 或 ensemble/dropout 多次预测。当前 State/CellFlow 标准输出不够。 |

## 3. Cell-Eval 已完成/已覆盖的内容

从当前 `cell-eval` 输出列看，已经包含：

```text
overlap_at_N
overlap_at_50 / 100 / 200 / 500
precision_at_N
precision_at_50 / 100 / 200 / 500
de_spearman_sig
de_direction_match
de_spearman_lfc_sig
de_sig_genes_recall
de_nsig_counts_real / pred
pr_auc
roc_auc
pearson_delta
mse / mae
mse_delta / mae_delta
discrimination_score_l1 / l2 / cosine
pearson_edistance
clustering_agreement
```

以下不需要重写：

```text
PDS / perturbation discrimination
Pearson_delta
MSE / MAE
基本 DEG overlap / precision / PR-AUC / ROC-AUC / directionality
```

但 cell-eval full profile 慢，因为它会为 pred/real/control 的每个 condition 计算 DE。Parse-PBMC 和 Tahoe 的大规模任务应尽量：

```text
先跑 cell-eval full 生成 pred_de.csv / real_de.csv
后续扩展 DEG 指标直接复用 DE CSV
不要重复跑 DE
```

## 4. 新增脚本

### 4.1 Delta/global effect 扩展指标

脚本：

```text
/data/zyfeng/State/Script/compute_cell_eval_plus_delta_metrics.py
```

输入：

```text
adata_pred.h5ad
adata_real.h5ad
可选 common gene list
```

输出：

```text
cell_eval_plus_delta_metrics.csv
cell_eval_plus_delta_summary.json
cell_eval_plus_delta_group_counts.csv
```

关键新增参数：

| 参数 | 作用 |
|---|---|
| `--gene-list` | 固定 evaluation gene space。 |
| `--sign-top-k` | 在 real absolute delta top-K genes 上计算方向一致性，默认 100。 |
| `--sign-real-threshold` | 只在 real delta 超过阈值的 genes 上计算方向一致性。 |
| `--norm-eps` | `log2_delta_norm_ratio` 的稳定项。 |
| `--min-real-delta-norm` | 标记 weak response 中 norm ratio 是否可靠。 |

指标：

| 指标 | 目的 | 方向 |
|---|---|---|
| `pearson_delta` | delta 线性一致性 | 高好 |
| `spearman_delta` | delta gene ranking 一致性 | 高好 |
| `delta_cosine_similarity` | delta 向量方向一致性 | 高好 |
| `delta_norm_ratio` | 预测扰动强度是否 under/over response | 接近 1 好，但弱 response 不稳定 |
| `log2_delta_norm_ratio` | 对称表示强度偏差 | 接近 0 好 |
| `norm_ratio_valid` | real delta norm 是否足够解释 norm ratio | True 更可靠 |
| `delta_slope_origin` | 过原点的 pred delta 对 real delta 缩放 | 接近 1 好 |
| `delta_slope` | 带 intercept 的 OLS slope | 接近 1 好 |
| `delta_intercept` | 系统性表达偏移 | 接近 0 好 |
| `delta_r2` | OLS 解释度 | 高好 |
| `sign_match_rate` | 全基因 up/down 方向一致性 | 诊断，容易被弱变化基因稀释 |
| `sign_match_real_topK` | real top-K effect genes 的方向一致性 | 高好 |
| `mse_delta`, `mae_delta` | delta 数值误差 | 低好 |

Parse-PBMC donor/celltype 示例：

```bash
conda run --no-capture-output -n state_env python /data/zyfeng/State/Script/compute_cell_eval_plus_delta_metrics.py \
  --adata-pred /path/to/adata_pred.h5ad \
  --adata-real /path/to/adata_real.h5ad \
  --outdir /path/to/out_delta \
  --pert-col cytokine \
  --control-pert PBS \
  --group-cols cytokine \
  --gene-list /path/to/common_2000hvg_gene_list.txt
```

如果使用 full combined donor adata：

```bash
--group-cols donor,cytokine \
--control-group-cols donor
```

如果使用 full combined celltype adata：

```bash
--group-cols cell_type,cytokine \
--control-group-cols cell_type
```

计算难度：低到中。脚本只计算 group mean 和 delta，不跑 DE。

### 4.2 DE recovery 扩展指标

脚本：

```text
/data/zyfeng/State/Script/compute_cell_eval_plus_de_recovery_metrics.py
```

输入：

```text
pred_de.csv
real_de.csv
可选 common gene list
```

输出：

```text
cell_eval_plus_de_recovery_metrics.csv
cell_eval_plus_de_recovery_summary.json
```

关键新增参数：

| 参数 | 作用 |
|---|---|
| `--gene-list` | 固定 DE recovery 的 gene universe。 |
| `--fdr-threshold` | real/pred significant DE 判定阈值，默认 0.05。 |
| `--min-abs-logfc` | 最小 effect-size 阈值，默认 0。 |
| `--top-ks` | 固定 top-K recovery，默认 50,100,200。 |

新增或细化指标：

| 指标 | 目的 | 方向 |
|---|---|---|
| `recovery_at_N_real` | pred top N_real 是否找回 real top N_real | 高好 |
| `signed_recovery_at_50/100/200` | 同时要求基因 overlap 和 logFC 方向正确 | 高好 |
| `signed_recovery_at_N_real` | N_real 口径下的 signed recovery | 高好 |
| `directionality_among_recovered_at_K` | 只在 recovered genes 中看方向 | 辅助，单独看会偏乐观 |
| `spearman_lfc_all` | 全基因 logFC ranking 一致性 | 高好 |
| `cosine_logfc_all` | logFC 向量方向一致性 | 高好 |
| `spearman_lfc_real_top_N` | real top N_real genes 上的 effect-size ranking | 高好 |
| `directionality_agreement_real_top_N` | real top N_real genes 上的方向一致性 | 高好 |

注意：

```text
precision_at_N_real_deprecated 和 recall_at_N_real_deprecated 只是为了兼容旧结果。
当 K=N_real 时，precision 和 recall 都等于 overlap / N_real，本质就是 recovery_at_N_real。
后续主表不要再同时报告这三个列。
```

示例：

```bash
conda run --no-capture-output -n state_env python /data/zyfeng/State/Script/compute_cell_eval_plus_de_recovery_metrics.py \
  --pred-de /path/to/pred_de.csv \
  --real-de /path/to/real_de.csv \
  --outdir /path/to/out_de_recovery \
  --fdr-threshold 0.05 \
  --min-abs-logfc 0.0 \
  --top-ks 50,100,200 \
  --gene-list /path/to/common_2000hvg_gene_list.txt
```

计算难度：低，前提是已有 `pred_de.csv/real_de.csv`。这个脚本不重新跑 DE。

### 4.3 分布指标

脚本：

```text
/data/zyfeng/State/Script/compute_cell_eval_plus_distribution_metrics.py
```

指标：

```text
energy_distance_pca
mmd_rbf_pca
sliced_wasserstein_pca
covariance_corr_pca
nn_mixing_fraction
pc_variance_corr
pc_variance_l1
pc_variance_ratio_mean
energy_distance_pca_relative_gain_vs_control
mmd_rbf_pca_relative_gain_vs_control
sliced_wasserstein_pca_relative_gain_vs_control
cluster_abundance_l1/js diagnostic
```

关键参数：

| 参数 | 作用 |
|---|---|
| `--gene-list` | 固定 gene space。 |
| `--pca-model-out` | 第一次 fit 后保存 frozen evaluation PCA。 |
| `--pca-model-in` | 后续模型读取同一 PCA。 |
| `--mmd-gamma-out` | 保存 MMD bandwidth。 |
| `--mmd-gamma` | 后续模型复用同一 bandwidth。 |
| `--control-group-cols` | 匹配 real control，用于 relative gain vs control。 |
| `--max-cells-per-group` | 每个 group 平衡抽样上限。 |
| `--mmd-subsample` | pairwise MMD 的抽样上限。 |
| `--n-sliced-projections` | sliced Wasserstein 的固定投影数量。 |

第一次拟合 PCA 和 MMD gamma 示例：

```bash
conda run --no-capture-output -n state_env python /data/zyfeng/State/Script/compute_cell_eval_plus_distribution_metrics.py \
  --adata-pred /path/to/reference_model/adata_pred.h5ad \
  --adata-real /path/to/reference_model/adata_real.h5ad \
  --outdir /path/to/out_distribution_reference \
  --pert-col cytokine \
  --control-pert PBS \
  --group-cols cytokine \
  --gene-list /path/to/common_2000hvg_gene_list.txt \
  --max-cells-per-group 1000 \
  --max-pca-fit-cells 50000 \
  --mmd-subsample 1000 \
  --n-pcs 50 \
  --n-sliced-projections 128 \
  --pca-model-out /path/to/frozen_eval_pca.joblib \
  --mmd-gamma-out /path/to/frozen_mmd_gamma.json
```

后续模型复用：

```bash
conda run --no-capture-output -n state_env python /data/zyfeng/State/Script/compute_cell_eval_plus_distribution_metrics.py \
  --adata-pred /path/to/model/adata_pred.h5ad \
  --adata-real /path/to/model/adata_real.h5ad \
  --outdir /path/to/out_distribution_model \
  --pert-col cytokine \
  --control-pert PBS \
  --group-cols cytokine \
  --gene-list /path/to/common_2000hvg_gene_list.txt \
  --pca-model-in /path/to/frozen_eval_pca.joblib \
  --mmd-gamma 0.0023 \
  --max-cells-per-group 1000 \
  --mmd-subsample 1000 \
  --n-sliced-projections 128
```

计算难度：中到高。主要慢在 pairwise distance 类指标：

```text
energy_distance_pca
mmd_rbf_pca
sliced_wasserstein_pca
nn_mixing_fraction
```

建议默认 `max-cells-per-group=1000`，如果 context 很多或机器繁忙，可以降到 300 到 500。

### 4.4 通用 wrapper

脚本：

```text
/data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh
```

功能：对一个 `adata_pred/adata_real` pair 串行运行：

```text
delta metrics
distribution metrics
DE recovery metrics, if PRED_DE/REAL_DE are provided
```

常用环境变量：

| 变量 | 作用 |
|---|---|
| `ADATA_PRED` | predicted AnnData。 |
| `ADATA_REAL` | real AnnData。 |
| `OUTDIR` | 输出目录。 |
| `PERT_COL` | perturbation 列。Parse-PBMC 为 `cytokine`，Tahoe 常为 `drugname_drugconc`。 |
| `CONTROL_PERT` | control perturbation。Parse-PBMC 为 `PBS`。 |
| `GROUP_COLS` | 分组列。 |
| `CONTROL_GROUP_COLS` | control 匹配列。 |
| `GENE_LIST` | common evaluation gene list。 |
| `PCA_MODEL_IN` | 复用 frozen PCA。 |
| `PCA_MODEL_OUT` | 保存 frozen PCA。 |
| `MMD_GAMMA` | 复用固定 MMD gamma。 |
| `MMD_GAMMA_OUT` | 保存 MMD gamma。 |
| `PRED_DE` / `REAL_DE` | 已有 cell-eval DE CSV。 |
| `RUN_DELTA` / `RUN_DISTRIBUTION` / `RUN_DE_RECOVERY` | 控制是否运行对应模块。 |
| `PARSE_PBMC_TEMPLATE_TASK` | 自动接入 Parse-PBMC frozen PCA 模板。可选 `donor` 或 `celltype`。 |
| `PARSE_PBMC_ADATA_LAYOUT` | `split` 或 `full`。`full` 会自动设置 donor/celltype-aware grouping。 |
| `PARSE_PBMC_TEMPLATE_ROOT` | frozen PCA 模板根目录，默认 `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates`。 |

示例：Parse-PBMC donor 拆分后 adata，只跑 delta 和 distribution，不跑 DE recovery：

```bash
ADATA_PRED=/path/to/adata_pred.h5ad \
ADATA_REAL=/path/to/adata_real.h5ad \
OUTDIR=/path/to/cell_eval_plus_out \
PERT_COL=cytokine \
CONTROL_PERT=PBS \
PARSE_PBMC_TEMPLATE_TASK=donor \
PARSE_PBMC_ADATA_LAYOUT=split \
RUN_DE_RECOVERY=0 \
MAX_CELLS_PER_GROUP_DIST=1000 \
MMD_SUBSAMPLE=1000 \
nohup bash /data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh \
  > /path/to/cell_eval_plus_out.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

上面会自动填入：

```text
GENE_LIST=/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/pca_eval_genes.txt
PCA_MODEL_IN=/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/eval_pca.joblib
MMD_GAMMA=0.0035575852582500666
```

示例：Parse-PBMC celltype full combined adata：

```bash
ADATA_PRED=/path/to/full_celltype_adata_pred.h5ad \
ADATA_REAL=/path/to/full_celltype_adata_real.h5ad \
OUTDIR=/path/to/celltype_full_cell_eval_plus_out \
PERT_COL=cytokine \
CONTROL_PERT=PBS \
PARSE_PBMC_TEMPLATE_TASK=celltype \
PARSE_PBMC_ADATA_LAYOUT=full \
RUN_DE_RECOVERY=0 \
MAX_CELLS_PER_GROUP_DIST=1000 \
MMD_SUBSAMPLE=1000 \
nohup bash /data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh \
  > /path/to/celltype_full_cell_eval_plus_out.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

上面会自动设置：

```text
GROUP_COLS=cell_type,cytokine
CONTROL_GROUP_COLS=cell_type
GENE_LIST=/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/pca_eval_genes.txt
PCA_MODEL_IN=/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/eval_pca.joblib
MMD_GAMMA=0.003854921888775256
```

示例：已有 DE CSV 后补跑 DE recovery：

```bash
ADATA_PRED=/path/to/adata_pred.h5ad \
ADATA_REAL=/path/to/adata_real.h5ad \
PRED_DE=/path/to/pred_de.csv \
REAL_DE=/path/to/real_de.csv \
OUTDIR=/path/to/cell_eval_plus_out \
PERT_COL=cytokine \
CONTROL_PERT=PBS \
PARSE_PBMC_TEMPLATE_TASK=donor \
PARSE_PBMC_ADATA_LAYOUT=split \
RUN_DELTA=0 \
RUN_DISTRIBUTION=0 \
RUN_DE_RECOVERY=1 \
nohup bash /data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh \
  > /path/to/de_recovery.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## 5. DE 参数需要统一记录

DE 指标最容易因为参数不一致导致模型比较不公平。每次报告必须记录：

| 参数 | 当前建议 |
|---|---|
| DE 方法 | 沿用 cell-eval/pdex 输出；不要混用不同 DE 方法。 |
| FDR 阈值 | 默认 `0.05`。 |
| 最小 logFC 阈值 | 默认 `0.0`；如果要生物更严格，可另报 `abs(logFC)>=0.25`。 |
| gene 排序 | 默认按 `abs(log2_fold_change)` 降序。 |
| N_real | `real_de.csv` 中满足 FDR/logFC 阈值的真实 DE gene 数。 |
| cells per condition | 当前由 pred/real adata 实际细胞数决定。 |
| control cells | 默认使用同 context 的 control；若 context 内 control 不足，才 fallback 到 pooled controls。 |
| strict benchmark | 后续需要 equal-cell repeated subsampling DE。 |

## 6. 推荐聚合与主表

Parse-PBMC 的细胞数量极不均衡，不能把 cell 当独立重复。推荐聚合：

```text
per context x perturbation
-> per perturbation macro average
-> per held-out context macro average
-> task-level macro average and bootstrap CI
```

主表应同时报告：

| 汇总 | 目的 |
|---|---|
| condition macro average | 每个 perturbation 权重相等，避免大 cytokine group 主导。 |
| context macro average | 每个 donor/celltype 权重相等，适合 zero-shot 泛化。 |
| worst-context performance | 暴露模型失败模式。 |
| median | 对 outlier 更稳。 |
| bootstrap 95% CI | 反映 held-out context/perturbation 不确定性。 |
| paired model difference | 同一 context 上比较模型差值，比直接比均值更稳。 |

不建议默认按细胞数加权作为主表。细胞数加权可以作为 supplementary，因为它回答的是“随机抽一个测试细胞的平均表现”，不是“模型对 held-out context 的泛化能力”。

## 7. 推荐最终主表指标

建议最终主表只放少数核心指标，避免维度爆炸：

```text
discrimination_score_cosine
pearson_delta
spearman_delta
delta_cosine_similarity
log2_delta_norm_ratio
delta_slope
sign_match_real_topK
Overlap@100
signed_recovery_at_100
recovery_at_N_real
signed_recovery_at_N_real
PR-AUC, auxiliary
Energy distance PCA
MMD PCA
sliced Wasserstein PCA
covariance_corr_pca
relative gain vs control
context macro mean
worst-context
bootstrap 95% CI
```

辅助或 supplementary：

```text
mse / mae
mse_delta / mae_delta
roc_auc
de_sig_genes_recall
cluster_abundance_l1/js diagnostic
UMAP visualization
native-space model-specific results
```

## 8. 后续暂不实现但建议保留的扩展

### 8.1 Equal-cell repeated DE

严格比较 DE p-value/FDR 指标时，需要对每个 condition 下采样相同 cell number，并重复多次：

```text
real perturbation cells
pred perturbation cells
matched control cells
-> equal n cells per arm
-> repeat seeds
-> aggregate DE recovery mean and CI
```

这是高优先级 P1，因为当前 Parse-PBMC celltype 的测试集细胞数差异很大，直接 full DE 会让大 context 和小 context 的显著性不可完全等价。

### 8.2 Context-specific interaction metric

用于区分模型是否只学到 perturbation mean baseline：

```text
delta(context, perturbation)
- mean_context delta(context, perturbation)
- mean_perturbation delta(context, perturbation)
```

如果模型在 celltype zero-shot 上不优于 baseline，这个指标能判断失败是否来自没有恢复 context-specific modulation。

### 8.3 preranked GSEA / pathway NES

建议基于 `real_de.csv/pred_de.csv` 的 logFC 排名，分别跑 preranked GSEA，然后比较：

```text
NES correlation
pathway direction agreement
significant pathway overlap
pathway-level PR/ROC
```

需要 gene symbol 映射和通路库，例如 MSigDB Hallmark/Reactome/GO。难度中。

### 8.4 EC50

适合 Tahoe 药物多剂量任务。需要同一个 drug 在多个 dose 下的 response 轨迹，不能只依赖当前 cell-eval CSV。难度高。

### 8.5 Uncertainty / risk-coverage

需要模型输出 uncertainty，或者通过 ensemble/dropout/multiple seeds 得到预测分布。当前 State/CellFlow 标准单次预测不够。难度高。

### 8.6 UMAP

用于展示，不建议作为主指标。必须固定 reference、seed、subsample，否则不同模型间不公平。难度中。

## 9. 当前脚本限制

| 脚本 | 当前限制 |
|---|---|
| `compute_cell_eval_plus_delta_metrics.py` | 依赖 pred/real 的 cell 顺序或 group metadata 正确；如果使用 `--gene-list`，要求 pred/real var 顺序可按同一 index 对齐。 |
| `compute_cell_eval_plus_de_recovery_metrics.py` | 不重新计算 DE；所有结果继承 cell-eval DE CSV 的统计口径和细胞数偏差。 |
| `compute_cell_eval_plus_distribution_metrics.py` | `cluster_abundance_l1/js` 当前不是 frozen cluster，只是诊断；pairwise distance 指标会受 sampling cap 影响。 |
| `run_cell_eval_plus_all_for_pair.sh` | 只处理一个 pred/real pair；大规模批量运行建议外层按 model x task x context 写数组任务。 |

## 10. 当前优先级建议

| 优先级 | 工作 |
|---|---|
| P0 | 对所有已完成 adata_pred/adata_real 跑 common 2000 HVG 的 delta + distribution。 |
| P0 | 对已有 cell-eval full 的任务复用 DE CSV 跑 DE recovery。 |
| P0 | 所有模型使用同一 frozen PCA 和 MMD gamma。 |
| P1 | 实现 equal-cell repeated DE，专门处理 Parse-PBMC celltype 细胞数不均衡。 |
| P1 | 实现 context-specific interaction metric，解释模型是否只接近 perturbation/context mean baseline。 |
| P2 | GSEA、EC50、UMAP、uncertainty。 |

## 11. 已完成 Parse-PBMC 任务的批量扩展指标脚本

针对当前已经完成 cell-eval 的任务：

```text
ST+HVG
CellFlow
perturbation mean baseline
context mean baseline
```

以及：

```text
donor zero-shot
celltype zero-shot
```

已整理 manifest 和批量运行脚本：

```text
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/parse_pbmc_completed_pairs.tsv
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/check_manifest_files.sh
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/run_from_manifest_sequential.sh
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/collect_cell_eval_plus_summaries.py
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/README.md
```

检查输入：

```bash
bash /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/check_manifest_files.sh
```

顺序运行全部：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
nohup bash run_from_manifest_sequential.sh \
  > logs/run_all_parse_pbmc_completed_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

只跑 donor：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
TASK_FILTER=donor nohup bash run_from_manifest_sequential.sh \
  > logs/run_donor_parse_pbmc_completed_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

只跑 celltype：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
TASK_FILTER=celltype nohup bash run_from_manifest_sequential.sh \
  > logs/run_celltype_parse_pbmc_completed_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

汇总结果：

```bash
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/collect_cell_eval_plus_summaries.py
```

输出：

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/combined_cell_eval_plus_summary.csv
```

当前这些任务的 DE 明细采用 cell-eval per-context 命名：`<context>_pred_de.csv` 和 `<context>_real_de.csv`。批量脚本会自动合并为标准输入：

```text
de_inputs/merged_pred_de.csv
de_inputs/merged_real_de.csv
```

本批次默认计算：

```text
delta/global effect 扩展指标
distribution metrics with frozen PCA
DE recovery metrics from merged per-context DE CSV
```
