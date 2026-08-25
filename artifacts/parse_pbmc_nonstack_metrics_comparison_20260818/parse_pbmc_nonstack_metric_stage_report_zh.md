# Parse-PBMC 非 Stack 模型指标阶段性比较

生成时间：2026-08-18

## 数据范围与可比性

本报告整理目前已完成的 donor 和 celltype 非 Stack 模型结果。主比较限定在 `hvg2000` common gene space：`ST+HVG`、`CellFlow`、`PerturbDiff`、`Perturbation mean`、`Context mean`。`ST+SE native` donor 的 Cell-Eval+ 是 full/protein native space，只能作为补充，不进入 hvg2000 主雷达图和主排名。

同一指标若同时有 Cell-Eval 与 Cell-Eval+，优先使用 Cell-Eval+ 的修订口径；`discrimination_score_cosine`、经典 `overlap/precision/pr_auc/roc_auc` 等仍来自 Cell-Eval 原生输出。

## 指标层次

- Perturbation identity：`discrimination_score_cosine`，衡量预测响应在真实 perturbation response 库中能否找回正确扰动。

- Global effect：`pearson_delta`、`spearman_delta`、`delta_cosine_similarity`、`abs_log2_delta_norm_ratio`，分别看 delta 的线性、排序、方向和强度缩放误差。

- DEG recovery：`overlap_at_100`、`signed_recovery_at_100`、`recovery_at_N_real`，分别看 top DEG 找回、方向正确找回、按真实 DEG 数自适应找回。

- Distribution recovery：`energy_distance_pca`、`mmd_rbf_pca`、`covariance_corr_pca`，看 frozen PCA 空间中单细胞分布距离和协方差结构一致性。

## 覆盖情况

| task     | model             | gene_space | metric_source               | n_values  |
| -------- | ----------------- | ---------- | --------------------------- | --------- |
| celltype | Context mean      | hvg2000    | cell_eval                   | 8638.0000 |
| celltype | Context mean      | hvg2000    | cell_eval_plus_de_recovery  | 5032.0000 |
| celltype | Context mean      | hvg2000    | cell_eval_plus_delta        | 6462.0000 |
| celltype | Context mean      | hvg2000    | cell_eval_plus_distribution | 4308.0000 |
| celltype | Perturbation mean | hvg2000    | cell_eval                   | 8998.0000 |
| celltype | Perturbation mean | hvg2000    | cell_eval_plus_de_recovery  | 5032.0000 |
| celltype | Perturbation mean | hvg2000    | cell_eval_plus_delta        | 6462.0000 |
| celltype | Perturbation mean | hvg2000    | cell_eval_plus_distribution | 4667.0000 |
| celltype | CellFlow          | hvg2000    | cell_eval                   | 8998.0000 |
| celltype | CellFlow          | hvg2000    | cell_eval_plus_de_recovery  | 5032.0000 |
| celltype | CellFlow          | hvg2000    | cell_eval_plus_delta        | 6462.0000 |
| celltype | CellFlow          | hvg2000    | cell_eval_plus_distribution | 4667.0000 |
| celltype | PerturbDiff       | hvg2000    | cell_eval                   | 8998.0000 |
| celltype | PerturbDiff       | hvg2000    | cell_eval_plus_de_recovery  | 5032.0000 |
| celltype | PerturbDiff       | hvg2000    | cell_eval_plus_delta        | 6462.0000 |
| celltype | PerturbDiff       | hvg2000    | cell_eval_plus_distribution | 4667.0000 |
| celltype | ST+HVG            | hvg2000    | cell_eval                   | 8278.0000 |
| celltype | ST+HVG            | hvg2000    | cell_eval_plus_de_recovery  | 5031.0000 |
| celltype | ST+HVG            | hvg2000    | cell_eval_plus_delta        | 6462.0000 |
| celltype | ST+HVG            | hvg2000    | cell_eval_plus_distribution | 4667.0000 |
| donor    | Context mean      | hvg2000    | cell_eval                   | 6480.0000 |
| donor    | Context mean      | hvg2000    | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | Context mean      | hvg2000    | cell_eval_plus_delta        | 4860.0000 |
| donor    | Context mean      | hvg2000    | cell_eval_plus_distribution | 3240.0000 |
| donor    | Perturbation mean | hvg2000    | cell_eval                   | 6750.0000 |
| donor    | Perturbation mean | hvg2000    | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | Perturbation mean | hvg2000    | cell_eval_plus_delta        | 4860.0000 |
| donor    | Perturbation mean | hvg2000    | cell_eval_plus_distribution | 3510.0000 |
| donor    | CellFlow          | hvg2000    | cell_eval                   | 6750.0000 |
| donor    | CellFlow          | hvg2000    | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | CellFlow          | hvg2000    | cell_eval_plus_delta        | 4860.0000 |
| donor    | CellFlow          | hvg2000    | cell_eval_plus_distribution | 3510.0000 |
| donor    | PerturbDiff       | hvg2000    | cell_eval                   | 6750.0000 |
| donor    | PerturbDiff       | hvg2000    | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | PerturbDiff       | hvg2000    | cell_eval_plus_delta        | 4860.0000 |
| donor    | PerturbDiff       | hvg2000    | cell_eval_plus_distribution | 3510.0000 |
| donor    | ST+HVG            | hvg2000    | cell_eval                   | 6210.0000 |
| donor    | ST+HVG            | hvg2000    | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | ST+HVG            | hvg2000    | cell_eval_plus_delta        | 4860.0000 |
| donor    | ST+HVG            | hvg2000    | cell_eval_plus_distribution | 3510.0000 |

## hvg2000 主指标汇总

| task     | model             | discrimination_score_cosine | pearson_delta | spearman_delta | delta_cosine_similarity | abs_log2_delta_norm_ratio | overlap_at_100 | signed_recovery_at_100 | recovery_at_N_real | energy_distance_pca | mmd_rbf_pca | covariance_corr_pca |
| -------- | ----------------- | --------------------------- | ------------- | -------------- | ----------------------- | ------------------------- | -------------- | ---------------------- | ------------------ | ------------------- | ----------- | ------------------- |
| celltype | Context mean      | 0.5056                      | -0.0094       | -0.0106        | -0.0092                 | 5.9599                    | 0.0220         | 0.0118                 | 0.2496             | 3.3128              | 0.0236      |                     |
| celltype | Perturbation mean | 0.5936                      | 0.1144        | 0.0859         | 0.1169                  | 1.0426                    | 0.1851         | 0.1338                 | 0.3711             | 0.5815              | 0.0254      | 0.7839              |
| celltype | CellFlow          | 0.5204                      | 0.1217        | 0.0774         | 0.1195                  | 2.7042                    | 0.1798         | 0.1322                 | 0.3548             | 4.3525              | 0.2012      | 0.5929              |
| celltype | PerturbDiff       | 0.8328                      | 0.3036        | 0.1662         | 0.3029                  | 2.0554                    | 0.1523         | 0.1162                 | 0.3494             | 1.5249              | 0.0671      | 0.5213              |
| celltype | ST+HVG            | 0.7948                      | 0.1967        | 0.1639         | 0.2040                  | 0.9664                    | 0.1044         | 0.0605                 | 0.3072             | 1.4895              | 0.0482      | 0.6685              |
| donor    | Context mean      | 0.5056                      | -0.0058       | -0.0189        | -0.0059                 | 2.4095                    | 0.0306         | 0.0144                 | 0.3404             | 5.6851              | 0.0957      |                     |
| donor    | Perturbation mean | 0.5865                      | 0.1005        | 0.0757         | 0.1016                  | 2.4553                    | 0.0659         | 0.0544                 | 0.3727             | 3.5635              | 0.1678      | 0.2218              |
| donor    | CellFlow          | 0.5692                      | 0.0741        | 0.0539         | 0.0713                  | 1.0343                    | 0.2014         | 0.1460                 | 0.4653             | 0.4498              | 0.0184      | 0.6654              |
| donor    | PerturbDiff       | 0.7042                      | 0.1075        | 0.0615         | 0.1062                  | 1.9925                    | 0.1698         | 0.1221                 | 0.4640             | 1.4716              | 0.0741      | 0.3788              |
| donor    | ST+HVG            | 0.7777                      | 0.2810        | 0.2017         | 0.2811                  | 0.5467                    | 0.1819         | 0.1156                 | 0.4744             | 0.4743              | 0.0186      | 0.8584              |

## 每个指标当前最优模型

| task     | layer                 | metric                      | best_model        | best_value |
| -------- | --------------------- | --------------------------- | ----------------- | ---------- |
| celltype | Perturbation identity | discrimination_score_cosine | PerturbDiff       | 0.8328     |
| celltype | Global effect         | pearson_delta               | PerturbDiff       | 0.3036     |
| celltype | Global effect         | spearman_delta              | PerturbDiff       | 0.1662     |
| celltype | Global effect         | delta_cosine_similarity     | PerturbDiff       | 0.3029     |
| celltype | Global effect         | abs_log2_delta_norm_ratio   | ST+HVG            | 0.9664     |
| celltype | DEG recovery          | overlap_at_100              | Perturbation mean | 0.1851     |
| celltype | DEG recovery          | signed_recovery_at_100      | Perturbation mean | 0.1338     |
| celltype | DEG recovery          | recovery_at_N_real          | Perturbation mean | 0.3711     |
| celltype | Distribution recovery | energy_distance_pca         | Perturbation mean | 0.5815     |
| celltype | Distribution recovery | mmd_rbf_pca                 | Context mean      | 0.0236     |
| celltype | Distribution recovery | covariance_corr_pca         | Perturbation mean | 0.7839     |
| donor    | Perturbation identity | discrimination_score_cosine | ST+HVG            | 0.7777     |
| donor    | Global effect         | pearson_delta               | ST+HVG            | 0.2810     |
| donor    | Global effect         | spearman_delta              | ST+HVG            | 0.2017     |
| donor    | Global effect         | delta_cosine_similarity     | ST+HVG            | 0.2811     |
| donor    | Global effect         | abs_log2_delta_norm_ratio   | ST+HVG            | 0.5467     |
| donor    | DEG recovery          | overlap_at_100              | CellFlow          | 0.2014     |
| donor    | DEG recovery          | signed_recovery_at_100      | CellFlow          | 0.1460     |
| donor    | DEG recovery          | recovery_at_N_real          | ST+HVG            | 0.4744     |
| donor    | Distribution recovery | energy_distance_pca         | CellFlow          | 0.4498     |
| donor    | Distribution recovery | mmd_rbf_pca                 | CellFlow          | 0.0184     |
| donor    | Distribution recovery | covariance_corr_pca         | ST+HVG            | 0.8584     |

## Held-out 异质性摘要

| task     | model             | metric                  | heldout_range | heldout_sd | n_heldout |
| -------- | ----------------- | ----------------------- | ------------- | ---------- | --------- |
| celltype | PerturbDiff       | covariance_corr_pca     | 0.6192        | 0.2686     | 4.0000    |
| celltype | ST+HVG            | covariance_corr_pca     | 0.3949        | 0.1701     | 4.0000    |
| celltype | CellFlow          | covariance_corr_pca     | 0.2968        | 0.1324     | 4.0000    |
| celltype | Perturbation mean | covariance_corr_pca     | 0.1808        | 0.0845     | 4.0000    |
| celltype | PerturbDiff       | delta_cosine_similarity | 0.1888        | 0.0890     | 4.0000    |
| celltype | Perturbation mean | delta_cosine_similarity | 0.2116        | 0.0886     | 4.0000    |
| celltype | CellFlow          | delta_cosine_similarity | 0.1522        | 0.0647     | 4.0000    |
| celltype | Context mean      | delta_cosine_similarity | 0.1276        | 0.0611     | 4.0000    |
| celltype | ST+HVG            | delta_cosine_similarity | 0.1053        | 0.0480     | 4.0000    |
| celltype | CellFlow          | energy_distance_pca     | 7.1591        | 3.3383     | 4.0000    |
| celltype | PerturbDiff       | energy_distance_pca     | 1.9139        | 1.0333     | 4.0000    |
| celltype | ST+HVG            | energy_distance_pca     | 1.6683        | 0.7419     | 4.0000    |
| celltype | Context mean      | energy_distance_pca     | 1.5246        | 0.7041     | 4.0000    |
| celltype | Perturbation mean | energy_distance_pca     | 1.0166        | 0.4857     | 4.0000    |
| celltype | PerturbDiff       | pearson_delta           | 0.1924        | 0.0892     | 4.0000    |
| celltype | Perturbation mean | pearson_delta           | 0.2097        | 0.0885     | 4.0000    |
| celltype | CellFlow          | pearson_delta           | 0.1628        | 0.0681     | 4.0000    |
| celltype | Context mean      | pearson_delta           | 0.1276        | 0.0611     | 4.0000    |
| celltype | ST+HVG            | pearson_delta           | 0.1060        | 0.0484     | 4.0000    |
| donor    | PerturbDiff       | covariance_corr_pca     | 0.5013        | 0.2604     | 3.0000    |
| donor    | CellFlow          | covariance_corr_pca     | 0.3628        | 0.1816     | 3.0000    |
| donor    | ST+HVG            | covariance_corr_pca     | 0.1866        | 0.1014     | 3.0000    |
| donor    | Perturbation mean | covariance_corr_pca     | 0.0563        | 0.0281     | 3.0000    |
| donor    | CellFlow          | delta_cosine_similarity | 0.2552        | 0.1291     | 3.0000    |
| donor    | ST+HVG            | delta_cosine_similarity | 0.1806        | 0.0975     | 3.0000    |
| donor    | Context mean      | delta_cosine_similarity | 0.1786        | 0.0973     | 3.0000    |
| donor    | PerturbDiff       | delta_cosine_similarity | 0.1183        | 0.0596     | 3.0000    |
| donor    | Perturbation mean | delta_cosine_similarity | 0.0648        | 0.0331     | 3.0000    |
| donor    | Perturbation mean | energy_distance_pca     | 2.8228        | 1.4184     | 3.0000    |
| donor    | Context mean      | energy_distance_pca     | 1.7303        | 0.8721     | 3.0000    |

## Cytokine response 强度相关性

`delta_norm_real` 用作 cytokine/context response strength。正相关表示强 response 条件下该指标数值更高；对 distance 类指标，正相关不一定是好事，可能表示强 response 更难恢复完整分布。

| task     | gene_space | model             | metric                  | spearman_with_real_delta_norm | n        |
| -------- | ---------- | ----------------- | ----------------------- | ----------------------------- | -------- |
| celltype | hvg2000    | CellFlow          | covariance_corr_pca     | 0.0312                        | 359.0000 |
| celltype | hvg2000    | PerturbDiff       | covariance_corr_pca     | -0.1799                       | 359.0000 |
| celltype | hvg2000    | Perturbation mean | covariance_corr_pca     | -0.3124                       | 359.0000 |
| celltype | hvg2000    | ST+HVG            | covariance_corr_pca     | -0.2063                       | 359.0000 |
| celltype | hvg2000    | CellFlow          | delta_cosine_similarity | 0.2660                        | 359.0000 |
| celltype | hvg2000    | Context mean      | delta_cosine_similarity | 0.1115                        | 359.0000 |
| celltype | hvg2000    | PerturbDiff       | delta_cosine_similarity | 0.4128                        | 359.0000 |
| celltype | hvg2000    | Perturbation mean | delta_cosine_similarity | 0.0449                        | 359.0000 |
| celltype | hvg2000    | ST+HVG            | delta_cosine_similarity | 0.4008                        | 359.0000 |
| celltype | hvg2000    | CellFlow          | energy_distance_pca     | -0.0008                       | 359.0000 |
| celltype | hvg2000    | Context mean      | energy_distance_pca     | -0.0888                       | 359.0000 |
| celltype | hvg2000    | PerturbDiff       | energy_distance_pca     | 0.4495                        | 359.0000 |
| celltype | hvg2000    | Perturbation mean | energy_distance_pca     | 0.2644                        | 359.0000 |
| celltype | hvg2000    | ST+HVG            | energy_distance_pca     | 0.2550                        | 359.0000 |
| celltype | hvg2000    | CellFlow          | pearson_delta           | 0.2751                        | 359.0000 |
| celltype | hvg2000    | Context mean      | pearson_delta           | 0.1119                        | 359.0000 |
| celltype | hvg2000    | PerturbDiff       | pearson_delta           | 0.4139                        | 359.0000 |
| celltype | hvg2000    | Perturbation mean | pearson_delta           | 0.0469                        | 359.0000 |
| celltype | hvg2000    | ST+HVG            | pearson_delta           | 0.4141                        | 359.0000 |
| donor    | hvg2000    | CellFlow          | covariance_corr_pca     | -0.1900                       | 270.0000 |
| donor    | hvg2000    | PerturbDiff       | covariance_corr_pca     | 0.2352                        | 270.0000 |
| donor    | hvg2000    | Perturbation mean | covariance_corr_pca     | -0.0737                       | 270.0000 |
| donor    | hvg2000    | ST+HVG            | covariance_corr_pca     | -0.2329                       | 270.0000 |
| donor    | hvg2000    | CellFlow          | delta_cosine_similarity | 0.1938                        | 270.0000 |
| donor    | hvg2000    | Context mean      | delta_cosine_similarity | 0.1192                        | 270.0000 |
| donor    | hvg2000    | PerturbDiff       | delta_cosine_similarity | 0.2899                        | 270.0000 |
| donor    | hvg2000    | Perturbation mean | delta_cosine_similarity | -0.0206                       | 270.0000 |
| donor    | hvg2000    | ST+HVG            | delta_cosine_similarity | 0.3870                        | 270.0000 |
| donor    | hvg2000    | CellFlow          | energy_distance_pca     | 0.3641                        | 270.0000 |
| donor    | hvg2000    | Context mean      | energy_distance_pca     | 0.2192                        | 270.0000 |
| donor    | hvg2000    | PerturbDiff       | energy_distance_pca     | -0.2301                       | 270.0000 |
| donor    | hvg2000    | Perturbation mean | energy_distance_pca     | 0.1448                        | 270.0000 |
| donor    | hvg2000    | ST+HVG            | energy_distance_pca     | 0.1288                        | 270.0000 |
| donor    | hvg2000    | CellFlow          | pearson_delta           | 0.2186                        | 270.0000 |
| donor    | hvg2000    | Context mean      | pearson_delta           | 0.1208                        | 270.0000 |
| donor    | hvg2000    | PerturbDiff       | pearson_delta           | 0.3407                        | 270.0000 |
| donor    | hvg2000    | Perturbation mean | pearson_delta           | -0.0143                       | 270.0000 |
| donor    | hvg2000    | ST+HVG            | pearson_delta           | 0.3913                        | 270.0000 |

## 图形

![bar_points_celltype_hvg2000](figures/bar_points_celltype_hvg2000.png)

![bar_points_donor_hvg2000](figures/bar_points_donor_hvg2000.png)

![bar_points_donor_stse_native_full_protein](figures/bar_points_donor_stse_native_full_protein.png)

![cytokine_strength_vs_metrics_celltype_hvg2000](figures/cytokine_strength_vs_metrics_celltype_hvg2000.png)

![cytokine_strength_vs_metrics_donor_hvg2000](figures/cytokine_strength_vs_metrics_donor_hvg2000.png)

![heldout_delta_vs_perturbation_mean_celltype_hvg2000](figures/heldout_delta_vs_perturbation_mean_celltype_hvg2000.png)

![heldout_delta_vs_perturbation_mean_donor_hvg2000](figures/heldout_delta_vs_perturbation_mean_donor_hvg2000.png)

![heldout_heatmap_pearson_delta_celltype_hvg2000](figures/heldout_heatmap_pearson_delta_celltype_hvg2000.png)

![heldout_heatmap_pearson_delta_donor_hvg2000](figures/heldout_heatmap_pearson_delta_donor_hvg2000.png)

![radar_celltype_hvg2000](figures/radar_celltype_hvg2000.png)

![radar_donor_hvg2000](figures/radar_donor_hvg2000.png)

## 阶段性结论

- `hvg2000` 主比较中，donor 与 celltype 应分开解释；donor 主要检验 unseen donor 泛化，celltype 主要检验跨细胞类型结构迁移，后者通常更受 celltype composition 和 response strength 影响。

- 如果一个模型在 `pearson_delta/delta_cosine` 较好但 `energy_distance_pca/MMD` 较差，说明平均响应方向较准，但单细胞分布形状没有恢复好。

- 如果 `overlap_at_100` 较好而 `signed_recovery_at_100` 不高，说明找回了部分高效应基因，但方向恢复仍存在问题。

- 不建议把 `ST+SE native` 和 hvg2000 模型直接放在同一排名里；需要等 ST+SE 提取到 hvg2000 后再做严格横向比较。

- Cytokine 强度图用于判断强 response 是否更容易被模型捕捉；若 distance 随强度升高而升高，说明强扰动虽然信号明显，但细胞分布重塑更难。
