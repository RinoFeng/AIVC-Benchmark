# Parse-PBMC Virtual Cell Evaluation 阶段性总结


生成时间：2026-08-19


参考：`Parse_PBMC_Virtual_Cell_Evaluation_Metrics_Report_20260813.pdf` 的分层指标框架，并结合当前 Cell-Eval 与 Cell-Eval+ 产物重新汇总。


## 数据范围


本版纳入已完成的 ST+HVG、ST+SE extracted 2000HVG、CellFlow、PerturbDiff、perturbation mean baseline、context mean baseline，以及已完成的 Stack matched-sampled 结果。ST+SE celltype full-protein Cell-Eval 已纳入 native-space 描述表；其 Eval+ delta/DE 在产物存在时自动补充，native PCA distribution 不与 common-HVG PCA 混用。



比较分两层：

- `common 2000HVG`：公平横向主比较；所有模型限制到同一 2000 HVG gene space。

- `native-space`：模型原生输出空间比较；ST+HVG/CellFlow/PerturbDiff/baseline 的 native 本身为 2000HVG，ST+SE donor/celltype native 为 full-protein，Stack native 为 matched-sampled native overlap。不同 gene universe 只作描述，不用于严格冠军排名。



Stack 的 matched-sampled 结果用于补充展示，不应与其它模型的 standard full-prediction 口径简单等价。


## 指标分层


| layer                  | metrics                                                                               | interpretation                                    |
| ---------------------- | ------------------------------------------------------------------------------------- | ------------------------------------------------- |
| Perturbation identity  | `discrimination_score_cosine`                                                         | 预测 response 在真实 perturbation response 库中是否找回正确扰动。 |
| Global effect          | `pearson_delta`, `spearman_delta`, `delta_cosine_similarity`                          | 平均扰动效应的线性、排序和方向一致性。                               |
| Global effect strength | `abs_log2_delta_norm_ratio`, `delta_slope`                                            | 预测响应强度是否系统性 under/over response。                  |
| DEG recovery           | `overlap_at_100`, `signed_recovery_at_100`, `recovery_at_N_real`                      | 是否恢复真实高效应 DEG，且方向是否正确。                            |
| Distribution recovery  | `energy_distance_pca`, `mmd_rbf_pca`, `sliced_wasserstein_pca`, `covariance_corr_pca` | 在 frozen common-HVG PCA 空间中的单细胞分布和协方差结构恢复。        |
| Robustness             | `context macro`, `worst context`, held-out spread                                     | 模型是否只在部分 donor/celltype 上表现好，还是泛化稳定。              |


## 覆盖情况


| task     | model             | gene_space                | protocol                   | metric_source               | n_values  |
| -------- | ----------------- | ------------------------- | -------------------------- | --------------------------- | --------- |
| celltype | Context mean      | hvg2000                   | standard_full_prediction   | cell_eval                   | 8638.0000 |
| celltype | Context mean      | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 5032.0000 |
| celltype | Context mean      | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 6462.0000 |
| celltype | Context mean      | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 4308.0000 |
| celltype | Perturbation mean | hvg2000                   | standard_full_prediction   | cell_eval                   | 8998.0000 |
| celltype | Perturbation mean | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 5032.0000 |
| celltype | Perturbation mean | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 6462.0000 |
| celltype | Perturbation mean | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 4667.0000 |
| celltype | CellFlow          | hvg2000                   | standard_full_prediction   | cell_eval                   | 8998.0000 |
| celltype | CellFlow          | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 5032.0000 |
| celltype | CellFlow          | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 6462.0000 |
| celltype | CellFlow          | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 4667.0000 |
| celltype | PerturbDiff       | hvg2000                   | standard_full_prediction   | cell_eval                   | 8998.0000 |
| celltype | PerturbDiff       | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 5032.0000 |
| celltype | PerturbDiff       | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 6462.0000 |
| celltype | PerturbDiff       | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 4667.0000 |
| celltype | ST+HVG            | hvg2000                   | standard_full_prediction   | cell_eval                   | 8278.0000 |
| celltype | ST+HVG            | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 5031.0000 |
| celltype | ST+HVG            | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 6462.0000 |
| celltype | ST+HVG            | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 4667.0000 |
| celltype | ST+SE             | hvg2000                   | standard_full_prediction   | cell_eval                   | 8998.0000 |
| celltype | ST+SE             | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 5026.0000 |
| celltype | ST+SE             | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 6462.0000 |
| celltype | ST+SE             | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 4667.0000 |
| celltype | Stack matched     | hvg2000                   | matched_stratified_sampled | cell_eval                   | 8256.0000 |
| celltype | Stack matched     | hvg2000                   | matched_stratified_sampled | cell_eval_plus_de_recovery  | 5019.0000 |
| celltype | Stack matched     | hvg2000                   | matched_stratified_sampled | cell_eval_plus_delta        | 6462.0000 |
| celltype | ST+SE             | native_full_protein       | standard_full_prediction   | cell_eval                   | 9000.0000 |
| celltype | ST+SE             | native_full_protein       | standard_full_prediction   | cell_eval_plus_de_recovery  | 5036.0000 |
| celltype | ST+SE             | native_full_protein       | standard_full_prediction   | cell_eval_plus_delta        | 3222.0000 |
| celltype | Stack matched     | native_stack_gene_overlap | matched_stratified_sampled | cell_eval                   | 8257.0000 |
| celltype | Stack matched     | native_stack_gene_overlap | matched_stratified_sampled | cell_eval_plus_de_recovery  | 5024.0000 |
| celltype | Stack matched     | native_stack_gene_overlap | matched_stratified_sampled | cell_eval_plus_delta        | 6462.0000 |
| donor    | Context mean      | hvg2000                   | standard_full_prediction   | cell_eval                   | 6480.0000 |
| donor    | Context mean      | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | Context mean      | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 4860.0000 |
| donor    | Context mean      | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 3240.0000 |
| donor    | Perturbation mean | hvg2000                   | standard_full_prediction   | cell_eval                   | 6750.0000 |
| donor    | Perturbation mean | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | Perturbation mean | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 4860.0000 |
| donor    | Perturbation mean | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 3510.0000 |
| donor    | CellFlow          | hvg2000                   | standard_full_prediction   | cell_eval                   | 6750.0000 |
| donor    | CellFlow          | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | CellFlow          | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 4860.0000 |
| donor    | CellFlow          | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 3510.0000 |
| donor    | PerturbDiff       | hvg2000                   | standard_full_prediction   | cell_eval                   | 6750.0000 |
| donor    | PerturbDiff       | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | PerturbDiff       | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 4860.0000 |
| donor    | PerturbDiff       | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 3510.0000 |
| donor    | ST+HVG            | hvg2000                   | standard_full_prediction   | cell_eval                   | 6210.0000 |
| donor    | ST+HVG            | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | ST+HVG            | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 4860.0000 |
| donor    | ST+HVG            | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 3510.0000 |
| donor    | ST+SE             | hvg2000                   | standard_full_prediction   | cell_eval                   | 6750.0000 |
| donor    | ST+SE             | hvg2000                   | standard_full_prediction   | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | ST+SE             | hvg2000                   | standard_full_prediction   | cell_eval_plus_delta        | 4860.0000 |
| donor    | ST+SE             | hvg2000                   | standard_full_prediction   | cell_eval_plus_distribution | 3510.0000 |
| donor    | Stack matched     | hvg2000                   | matched_stratified_sampled | cell_eval                   | 6210.0000 |
| donor    | Stack matched     | hvg2000                   | matched_stratified_sampled | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | Stack matched     | hvg2000                   | matched_stratified_sampled | cell_eval_plus_delta        | 4860.0000 |
| donor    | ST+SE             | native_full_protein       | standard_full_prediction   | cell_eval                   | 6750.0000 |
| donor    | Stack matched     | native_stack_gene_overlap | matched_stratified_sampled | cell_eval                   | 6210.0000 |
| donor    | Stack matched     | native_stack_gene_overlap | matched_stratified_sampled | cell_eval_plus_de_recovery  | 3780.0000 |
| donor    | Stack matched     | native_stack_gene_overlap | matched_stratified_sampled | cell_eval_plus_delta        | 4860.0000 |


## Common 2000HVG 主结果


| task     | model             | protocol                   | discrimination_score_cosine | pearson_delta | spearman_delta | delta_cosine_similarity | abs_log2_delta_norm_ratio | overlap_at_100 | signed_recovery_at_100 | recovery_at_N_real | energy_distance_pca | mmd_rbf_pca | sliced_wasserstein_pca | covariance_corr_pca |
| -------- | ----------------- | -------------------------- | --------------------------- | ------------- | -------------- | ----------------------- | ------------------------- | -------------- | ---------------------- | ------------------ | ------------------- | ----------- | ---------------------- | ------------------- |
| celltype | Context mean      | standard_full_prediction   | 0.5056                      | -0.0094       | -0.0106        | -0.0092                 | 5.9599                    | 0.0220         | 0.0118                 | 0.2496             | 3.3128              | 0.0236      | 0.6085                 |                     |
| celltype | Perturbation mean | standard_full_prediction   | 0.5936                      | 0.1144        | 0.0859         | 0.1169                  | 1.0426                    | 0.1851         | 0.1338                 | 0.3711             | 0.5815              | 0.0254      | 0.2242                 | 0.7839              |
| celltype | CellFlow          | standard_full_prediction   | 0.5204                      | 0.1217        | 0.0774         | 0.1195                  | 2.7042                    | 0.1798         | 0.1322                 | 0.3548             | 4.3525              | 0.2012      | 0.6434                 | 0.5929              |
| celltype | PerturbDiff       | standard_full_prediction   | 0.8328                      | 0.3036        | 0.1662         | 0.3029                  | 2.0554                    | 0.1523         | 0.1162                 | 0.3494             | 1.5249              | 0.0671      | 0.4613                 | 0.5213              |
| celltype | ST+HVG            | standard_full_prediction   | 0.7948                      | 0.1967        | 0.1639         | 0.2040                  | 0.9664                    | 0.1044         | 0.0605                 | 0.3072             | 1.4895              | 0.0482      | 0.3683                 | 0.6685              |
| celltype | ST+SE             | standard_full_prediction   | 0.9528                      | 0.4095        | 0.2723         | 0.4081                  | 0.9868                    | 0.0802         | 0.0526                 | 0.2983             | 0.9286              | 0.0232      | 0.2968                 | 0.7069              |
| celltype | Stack matched     | matched_stratified_sampled | 0.8127                      | 0.0738        | 0.0632         | 0.0680                  | 1.2304                    | 0.1391         | 0.0764                 | 0.3314             |                     |             |                        |                     |
| donor    | Context mean      | standard_full_prediction   | 0.5056                      | -0.0058       | -0.0189        | -0.0059                 | 2.4095                    | 0.0306         | 0.0144                 | 0.3404             | 5.6851              | 0.0957      | 1.0073                 |                     |
| donor    | Perturbation mean | standard_full_prediction   | 0.5865                      | 0.1005        | 0.0757         | 0.1016                  | 2.4553                    | 0.0659         | 0.0544                 | 0.3727             | 3.5635              | 0.1678      | 0.7202                 | 0.2218              |
| donor    | CellFlow          | standard_full_prediction   | 0.5692                      | 0.0741        | 0.0539         | 0.0713                  | 1.0343                    | 0.2014         | 0.1460                 | 0.4653             | 0.4498              | 0.0184      | 0.2631                 | 0.6654              |
| donor    | PerturbDiff       | standard_full_prediction   | 0.7042                      | 0.1075        | 0.0615         | 0.1062                  | 1.9925                    | 0.1698         | 0.1221                 | 0.4640             | 1.4716              | 0.0741      | 0.6032                 | 0.3788              |
| donor    | ST+HVG            | standard_full_prediction   | 0.7777                      | 0.2810        | 0.2017         | 0.2811                  | 0.5467                    | 0.1819         | 0.1156                 | 0.4744             | 0.4743              | 0.0186      | 0.2684                 | 0.8584              |
| donor    | ST+SE             | standard_full_prediction   | 0.7907                      | 0.3518        | 0.2927         | 0.3545                  | 0.6475                    | 0.2124         | 0.1550                 | 0.4815             | 0.2699              | 0.0106      | 0.2115                 | 0.7901              |
| donor    | Stack matched     | matched_stratified_sampled | 0.7636                      | 0.3068        | 0.2551         | 0.3048                  | 0.5572                    | 0.1747         | 0.1127                 | 0.4511             |                     |             |                        |                     |


### Common 2000HVG 每指标当前最优


| task     | layer                 | metric                      | best_model        | best_value | protocol                 |
| -------- | --------------------- | --------------------------- | ----------------- | ---------- | ------------------------ |
| donor    | Perturbation identity | discrimination_score_cosine | ST+SE             | 0.7907     | standard_full_prediction |
| donor    | Global effect         | pearson_delta               | ST+SE             | 0.3518     | standard_full_prediction |
| donor    | Global effect         | spearman_delta              | ST+SE             | 0.2927     | standard_full_prediction |
| donor    | Global effect         | delta_cosine_similarity     | ST+SE             | 0.3545     | standard_full_prediction |
| donor    | Global effect         | abs_log2_delta_norm_ratio   | ST+HVG            | 0.5467     | standard_full_prediction |
| donor    | DEG recovery          | overlap_at_100              | ST+SE             | 0.2124     | standard_full_prediction |
| donor    | DEG recovery          | signed_recovery_at_100      | ST+SE             | 0.1550     | standard_full_prediction |
| donor    | DEG recovery          | recovery_at_N_real          | ST+SE             | 0.4815     | standard_full_prediction |
| donor    | Distribution recovery | energy_distance_pca         | ST+SE             | 0.2699     | standard_full_prediction |
| donor    | Distribution recovery | mmd_rbf_pca                 | ST+SE             | 0.0106     | standard_full_prediction |
| donor    | Distribution recovery | sliced_wasserstein_pca      | ST+SE             | 0.2115     | standard_full_prediction |
| donor    | Distribution recovery | covariance_corr_pca         | ST+HVG            | 0.8584     | standard_full_prediction |
| celltype | Perturbation identity | discrimination_score_cosine | ST+SE             | 0.9528     | standard_full_prediction |
| celltype | Global effect         | pearson_delta               | ST+SE             | 0.4095     | standard_full_prediction |
| celltype | Global effect         | spearman_delta              | ST+SE             | 0.2723     | standard_full_prediction |
| celltype | Global effect         | delta_cosine_similarity     | ST+SE             | 0.4081     | standard_full_prediction |
| celltype | Global effect         | abs_log2_delta_norm_ratio   | ST+HVG            | 0.9664     | standard_full_prediction |
| celltype | DEG recovery          | overlap_at_100              | Perturbation mean | 0.1851     | standard_full_prediction |
| celltype | DEG recovery          | signed_recovery_at_100      | Perturbation mean | 0.1338     | standard_full_prediction |
| celltype | DEG recovery          | recovery_at_N_real          | Perturbation mean | 0.3711     | standard_full_prediction |
| celltype | Distribution recovery | energy_distance_pca         | Perturbation mean | 0.5815     | standard_full_prediction |
| celltype | Distribution recovery | mmd_rbf_pca                 | ST+SE             | 0.0232     | standard_full_prediction |
| celltype | Distribution recovery | sliced_wasserstein_pca      | Perturbation mean | 0.2242     | standard_full_prediction |
| celltype | Distribution recovery | covariance_corr_pca         | Perturbation mean | 0.7839     | standard_full_prediction |


### Common 2000HVG layer score


| task     | model             | DEG recovery | Distribution recovery | Global effect | Perturbation identity |
| -------- | ----------------- | ------------ | --------------------- | ------------- | --------------------- |
| celltype | Context mean      | 0.0000       | 0.4522                | 0.0000        | 0.0000                |
| celltype | Perturbation mean | 1.0000       | 0.9969                | 0.4809        | 0.1969                |
| celltype | CellFlow          | 0.9401       | 0.0682                | 0.3960        | 0.0331                |
| celltype | PerturbDiff       | 0.8253       | 0.4843                | 0.7255        | 0.7316                |
| celltype | ST+HVG            | 0.4597       | 0.7088                | 0.6549        | 0.6467                |
| celltype | ST+SE             | 0.3639       | 0.8604                | 0.9990        | 1.0000                |
| donor    | Context mean      | 0.0000       | 0.1528                | 0.0060        | 0.0000                |
| donor    | Perturbation mean | 0.2360       | 0.1881                | 0.2248        | 0.2838                |
| donor    | CellFlow          | 0.9202       | 0.8872                | 0.3540        | 0.2233                |
| donor    | PerturbDiff       | 0.8025       | 0.5322                | 0.2821        | 0.6966                |
| donor    | ST+HVG            | 0.8338       | 0.9600                | 0.8265        | 0.9545                |
| donor    | ST+SE             | 1.0000       | 0.9732                | 0.9868        | 1.0000                |


## Native-Space 主结果


| task     | model             | gene_space                | protocol                   | discrimination_score_cosine | pearson_delta | spearman_delta | delta_cosine_similarity | abs_log2_delta_norm_ratio | overlap_at_100 | signed_recovery_at_100 | recovery_at_N_real | energy_distance_pca | mmd_rbf_pca | sliced_wasserstein_pca | covariance_corr_pca |
| -------- | ----------------- | ------------------------- | -------------------------- | --------------------------- | ------------- | -------------- | ----------------------- | ------------------------- | -------------- | ---------------------- | ------------------ | ------------------- | ----------- | ---------------------- | ------------------- |
| celltype | Context mean      | hvg2000                   | standard_full_prediction   | 0.5056                      | -0.0094       | -0.0106        | -0.0092                 | 5.9599                    | 0.0220         | 0.0118                 | 0.2496             | 3.3128              | 0.0236      | 0.6085                 |                     |
| celltype | Perturbation mean | hvg2000                   | standard_full_prediction   | 0.5936                      | 0.1144        | 0.0859         | 0.1169                  | 1.0426                    | 0.1851         | 0.1338                 | 0.3711             | 0.5815              | 0.0254      | 0.2242                 | 0.7839              |
| celltype | CellFlow          | hvg2000                   | standard_full_prediction   | 0.5204                      | 0.1217        | 0.0774         | 0.1195                  | 2.7042                    | 0.1798         | 0.1322                 | 0.3548             | 4.3525              | 0.2012      | 0.6434                 | 0.5929              |
| celltype | PerturbDiff       | hvg2000                   | standard_full_prediction   | 0.8328                      | 0.3036        | 0.1662         | 0.3029                  | 2.0554                    | 0.1523         | 0.1162                 | 0.3494             | 1.5249              | 0.0671      | 0.4613                 | 0.5213              |
| celltype | ST+HVG            | hvg2000                   | standard_full_prediction   | 0.7948                      | 0.1967        | 0.1639         | 0.2040                  | 0.9664                    | 0.1044         | 0.0605                 | 0.3072             | 1.4895              | 0.0482      | 0.3683                 | 0.6685              |
| celltype | ST+SE             | native_full_protein       | standard_full_prediction   | 0.9556                      | 0.3677        | 0.1979         | 0.3016                  | 0.7306                    | 0.0054         | 0.0034                 | 0.2351             |                     |             |                        |                     |
| celltype | Stack matched     | native_stack_gene_overlap | matched_stratified_sampled | 0.8478                      | 0.0926        | 0.2047         | 0.0907                  | 1.0764                    | 0.0210         | 0.0123                 | 0.3346             |                     |             |                        |                     |
| donor    | Context mean      | hvg2000                   | standard_full_prediction   | 0.5056                      | -0.0058       | -0.0189        | -0.0059                 | 2.4095                    | 0.0306         | 0.0144                 | 0.3404             | 5.6851              | 0.0957      | 1.0073                 |                     |
| donor    | Perturbation mean | hvg2000                   | standard_full_prediction   | 0.5865                      | 0.1005        | 0.0757         | 0.1016                  | 2.4553                    | 0.0659         | 0.0544                 | 0.3727             | 3.5635              | 0.1678      | 0.7202                 | 0.2218              |
| donor    | CellFlow          | hvg2000                   | standard_full_prediction   | 0.5692                      | 0.0741        | 0.0539         | 0.0713                  | 1.0343                    | 0.2014         | 0.1460                 | 0.4653             | 0.4498              | 0.0184      | 0.2631                 | 0.6654              |
| donor    | PerturbDiff       | hvg2000                   | standard_full_prediction   | 0.7042                      | 0.1075        | 0.0615         | 0.1062                  | 1.9925                    | 0.1698         | 0.1221                 | 0.4640             | 1.4716              | 0.0741      | 0.6032                 | 0.3788              |
| donor    | ST+HVG            | hvg2000                   | standard_full_prediction   | 0.7777                      | 0.2810        | 0.2017         | 0.2811                  | 0.5467                    | 0.1819         | 0.1156                 | 0.4744             | 0.4743              | 0.0186      | 0.2684                 | 0.8584              |
| donor    | ST+SE             | native_full_protein       | standard_full_prediction   | 0.8528                      | 0.4293        |                |                         |                           | 0.0345         |                        |                    |                     |             |                        |                     |
| donor    | Stack matched     | native_stack_gene_overlap | matched_stratified_sampled | 0.7364                      | 0.2395        | 0.1598         | 0.2387                  | 0.8700                    | 0.0177         | 0.0110                 | 0.4089             |                     |             |                        |                     |


### Native-space 每指标当前最优


| task     | layer                 | metric                      | best_model        | best_value | gene_space                | protocol                   |
| -------- | --------------------- | --------------------------- | ----------------- | ---------- | ------------------------- | -------------------------- |
| donor    | Perturbation identity | discrimination_score_cosine | ST+SE             | 0.8528     | native_full_protein       | standard_full_prediction   |
| donor    | Global effect         | pearson_delta               | ST+SE             | 0.4293     | native_full_protein       | standard_full_prediction   |
| donor    | Global effect         | spearman_delta              | ST+HVG            | 0.2017     | hvg2000                   | standard_full_prediction   |
| donor    | Global effect         | delta_cosine_similarity     | ST+HVG            | 0.2811     | hvg2000                   | standard_full_prediction   |
| donor    | Global effect         | abs_log2_delta_norm_ratio   | ST+HVG            | 0.5467     | hvg2000                   | standard_full_prediction   |
| donor    | DEG recovery          | overlap_at_100              | CellFlow          | 0.2014     | hvg2000                   | standard_full_prediction   |
| donor    | DEG recovery          | signed_recovery_at_100      | CellFlow          | 0.1460     | hvg2000                   | standard_full_prediction   |
| donor    | DEG recovery          | recovery_at_N_real          | ST+HVG            | 0.4744     | hvg2000                   | standard_full_prediction   |
| donor    | Distribution recovery | energy_distance_pca         | CellFlow          | 0.4498     | hvg2000                   | standard_full_prediction   |
| donor    | Distribution recovery | mmd_rbf_pca                 | CellFlow          | 0.0184     | hvg2000                   | standard_full_prediction   |
| donor    | Distribution recovery | sliced_wasserstein_pca      | CellFlow          | 0.2631     | hvg2000                   | standard_full_prediction   |
| donor    | Distribution recovery | covariance_corr_pca         | ST+HVG            | 0.8584     | hvg2000                   | standard_full_prediction   |
| celltype | Perturbation identity | discrimination_score_cosine | ST+SE             | 0.9556     | native_full_protein       | standard_full_prediction   |
| celltype | Global effect         | pearson_delta               | ST+SE             | 0.3677     | native_full_protein       | standard_full_prediction   |
| celltype | Global effect         | spearman_delta              | Stack matched     | 0.2047     | native_stack_gene_overlap | matched_stratified_sampled |
| celltype | Global effect         | delta_cosine_similarity     | PerturbDiff       | 0.3029     | hvg2000                   | standard_full_prediction   |
| celltype | Global effect         | abs_log2_delta_norm_ratio   | ST+SE             | 0.7306     | native_full_protein       | standard_full_prediction   |
| celltype | DEG recovery          | overlap_at_100              | Perturbation mean | 0.1851     | hvg2000                   | standard_full_prediction   |
| celltype | DEG recovery          | signed_recovery_at_100      | Perturbation mean | 0.1338     | hvg2000                   | standard_full_prediction   |
| celltype | DEG recovery          | recovery_at_N_real          | Perturbation mean | 0.3711     | hvg2000                   | standard_full_prediction   |
| celltype | Distribution recovery | energy_distance_pca         | Perturbation mean | 0.5815     | hvg2000                   | standard_full_prediction   |
| celltype | Distribution recovery | mmd_rbf_pca                 | Context mean      | 0.0236     | hvg2000                   | standard_full_prediction   |
| celltype | Distribution recovery | sliced_wasserstein_pca      | Perturbation mean | 0.2242     | hvg2000                   | standard_full_prediction   |
| celltype | Distribution recovery | covariance_corr_pca         | Perturbation mean | 0.7839     | hvg2000                   | standard_full_prediction   |


### Native-space layer score


| task     | model             | DEG recovery | Distribution recovery | Global effect | Perturbation identity |
| -------- | ----------------- | ------------ | --------------------- | ------------- | --------------------- |
| celltype | Context mean      | 0.0878       | 0.4530                | 0.0000        | 0.0000                |
| celltype | Perturbation mean | 1.0000       | 0.9974                | 0.5340        | 0.1957                |
| celltype | CellFlow          | 0.9462       | 0.0682                | 0.4511        | 0.0329                |
| celltype | PerturbDiff       | 0.8409       | 0.4848                | 0.8562        | 0.7272                |
| celltype | ST+HVG            | 0.5065       | 0.7093                | 0.7554        | 0.6427                |
| celltype | ST+SE             | 0.0000       |                       | 0.9990        | 1.0000                |
| donor    | Context mean      | 0.0000       | 0.1608                | 0.0060        | 0.0000                |
| donor    | Perturbation mean | 0.2507       | 0.1978                | 0.2619        | 0.2330                |
| donor    | CellFlow          | 0.9774       | 0.9242                | 0.3819        | 0.1833                |
| donor    | PerturbDiff       | 0.8519       | 0.5555                | 0.3144        | 0.5719                |
| donor    | ST+HVG            | 0.8849       | 0.9968                | 0.9148        | 0.7837                |
| donor    | ST+SE             | 0.0232       |                       | 1.0000        | 1.0000                |


## Held-Out 异质性


| task     | gene_space                | model             | metric                  | heldout_range | heldout_sd | n_heldout |
| -------- | ------------------------- | ----------------- | ----------------------- | ------------- | ---------- | --------- |
| celltype | hvg2000                   | ST+SE             | delta_cosine_similarity | 0.3012        | 0.1343     | 4.0000    |
| celltype | hvg2000                   | PerturbDiff       | delta_cosine_similarity | 0.1888        | 0.0890     | 4.0000    |
| celltype | hvg2000                   | Perturbation mean | delta_cosine_similarity | 0.2116        | 0.0886     | 4.0000    |
| celltype | hvg2000                   | CellFlow          | delta_cosine_similarity | 0.1522        | 0.0647     | 4.0000    |
| celltype | hvg2000                   | Context mean      | delta_cosine_similarity | 0.1276        | 0.0611     | 4.0000    |
| celltype | hvg2000                   | ST+HVG            | delta_cosine_similarity | 0.1053        | 0.0480     | 4.0000    |
| celltype | hvg2000                   | Stack matched     | delta_cosine_similarity | 0.1044        | 0.0446     | 4.0000    |
| celltype | hvg2000                   | CellFlow          | energy_distance_pca     | 7.1591        | 3.3383     | 4.0000    |
| celltype | hvg2000                   | PerturbDiff       | energy_distance_pca     | 1.9139        | 1.0333     | 4.0000    |
| celltype | hvg2000                   | ST+HVG            | energy_distance_pca     | 1.6683        | 0.7419     | 4.0000    |
| celltype | hvg2000                   | Context mean      | energy_distance_pca     | 1.5246        | 0.7041     | 4.0000    |
| celltype | hvg2000                   | Perturbation mean | energy_distance_pca     | 1.0166        | 0.4857     | 4.0000    |
| celltype | hvg2000                   | ST+SE             | energy_distance_pca     | 0.9945        | 0.4809     | 4.0000    |
| celltype | hvg2000                   | ST+SE             | pearson_delta           | 0.2975        | 0.1335     | 4.0000    |
| celltype | hvg2000                   | PerturbDiff       | pearson_delta           | 0.1924        | 0.0892     | 4.0000    |
| celltype | hvg2000                   | Perturbation mean | pearson_delta           | 0.2097        | 0.0885     | 4.0000    |
| celltype | hvg2000                   | CellFlow          | pearson_delta           | 0.1628        | 0.0681     | 4.0000    |
| celltype | hvg2000                   | Context mean      | pearson_delta           | 0.1276        | 0.0611     | 4.0000    |
| celltype | hvg2000                   | ST+HVG            | pearson_delta           | 0.1060        | 0.0484     | 4.0000    |
| celltype | hvg2000                   | Stack matched     | pearson_delta           | 0.1113        | 0.0475     | 4.0000    |
| celltype | hvg2000                   | Stack matched     | recovery_at_N_real      | 0.4468        | 0.2180     | 4.0000    |
| celltype | hvg2000                   | ST+HVG            | recovery_at_N_real      | 0.4253        | 0.2041     | 4.0000    |
| celltype | hvg2000                   | PerturbDiff       | recovery_at_N_real      | 0.4129        | 0.2005     | 4.0000    |
| celltype | hvg2000                   | Context mean      | recovery_at_N_real      | 0.3902        | 0.1978     | 4.0000    |
| celltype | hvg2000                   | Perturbation mean | recovery_at_N_real      | 0.4102        | 0.1958     | 4.0000    |
| celltype | hvg2000                   | CellFlow          | recovery_at_N_real      | 0.4062        | 0.1950     | 4.0000    |
| celltype | hvg2000                   | ST+SE             | recovery_at_N_real      | 0.4010        | 0.1904     | 4.0000    |
| celltype | hvg2000                   | ST+HVG            | signed_recovery_at_100  | 0.0726        | 0.0351     | 4.0000    |
| celltype | hvg2000                   | CellFlow          | signed_recovery_at_100  | 0.0772        | 0.0327     | 4.0000    |
| celltype | hvg2000                   | Stack matched     | signed_recovery_at_100  | 0.0444        | 0.0218     | 4.0000    |
| celltype | hvg2000                   | PerturbDiff       | signed_recovery_at_100  | 0.0450        | 0.0205     | 4.0000    |
| celltype | hvg2000                   | Perturbation mean | signed_recovery_at_100  | 0.0430        | 0.0200     | 4.0000    |
| celltype | hvg2000                   | Context mean      | signed_recovery_at_100  | 0.0110        | 0.0053     | 4.0000    |
| celltype | hvg2000                   | ST+SE             | signed_recovery_at_100  | 0.0072        | 0.0036     | 4.0000    |
| celltype | native_full_protein       | ST+SE             | delta_cosine_similarity | 0.1868        | 0.1321     | 2.0000    |
| celltype | native_full_protein       | ST+SE             | pearson_delta           | 0.2744        | 0.1144     | 4.0000    |
| celltype | native_full_protein       | ST+SE             | recovery_at_N_real      | 0.3651        | 0.1768     | 4.0000    |
| celltype | native_full_protein       | ST+SE             | signed_recovery_at_100  | 0.0019        | 0.0009     | 4.0000    |
| celltype | native_stack_gene_overlap | Stack matched     | delta_cosine_similarity | 0.1366        | 0.0567     | 4.0000    |
| celltype | native_stack_gene_overlap | Stack matched     | pearson_delta           | 0.1409        | 0.0585     | 4.0000    |
| celltype | native_stack_gene_overlap | Stack matched     | recovery_at_N_real      | 0.5254        | 0.2527     | 4.0000    |
| celltype | native_stack_gene_overlap | Stack matched     | signed_recovery_at_100  | 0.0154        | 0.0068     | 4.0000    |
| donor    | hvg2000                   | CellFlow          | delta_cosine_similarity | 0.2552        | 0.1291     | 3.0000    |
| donor    | hvg2000                   | ST+HVG            | delta_cosine_similarity | 0.1806        | 0.0975     | 3.0000    |
| donor    | hvg2000                   | Context mean      | delta_cosine_similarity | 0.1786        | 0.0973     | 3.0000    |
| donor    | hvg2000                   | Stack matched     | delta_cosine_similarity | 0.1450        | 0.0801     | 3.0000    |
| donor    | hvg2000                   | PerturbDiff       | delta_cosine_similarity | 0.1183        | 0.0596     | 3.0000    |
| donor    | hvg2000                   | ST+SE             | delta_cosine_similarity | 0.1005        | 0.0571     | 3.0000    |
| donor    | hvg2000                   | Perturbation mean | delta_cosine_similarity | 0.0648        | 0.0331     | 3.0000    |
| donor    | hvg2000                   | Perturbation mean | energy_distance_pca     | 2.8228        | 1.4184     | 3.0000    |


## Cytokine 强度影响


这里用 `delta_norm_real` 近似 cytokine/context response strength。对相关性为正的 global effect 指标，说明强 response 更容易被捕捉；对 distance 类指标，正相关可能表示强 response 的分布重塑更难。

| task     | gene_space | model             | metric                  | spearman_with_real_delta_norm | n        |
| -------- | ---------- | ----------------- | ----------------------- | ----------------------------- | -------- |
| celltype | hvg2000    | CellFlow          | delta_cosine_similarity | 0.2591                        | 359.0000 |
| celltype | hvg2000    | Context mean      | delta_cosine_similarity | 0.1120                        | 359.0000 |
| celltype | hvg2000    | PerturbDiff       | delta_cosine_similarity | 0.4132                        | 359.0000 |
| celltype | hvg2000    | Perturbation mean | delta_cosine_similarity | 0.0465                        | 359.0000 |
| celltype | hvg2000    | ST+HVG            | delta_cosine_similarity | 0.3998                        | 359.0000 |
| celltype | hvg2000    | ST+SE             | delta_cosine_similarity | 0.4684                        | 359.0000 |
| celltype | hvg2000    | Stack matched     | delta_cosine_similarity | 0.0153                        | 359.0000 |
| celltype | hvg2000    | CellFlow          | energy_distance_pca     | 0.0000                        | 359.0000 |
| celltype | hvg2000    | Context mean      | energy_distance_pca     | -0.0884                       | 359.0000 |
| celltype | hvg2000    | PerturbDiff       | energy_distance_pca     | 0.4451                        | 359.0000 |
| celltype | hvg2000    | Perturbation mean | energy_distance_pca     | 0.2632                        | 359.0000 |
| celltype | hvg2000    | ST+HVG            | energy_distance_pca     | 0.2581                        | 359.0000 |
| celltype | hvg2000    | ST+SE             | energy_distance_pca     | 0.4851                        | 359.0000 |
| celltype | hvg2000    | CellFlow          | pearson_delta           | 0.2681                        | 359.0000 |
| celltype | hvg2000    | Context mean      | pearson_delta           | 0.1123                        | 359.0000 |
| celltype | hvg2000    | PerturbDiff       | pearson_delta           | 0.4139                        | 359.0000 |
| celltype | hvg2000    | Perturbation mean | pearson_delta           | 0.0486                        | 359.0000 |
| celltype | hvg2000    | ST+HVG            | pearson_delta           | 0.4140                        | 359.0000 |
| celltype | hvg2000    | ST+SE             | pearson_delta           | 0.4711                        | 359.0000 |
| celltype | hvg2000    | Stack matched     | pearson_delta           | 0.0105                        | 359.0000 |
| celltype | hvg2000    | CellFlow          | signed_recovery_at_100  | -0.1325                       | 359.0000 |
| celltype | hvg2000    | Context mean      | signed_recovery_at_100  | -0.1524                       | 359.0000 |
| celltype | hvg2000    | PerturbDiff       | signed_recovery_at_100  | 0.0967                        | 359.0000 |
| celltype | hvg2000    | Perturbation mean | signed_recovery_at_100  | -0.0079                       | 359.0000 |
| celltype | hvg2000    | ST+HVG            | signed_recovery_at_100  | -0.1518                       | 359.0000 |
| celltype | hvg2000    | ST+SE             | signed_recovery_at_100  | 0.3056                        | 359.0000 |
| celltype | hvg2000    | Stack matched     | signed_recovery_at_100  | 0.0547                        | 359.0000 |
| donor    | hvg2000    | CellFlow          | delta_cosine_similarity | 0.1755                        | 270.0000 |
| donor    | hvg2000    | Context mean      | delta_cosine_similarity | 0.1396                        | 270.0000 |
| donor    | hvg2000    | PerturbDiff       | delta_cosine_similarity | 0.3004                        | 270.0000 |
| donor    | hvg2000    | Perturbation mean | delta_cosine_similarity | -0.0185                       | 270.0000 |
| donor    | hvg2000    | ST+HVG            | delta_cosine_similarity | 0.3862                        | 270.0000 |
| donor    | hvg2000    | ST+SE             | delta_cosine_similarity | 0.4353                        | 270.0000 |
| donor    | hvg2000    | Stack matched     | delta_cosine_similarity | 0.2378                        | 270.0000 |
| donor    | hvg2000    | CellFlow          | energy_distance_pca     | 0.3735                        | 270.0000 |
| donor    | hvg2000    | Context mean      | energy_distance_pca     | 0.2228                        | 270.0000 |
| donor    | hvg2000    | PerturbDiff       | energy_distance_pca     | -0.2277                       | 270.0000 |
| donor    | hvg2000    | Perturbation mean | energy_distance_pca     | 0.1490                        | 270.0000 |
| donor    | hvg2000    | ST+HVG            | energy_distance_pca     | 0.1242                        | 270.0000 |
| donor    | hvg2000    | ST+SE             | energy_distance_pca     | 0.1423                        | 270.0000 |
| donor    | hvg2000    | CellFlow          | pearson_delta           | 0.1985                        | 270.0000 |
| donor    | hvg2000    | Context mean      | pearson_delta           | 0.1413                        | 270.0000 |
| donor    | hvg2000    | PerturbDiff       | pearson_delta           | 0.3499                        | 270.0000 |
| donor    | hvg2000    | Perturbation mean | pearson_delta           | -0.0121                       | 270.0000 |
| donor    | hvg2000    | ST+HVG            | pearson_delta           | 0.3903                        | 270.0000 |
| donor    | hvg2000    | ST+SE             | pearson_delta           | 0.4336                        | 270.0000 |
| donor    | hvg2000    | Stack matched     | pearson_delta           | 0.2417                        | 270.0000 |
| donor    | hvg2000    | CellFlow          | signed_recovery_at_100  | -0.0216                       | 270.0000 |
| donor    | hvg2000    | Context mean      | signed_recovery_at_100  | -0.0524                       | 270.0000 |
| donor    | hvg2000    | PerturbDiff       | signed_recovery_at_100  | -0.1521                       | 270.0000 |
| donor    | hvg2000    | Perturbation mean | signed_recovery_at_100  | 0.3823                        | 270.0000 |
| donor    | hvg2000    | ST+HVG            | signed_recovery_at_100  | 0.3824                        | 270.0000 |
| donor    | hvg2000    | ST+SE             | signed_recovery_at_100  | 0.5733                        | 270.0000 |
| donor    | hvg2000    | Stack matched     | signed_recovery_at_100  | 0.3562                        | 270.0000 |


## DE Top-K 选择补充


主分析基于 common 2000HVG、standard full-prediction 的真实 DE 数分布；Stack matched-sampled 因采样口径不同，不进入 Top-K 主推荐。

| task     | median_Nreal | q25_Nreal | q75_Nreal | frac_Nreal_le_100 | frac_Nreal_ge_200 | recommendation                                              |
| -------- | ------------ | --------- | --------- | ----------------- | ----------------- | ----------------------------------------------------------- |
| celltype | 497.0000     | 150.7500  | 813.7500  | 0.2056            | 0.6778            | Top100 as strict-core main; add Top500/N_real in supplement |
| donor    | 658.0000     | 417.5000  | 970.5000  | 0.0111            | 0.9333            | Top100 as strict-core main; add Top500/N_real in supplement |

结论：`Top100` 更适合作为 high-effect core DEG recovery 主指标；`Top500` 更适合作为 broad DEG recovery 的固定 K 补充，同时保留 `recovery_at_N_real` 作为自适应补充。

![real_de_count_distribution_ecdf_common_hvg2000](de_topk_choice/real_de_count_distribution_ecdf_common_hvg2000.png)

![topk_metric_curves_donor_common_hvg2000](de_topk_choice/topk_metric_curves_donor_common_hvg2000.png)

![topk_metric_curves_celltype_common_hvg2000](de_topk_choice/topk_metric_curves_celltype_common_hvg2000.png)


## 图形


![bar_points_common_hvg2000_celltype](figures/bar_points_common_hvg2000_celltype.png)

![bar_points_common_hvg2000_donor](figures/bar_points_common_hvg2000_donor.png)

![bar_points_native_full_protein_celltype_stse](figures/bar_points_native_full_protein_celltype_stse.png)

![bar_points_native_full_protein_donor_stse](figures/bar_points_native_full_protein_donor_stse.png)

![cytokine_strength_common_hvg2000_celltype](figures/cytokine_strength_common_hvg2000_celltype.png)

![cytokine_strength_common_hvg2000_donor](figures/cytokine_strength_common_hvg2000_donor.png)

![heatmap_common_hvg2000_celltype_delta_cosine_similarity](figures/heatmap_common_hvg2000_celltype_delta_cosine_similarity.png)

![heatmap_common_hvg2000_celltype_pearson_delta](figures/heatmap_common_hvg2000_celltype_pearson_delta.png)

![heatmap_common_hvg2000_celltype_signed_recovery_at_100](figures/heatmap_common_hvg2000_celltype_signed_recovery_at_100.png)

![heatmap_common_hvg2000_donor_delta_cosine_similarity](figures/heatmap_common_hvg2000_donor_delta_cosine_similarity.png)

![heatmap_common_hvg2000_donor_pearson_delta](figures/heatmap_common_hvg2000_donor_pearson_delta.png)

![heatmap_common_hvg2000_donor_signed_recovery_at_100](figures/heatmap_common_hvg2000_donor_signed_recovery_at_100.png)

![radar_common_hvg2000_celltype_available_with_stack](figures/radar_common_hvg2000_celltype_available_with_stack.png)

![radar_common_hvg2000_celltype_complete_nonstack](figures/radar_common_hvg2000_celltype_complete_nonstack.png)

![radar_common_hvg2000_celltype_ppt_all_with_stack](figures/radar_common_hvg2000_celltype_ppt_all_with_stack.png)

![radar_common_hvg2000_celltype_ppt_core_with_stack](figures/radar_common_hvg2000_celltype_ppt_core_with_stack.png)

![radar_common_hvg2000_donor_available_with_stack](figures/radar_common_hvg2000_donor_available_with_stack.png)

![radar_common_hvg2000_donor_complete_nonstack](figures/radar_common_hvg2000_donor_complete_nonstack.png)

![radar_common_hvg2000_donor_ppt_all_with_stack](figures/radar_common_hvg2000_donor_ppt_all_with_stack.png)

![radar_common_hvg2000_donor_ppt_core_with_stack](figures/radar_common_hvg2000_donor_ppt_core_with_stack.png)

![radar_native_effective_celltype_complete_nonstack](figures/radar_native_effective_celltype_complete_nonstack.png)

![radar_native_effective_donor_complete_nonstack](figures/radar_native_effective_donor_complete_nonstack.png)


## 阶段性结论


- Common 2000HVG 是当前最严格的横向主比较；native-space 结果主要回答每个模型原生配置的表现，不能直接替代 common-space 排名。

- ST+HVG 在 donor common-HVG 上的 identity/global effect/distribution covariance 通常较强，说明 unseen donor 下平均扰动方向和结构恢复较稳定。

- PerturbDiff 在 celltype common-HVG 的 perturbation identity 和 global effect 上表现突出，说明跨 celltype 时其扰动识别和平均响应方向恢复有优势。

- CellFlow 在 donor 的 DEG recovery 和 distribution distance 上有竞争力，但 celltype 中 distribution distance 波动更大，提示跨 celltype 分布恢复更困难。

- Perturbation mean baseline 在部分 celltype DEG/distribution 指标上很强，说明很多 cytokine response 有显著 shared perturbation mean 结构；模型若不能超过它，说明 context-specific modulation 学得不足。

- Context mean baseline 的 global effect 接近零或偏弱，主要作为无扰动/弱扰动参照。

- ST+SE native donor/celltype full-protein 的 Cell-Eval 指标可作为补充，显示原生约 18k gene universe 下的 identity/global effect；它必须和 ST+SE extracted 2000HVG 分开解释。Native PCA distribution 当前不报告。

- Stack matched-sampled 结果已经纳入表格，但因采样匹配和 gene overlap 口径特殊，应作为补充分析；主结论仍以 standard full-prediction non-Stack 和 common-HVG 为主。

- Held-out donor/celltype 的点和误差条比单一均值更重要；如果某模型均值高但 held-out spread 大，说明泛化风险更高。
