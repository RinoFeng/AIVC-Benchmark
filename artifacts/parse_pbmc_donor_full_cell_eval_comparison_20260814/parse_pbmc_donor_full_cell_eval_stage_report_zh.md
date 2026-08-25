# Parse-PBMC donor full Cell-Eval 阶段性比较报告

生成时间：2026-08-14

## 数据来源

| model | directory | rows | available columns |
|---|---|---:|---|
| ST_HVG | `/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k/eval_best.ckpt` | 270 | 31 cols |
| ST_SE | `/data/jin_he/benchmark/celleval/cell_eval_full_by_donor` | 270 | 33 cols |
| CellFlow | `/data/zyfeng/State/results/cellflow/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/donor8_train1_val3_test_zeroshot/seed_42/state_matched_official_embeddings_pca/cell_eval_full_by_donor` | 270 | 33 cols |
| PerturbDiff | `/data_fast/jin_he/projects/PerturbDiff/runs/pbmc_donor_zero_shot/from_scratch_pbmc_hvg2000_donor_zero_shot_8train_1val_3test_4gpu/cell_eval/full_by_donor` | 270 | 33 cols |
| Stack | `/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval_by_donor/cell_eval_all_3donors_by_donor` | 270 | 40 cols |
| Baseline_perturbation_mean | `/data/zyfeng/State/results/baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/perturbation_mean` | 270 | 33 cols |
| Baseline_context_mean | `/data/zyfeng/State/results/baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/context_mean` | 270 | 33 cols |

## 可比性说明

- donor 任务均按 Donor3/Donor4/Donor6 拆分，每个 donor 下 90 个 cytokine/perturbation 条目；主要汇总采用 donor x cytokine macro mean。
- 聚合柱状图使用 3 个 donor 的 donor-level macro mean；柱高为 donor 均值，error bar 为 donor 间 SD，离散点为 Donor3/Donor4/Donor6。
- Stack 的原始 cell-eval 输出是 minimal profile；本报告额外读取 `/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval_by_donor/donor_metric_summary`，将其中可映射的 protein-coding custom 指标补入汇总。
- Stack 补充列不是原生 full cell-eval 输出；涉及这些列的图和表应作为 custom/native reference 解读，不应与其他模型的原生 full cell-eval 直接混为同一统计来源。
- ST+SE 和 Stack 均属于 protein-coding/native-space 结果；ST_HVG、CellFlow、PerturbDiff 和两个 baseline 是 HVG2000 口径。
- 因此 DEG overlap/precision/PR-AUC 等强依赖 gene universe 的指标不能把 protein-coding 与 HVG2000 结果直接当作严格公平比较；global error/score 可作为阶段性参考，但最终主表应补 common-HVG 或 common-gene-space 结果。
- 更严格的跨模型结论应补充 common-HVG cell-eval 或使用已有 Cell-Eval+ common gene space 扩展指标。

## Model macro mean 摘要

| model | pearson_delta | mae | mse_delta | overlap_at_N | overlap_at_100 | precision_at_100 | de_direction_match | pr_auc | roc_auc | discrimination_score_l1 | discrimination_score_cosine |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ST_HVG | 0.3075 | 0.02759 | 0.001146 | 0.3831 | 0.1088 | 0.1088 | 0.6416 | 0.4741 | 0.6698 | 0.7531 | 0.7777 |
| ST_SE | 0.4293 | 0.00809 | 0.000463 | 0.4736 | 0.03452 | 0.03452 | 0.691 | 0.5896 | 0.7497 | 0.8247 | 0.8528 |
| CellFlow | 0.08144 | 0.02315 | 0.002565 | 0.2566 | 0.09016 | 0.09015 | 0.5637 | 0.3533 | 0.4923 | 0.5433 | 0.5692 |
| PerturbDiff | 0.09977 | 0.04682 | 0.007997 | 0.2721 | 0.06282 | 0.06281 | 0.5267 | 0.4068 | 0.5987 | 0.6631 | 0.7042 |
| Stack | 0.1532 | 0.1027 | NA | 0.2538 | 0.03152 | 0.03152 | 0.6391 | 0.5151 | 0.6652 | 0.5755 | NA |
| Baseline_perturbation_mean | 0.09289 | 0.05964 | 0.02108 | 0.3733 | 0.08944 | 0.08944 | 0.5368 | 0.4066 | 0.6012 | 0.5798 | 0.5865 |
| Baseline_context_mean | NA | 0.01064 | 0.0009296 | 0.3891 | 0.03822 | 0.03819 | 0.4955 | 0.3558 | 0.4975 | 0.5056 | 0.5056 |

## 主要观察

- `pearson_delta`：最高/最好为 **ST_SE** (0.4293)。
- `mae`：最低/最好为 **ST_SE** (0.00809)。
- `overlap_at_N`：最高/最好为 **ST_SE** (0.4736)。
- `overlap_at_100`：最高/最好为 **ST_HVG** (0.1088)。
- `pr_auc`：最高/最好为 **ST_SE** (0.5896)。
- `roc_auc`：最高/最好为 **ST_SE** (0.7497)。
- `discrimination_score_cosine`：最高/最好为 **ST_SE** (0.8528)。
- `discrimination_score_l1`：最高/最好为 **ST_SE** (0.8247)。
- Donor-specific 表现见 `selected_metrics_by_donor_lines.png`、`selected_metrics_model_donor_boxpoints.png` 和 `heatmap_by_donor_*.png`。
- DEG 类指标需要同时参考 `de_nsig_counts_real/pred`；如果 gene space 不一致，不能只按 overlap 数值排序。

## Donor-specific 观察

| model | donor pattern |
|---|---|
| ST_HVG | Donor6 最强：`pearson_delta=0.419`, `overlap_at_N=0.447`, `pr_auc=0.523`；Donor3 相对最难。 |
| ST_SE | 三个 donor 整体都强；Donor6 的 DEG recovery/PR-AUC 最高，但 `discrimination_score_cosine` 低于 Donor3/4。 |
| CellFlow | Donor6 的 `pearson_delta` 明显高于 Donor3/4，但 `overlap_at_N` 在 Donor4 更高；整体 PR/ROC 低于 State。 |
| PerturbDiff | Donor4 的 `pearson_delta` 和 discrimination 最好；Donor6 的 PR-AUC 略高。 |
| Stack | 补入 custom protein-coding 指标后，`pr_auc=0.515`, `roc_auc=0.665`, `de_direction_match=0.639`；这些指标来自 Stack 自算 summary，需作为 custom/native reference 解读。 |
| Baseline_perturbation_mean | `overlap_at_N` 三个 donor 接近，但 error 明显高于 State/CellFlow；Donor4 MAE 最大。 |
| Baseline_context_mean | MAE 很低但不代表 perturbation response 好；`pearson_delta` 缺失/未定义，discrimination 接近随机或弱水平。 |

## Gene-space / DEG 指标风险

ST+SE 和 Stack 是 protein-coding/native-space 结果；Stack 的补充指标来自 custom summary，ST+SE/Stack 的 `de_nsig_counts_real` 明显高于 HVG2000 模型，说明 gene universe 不同：

| model | mean real significant DE genes | mean predicted significant DE genes |
|---|---:|---:|
| ST_HVG | 711.8 | 1141 |
| ST_SE | 6586 | 6208 |
| CellFlow | 711.8 | 1995 |
| PerturbDiff | 711.8 | 1663 |
| Stack | 4761 | 1951 |
| Baseline_perturbation_mean | 711.8 | 1729 |
| Baseline_context_mean | 711.8 | 1968 |

因此当前阶段可以把 ST+SE/Stack 视为 native-space reference，但若要严格比较 DEG overlap/precision/PR-AUC，需要重新限制到 common 2000 HVG 或在报告中单独标注 native-space。

## 图形汇总

### 雷达图说明

- 雷达图所有轴都做了 min-max 归一化，越外侧越好。
- `MAE` / `MSEΔ` 属于越低越好的指标，绘图时已经反向归一化。
- `radar_hvg2000_core_by_donor.png` 是主要公平比较图，只包含 HVG2000 口径模型。
- `radar_native_reference_core_by_donor_no_stack.png` 加入 ST+SE 作为 protein-coding/native reference，但 DEG 轴不应和 HVG2000 严格等价比较。
- `radar_reference_with_stack_custom_by_donor.png` 使用 Stack 补充目录中的 custom protein-coding 指标补齐更多轴，只作为 reference，不作为纯 cell-eval 主图。

### HVG2000 core radar by donor

![HVG2000 core radar by donor](radar_hvg2000_core_by_donor.png)

### Native reference radar by donor

![Native reference radar by donor](radar_native_reference_core_by_donor_no_stack.png)

### Reference radar with Stack custom metrics

![Reference radar with Stack custom metrics](radar_reference_with_stack_custom_by_donor.png)

### Selected metrics bars with donor points

![Selected metrics bars with donor points](selected_metrics_model_macro_bars.png)

### Selected metrics donor-level box/strip

![Selected metrics donor-level box/strip](selected_metrics_model_donor_boxpoints.png)

### Selected metrics by donor lines

![Selected metrics by donor lines](selected_metrics_by_donor_lines.png)

### Cytokine heatmap: pearson delta

![Cytokine heatmap: pearson delta](cytokine_model_heatmap_pearson_delta_topvar.png)

### Cytokine heatmap: overlap at N

![Cytokine heatmap: overlap at N](cytokine_model_heatmap_overlap_at_N_topvar.png)

### Cytokine heatmap: PR AUC

![Cytokine heatmap: PR AUC](cytokine_model_heatmap_pr_auc_topvar.png)

### Cytokine hard/easy HVG2000

![Cytokine hard/easy HVG2000](cytokine_hard_easy_hvg2000_models.png)

### Cytokine hard/easy reference

![Cytokine hard/easy reference](cytokine_hard_easy_reference_models.png)

### Global metric heatmap

![Global metric heatmap](heatmap_global.png)

### DE overlap heatmap

![DE overlap heatmap](heatmap_deg_overlap.png)

### DE statistic heatmap

![DE statistic heatmap](heatmap_deg_stat.png)

## 输出图表

- `bar_macro_de_direction_match.png`
- `bar_macro_discrimination_score_cosine.png`
- `bar_macro_mae.png`
- `bar_macro_mse_delta.png`
- `bar_macro_overlap_at_100.png`
- `bar_macro_overlap_at_N.png`
- `bar_macro_pearson_delta.png`
- `bar_macro_pr_auc.png`
- `bar_macro_precision_at_100.png`
- `bar_macro_roc_auc.png`
- `cytokine_hard_easy_hvg2000_models.png`
- `cytokine_hard_easy_reference_models.png`
- `cytokine_model_heatmap_discrimination_score_l1_topvar.png`
- `cytokine_model_heatmap_mae_topvar.png`
- `cytokine_model_heatmap_overlap_at_100_topvar.png`
- `cytokine_model_heatmap_overlap_at_N_topvar.png`
- `cytokine_model_heatmap_pearson_delta_topvar.png`
- `cytokine_model_heatmap_pr_auc_topvar.png`
- `cytokine_model_heatmap_roc_auc_topvar.png`
- `heatmap_by_donor_discrimination_score_cosine.png`
- `heatmap_by_donor_mae.png`
- `heatmap_by_donor_overlap_at_N.png`
- `heatmap_by_donor_pearson_delta.png`
- `heatmap_by_donor_pr_auc.png`
- `heatmap_deg_overlap.png`
- `heatmap_deg_stat.png`
- `heatmap_global.png`
- `radar_hvg2000_core_by_donor.png`
- `radar_native_reference_core_by_donor_no_stack.png`
- `radar_reference_with_stack_custom_by_donor.png`
- `selected_metrics_by_donor_lines.png`
- `selected_metrics_model_donor_boxpoints.png`
- `selected_metrics_model_macro_bars.png`

## 输出表格

- `cytokine_difficulty_hvg2000_models.csv`
- `cytokine_difficulty_reference_models.csv`
- `donor_full_cell_eval_all_per_perturbation.csv`
- `donor_full_cell_eval_model_donor_mean_sd.csv`
- `donor_full_cell_eval_model_metric_ranks.csv`
- `donor_full_cell_eval_nonnull_counts.csv`
- `donor_full_cell_eval_per_model_cytokine_macro_mean.csv`
- `donor_full_cell_eval_per_model_donor_macro_mean.csv`
- `donor_full_cell_eval_per_model_macro_mean.csv`
- `source_manifest.csv`
