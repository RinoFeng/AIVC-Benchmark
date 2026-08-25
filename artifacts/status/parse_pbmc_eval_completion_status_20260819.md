# Parse-PBMC evaluation completion status, excluding Stack

检查时间：2026-08-24

判定规则：只根据日志尾部和产物文件判断，不使用进程表。`Cell-Eval full` 要求每个 held-out context 有 `*_results.csv`、`*_agg_results.csv`、`*_real_de.csv`、`*_pred_de.csv`。`Cell-Eval+` 要求 `delta`、`distribution`、`de_recovery` 三类输出齐全。

## 总览

| 模型 | gene space | donor Cell-Eval full | donor Cell-Eval+ | celltype Cell-Eval full | celltype Cell-Eval+ | 备注 |
|---|---|---|---|---|---|---|
| ST+HVG | native = 2000HVG | 完成 | 完成 | 完成 | 完成 | ST+HVG 的 native space 本身就是 HVG2000。 |
| ST+SE | native full/protein | 完成 | 未作为主口径完成 | 完成 | 待运行（delta/DE；无 native PCA） | celltype 四个 held-out context 的 full Cell-Eval 已完成；native Cell-Eval+ 不复用 common-HVG frozen PCA。 |
| ST+SE | extracted 2000HVG | 完成 | 完成 | 完成 | 完成 | 从 ST+SE full-space adata 提取 2000HVG 后重跑，作为 common-space 主比较。 |
| CellFlow | native = 2000HVG | 完成 | 完成 | 完成 | 完成 | CellFlow 当前评估口径为 HVG2000。 |
| PerturbDiff | native = 2000HVG | 完成 | 完成 | 完成 | 完成 | donor/celltype 的 Cell-Eval+ 已于 2026-08-18 补齐。 |
| perturbation_mean_baseline | native = 2000HVG | 完成 | 完成 | 完成 | 完成 | baseline 主比较口径为 HVG2000。 |
| context_mean_baseline | native = 2000HVG | 完成 | 完成 | 完成 | 完成 | baseline 主比较口径为 HVG2000。 |

## 关键产物位置

| 项目 | 路径 |
|---|---|
| ST+HVG / CellFlow / baselines Cell-Eval+ | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus` |
| PerturbDiff Cell-Eval+ | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_pending_cell_eval_plus_20260817/PerturbDiff` |
| ST+SE native donor Cell-Eval full | `/data/jin_he/benchmark/celleval/cell_eval_full_by_donor` |
| ST+SE native celltype Cell-Eval full | `/data_fast/jin_he/projects/celleval/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k` |
| ST+SE native celltype Cell-Eval+ 目标目录 | `/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_full_protein_native/celltype/cell_eval_plus_by_celltype` |
| ST+SE 2000HVG donor Cell-Eval full/+ | `/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_hvg2000_clean/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k/eval_best.ckpt` |
| ST+SE 2000HVG celltype Cell-Eval full/+ | `/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_hvg2000_clean/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt` |
| Frozen PCA / HVG gene list | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates` |

## ST+SE 2000HVG 最新状态

| task | hvg pair | Cell-Eval full | Cell-Eval+ | held-out contexts |
|---|---|---|---|---|
| donor | 完成 | 完成 | 完成 | Donor3, Donor4, Donor6 |
| celltype | 完成 | 完成 | 完成 | B Intermediate/Memory, CD4 Memory, CD14 Mono, pDC |

## ST+SE native full-protein celltype 最新状态

四个 held-out celltype 的 `results.csv`、`agg_results.csv`、`real_de.csv` 和 `pred_de.csv` 已齐全。Native-space 宏平均 Cell-Eval 为：PDS cosine `0.956`、Pearson delta `0.364`、Overlap@100 `0.006`。约 18k gene universe 下的 Top100 不应与 common 2000HVG Top100 直接比较。

Cell-Eval+ 尚未生成。后续只补 delta 与 DE-recovery；PCA/distribution 暂不运行，以免误用 common-HVG frozen PCA。

ST+SE 2000HVG 使用同一套 frozen PCA 与 MMD gamma：

| task | PCA | MMD gamma |
|---|---|---|
| donor | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/eval_pca.joblib` | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/mmd_gamma.json` |
| celltype | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/eval_pca.joblib` | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/mmd_gamma.json` |

## 当前可用于主比较的范围

主比较建议限定为 common 2000HVG：ST+HVG、ST+SE extracted 2000HVG、CellFlow、PerturbDiff、perturbation mean baseline、context mean baseline。ST+SE native full/protein donor 与 celltype Cell-Eval 只作为 supplementary，不应直接和 HVG2000 主表混排。
