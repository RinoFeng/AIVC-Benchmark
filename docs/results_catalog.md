# 结果目录

## 推荐阅读顺序

1. [最终综合报告（Markdown）](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/parse_pbmc_virtual_cell_evaluation_final_report_zh.md)
2. [最终综合报告（PDF）](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/parse_pbmc_virtual_cell_evaluation_final_report_zh.pdf)
3. [Common-HVG 主表](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/main_common_hvg2000_task_model_summary_wide.csv)
4. [Native-space 主表](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/main_native_space_task_model_summary_wide.csv)
5. [指标相关性](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/main_metric_empirical_correlations_common_hvg2000.csv)

## 主结果表

| 文件 | 内容 |
|---|---|
| `main_common_hvg2000_task_model_summary_wide.csv` | donor/celltype × model 的 common-space macro 指标 |
| `main_native_space_task_model_summary_wide.csv` | 各模型原生 gene-space 汇总 |
| `best_model_by_metric_common_hvg2000.csv` | 每个任务和指标的 common-space 最优模型 |
| `best_model_by_metric_native_space.csv` | native-space 数值最优项，需结合 gene-space 解读 |
| `layer_scores_common_hvg2000_nonstack.csv` | 非 Stack 模型的分层归一化得分 |
| `metric_context_macro_by_heldout.csv` | 每个 held-out donor/cell type 的 macro 表现 |
| `heldout_heterogeneity_summary.csv` | held-out context 异质性摘要 |

根目录：
[`artifacts/parse_pbmc_all_completed_metrics_report_20260819`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819)

## 关键图片

### Common 2000 HVG

- Donor bar + raw points：
  [`bar_points_common_hvg2000_donor.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/bar_points_common_hvg2000_donor.png)
- Celltype bar + raw points：
  [`bar_points_common_hvg2000_celltype.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/bar_points_common_hvg2000_celltype.png)
- Donor radar with Stack：
  [`radar_common_hvg2000_donor_available_with_stack.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/radar_common_hvg2000_donor_available_with_stack.png)
- Celltype radar with Stack：
  [`radar_common_hvg2000_celltype_available_with_stack.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/radar_common_hvg2000_celltype_available_with_stack.png)

### Native space

- Donor：
  [`bar_native_core_donor_all_available.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/bar_native_core_donor_all_available.png)
- Celltype：
  [`bar_native_core_celltype_all_available.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/bar_native_core_celltype_all_available.png)
- ST+SE full-protein donor：
  [`radar_native_full_protein_donor_stse.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/radar_native_full_protein_donor_stse.png)
- ST+SE full-protein celltype：
  [`radar_native_full_protein_celltype_stse.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/radar_native_full_protein_celltype_stse.png)

### Heterogeneity 与 cytokine

- Held-out heatmaps：`figures/heatmap_common_hvg2000_*`
- Cytokine strength：`figures/cytokine_strength_common_hvg2000_*`
- Model vs baseline：
  [`cytokine_model_vs_baseline_two_metrics_common_hvg2000.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/cytokine_model_vs_baseline_two_metrics_common_hvg2000.png)
- 训练细胞数、测试细胞数、真实 DEG 数与超越 baseline 的关系：
  [`cytokine_baseline_group_factor_boxplots_common_hvg2000.png`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/figures/cytokine_baseline_group_factor_boxplots_common_hvg2000.png)

### DE Top-K

- [Top-K 选择说明](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/de_topk_choice/de_topk_choice_analysis_zh.md)
- [真实 DE 数 ECDF](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/de_topk_choice/real_de_count_distribution_ecdf_common_hvg2000.png)
- [Donor Top-K curves](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/de_topk_choice/topk_metric_curves_donor_common_hvg2000.png)
- [Celltype Top-K curves](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/de_topk_choice/topk_metric_curves_celltype_common_hvg2000.png)

## 历史阶段结果

- Donor full Cell-Eval 比较：
  [`artifacts/parse_pbmc_donor_full_cell_eval_comparison_20260814`](../artifacts/parse_pbmc_donor_full_cell_eval_comparison_20260814)
- 非 Stack 扩展指标阶段：
  [`artifacts/parse_pbmc_nonstack_metrics_comparison_20260818`](../artifacts/parse_pbmc_nonstack_metrics_comparison_20260818)
- 指标框架与 sanity check：
  [`artifacts/metrics_framework`](../artifacts/metrics_framework)
- 任务完成状态：[`artifacts/status`](../artifacts/status)

历史报告可能使用早于最终修正的数据或缺少后补模型。正式引用结论时以 20260819 最终报告和
对应 source manifest 为准。
