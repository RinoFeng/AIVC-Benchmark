# 全量代码目录

> 由 `python tools/build_code_catalog.py` 自动生成。核心脚本的可靠示例见
> [`script_reference.md`](script_reference.md)。无统一 CLI 的历史脚本可能包含服务器绝对路径，
> 执行前必须先检查文件顶部常量，不能把本目录当作可直接批量运行的命令清单。

## Core code: CellFlow

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`code/cellflow/CellFlow_Pipeline_use_env.sh`](../code/cellflow/CellFlow_Pipeline_use_env.sh) | CellFlow Pipeline use env | environment variables + `bash code/cellflow/CellFlow_Pipeline_use_env.sh` |
| [`code/cellflow/prepare_cellflow_notebook.py`](../code/cellflow/prepare_cellflow_notebook.py) | prepare cellflow notebook | `python code/cellflow/prepare_cellflow_notebook.py --help` |
| [`code/cellflow/run_parse_pbmc_cellflow_cell_eval.sh`](../code/cellflow/run_parse_pbmc_cellflow_cell_eval.sh) | run parse pbmc cellflow cell eval | environment variables + `bash code/cellflow/run_parse_pbmc_cellflow_cell_eval.sh` |

## Core code: analysis and reporting

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`code/state/add_cellflow_original_condition_to_report.py`](../code/state/add_cellflow_original_condition_to_report.py) | add cellflow original condition to report | `python code/state/add_cellflow_original_condition_to_report.py` (inspect file constants first) |
| [`code/state/add_cellflow_validation_to_integrated_report.py`](../code/state/add_cellflow_validation_to_integrated_report.py) | add cellflow validation to integrated report | `python code/state/add_cellflow_validation_to_integrated_report.py` (inspect file constants first) |
| [`code/state/add_no_cellflow_integrated_plots.py`](../code/state/add_no_cellflow_integrated_plots.py) | add no cellflow integrated plots | `python code/state/add_no_cellflow_integrated_plots.py` (inspect file constants first) |
| [`code/state/add_runtime_to_integrated_report.py`](../code/state/add_runtime_to_integrated_report.py) | add runtime to integrated report | `python code/state/add_runtime_to_integrated_report.py` (inspect file constants first) |
| [`code/state/analyze_celltype_zeroshot_variation.py`](../code/state/analyze_celltype_zeroshot_variation.py) | analyze celltype zeroshot variation | `python code/state/analyze_celltype_zeroshot_variation.py` (inspect file constants first) |
| [`code/state/analyze_parse_pbmc_cytokine_predictability_20260820.py`](../code/state/analyze_parse_pbmc_cytokine_predictability_20260820.py) | analyze parse pbmc cytokine predictability 20260820 | `python code/state/analyze_parse_pbmc_cytokine_predictability_20260820.py` (inspect file constants first) |
| [`code/state/analyze_parse_pbmc_de_topk_choice_20260819.py`](../code/state/analyze_parse_pbmc_de_topk_choice_20260819.py) | Analyze whether fixed DE top-K choices are appropriate for Parse-PBMC. | `python code/state/analyze_parse_pbmc_de_topk_choice_20260819.py` (inspect file constants first) |
| [`code/state/analyze_parse_pbmc_perturbation_difficulty.py`](../code/state/analyze_parse_pbmc_perturbation_difficulty.py) | Analyze how perturbation cell counts and effect size relate to prediction quality. | `python code/state/analyze_parse_pbmc_perturbation_difficulty.py` (inspect file constants first) |
| [`code/state/compare_parse_pbmc_donor_full_cell_eval.py`](../code/state/compare_parse_pbmc_donor_full_cell_eval.py) | compare parse pbmc donor full cell eval | `python code/state/compare_parse_pbmc_donor_full_cell_eval.py` (inspect file constants first) |
| [`code/state/compare_parse_pbmc_state_cellflow_baselines.py`](../code/state/compare_parse_pbmc_state_cellflow_baselines.py) | Summarize Parse-PBMC State ST+HVG, CellFlow, and mean-baseline cell-eval metrics. | `python code/state/compare_parse_pbmc_state_cellflow_baselines.py` (inspect file constants first) |
| [`code/state/compare_state_cellflow_donor_cytokine_coverage.py`](../code/state/compare_state_cellflow_donor_cytokine_coverage.py) | compare state cellflow donor cytokine coverage | `python code/state/compare_state_cellflow_donor_cytokine_coverage.py` (inspect file constants first) |
| [`code/state/generate_aivc_pharma_early_rnd_slides_20260819.py`](../code/state/generate_aivc_pharma_early_rnd_slides_20260819.py) | generate aivc pharma early rnd slides 20260819 | `python code/state/generate_aivc_pharma_early_rnd_slides_20260819.py` (inspect file constants first) |
| [`code/state/generate_aivc_ziyao_reuse_report_figures_20260819.py`](../code/state/generate_aivc_ziyao_reuse_report_figures_20260819.py) | generate aivc ziyao reuse report figures 20260819 | `python code/state/generate_aivc_ziyao_reuse_report_figures_20260819.py` (inspect file constants first) |
| [`code/state/generate_aivc_ziyao_slides_20260819.py`](../code/state/generate_aivc_ziyao_slides_20260819.py) | generate aivc ziyao slides 20260819 | `python code/state/generate_aivc_ziyao_slides_20260819.py` (inspect file constants first) |
| [`code/state/generate_internship_final_presentation_20260821.py`](../code/state/generate_internship_final_presentation_20260821.py) | generate internship final presentation 20260821 | `python code/state/generate_internship_final_presentation_20260821.py` (inspect file constants first) |
| [`code/state/generate_internship_final_presentation_henlius_20260824.py`](../code/state/generate_internship_final_presentation_henlius_20260824.py) | Build the internship final presentation on the supplied Henlius template. | `python code/state/generate_internship_final_presentation_henlius_20260824.py` (inspect file constants first) |
| [`code/state/generate_parse_pbmc_final_evaluation_report_20260819.py`](../code/state/generate_parse_pbmc_final_evaluation_report_20260819.py) | generate parse pbmc final evaluation report 20260819 | `python code/state/generate_parse_pbmc_final_evaluation_report_20260819.py` (inspect file constants first) |
| [`code/state/plot_parse_pbmc_context_zeroshot_cell_eval_comparison.py`](../code/state/plot_parse_pbmc_context_zeroshot_cell_eval_comparison.py) | plot parse pbmc context zeroshot cell eval comparison | `python code/state/plot_parse_pbmc_context_zeroshot_cell_eval_comparison.py` (inspect file constants first) |
| [`code/state/plot_parse_pbmc_four_task_loss.py`](../code/state/plot_parse_pbmc_four_task_loss.py) | plot parse pbmc four task loss | `python code/state/plot_parse_pbmc_four_task_loss.py` (inspect file constants first) |
| [`code/state/plot_parse_pbmc_nonstack_metrics_20260818.py`](../code/state/plot_parse_pbmc_nonstack_metrics_20260818.py) | Summarize non-Stack Parse-PBMC cell-eval and Cell-Eval+ metrics. | `python code/state/plot_parse_pbmc_nonstack_metrics_20260818.py` (inspect file constants first) |
| [`code/state/plot_parse_pbmc_pca_by_donor_celltype.py`](../code/state/plot_parse_pbmc_pca_by_donor_celltype.py) | plot parse pbmc pca by donor celltype | `python code/state/plot_parse_pbmc_pca_by_donor_celltype.py --help` |
| [`code/state/plot_parse_pbmc_state_baseline_comparison.py`](../code/state/plot_parse_pbmc_state_baseline_comparison.py) | Summarize Parse-PBMC State vs mean-baseline cell-eval results. | `python code/state/plot_parse_pbmc_state_baseline_comparison.py` (inspect file constants first) |
| [`code/state/plot_state_training_metrics.py`](../code/state/plot_state_training_metrics.py) | plot state training metrics | `python code/state/plot_state_training_metrics.py --help` |
| [`code/state/summarize_parse_pbmc_all_completed_metrics_20260819.py`](../code/state/summarize_parse_pbmc_all_completed_metrics_20260819.py) | Summarize completed Parse-PBMC Cell-Eval and Cell-Eval+ results. | `python code/state/summarize_parse_pbmc_all_completed_metrics_20260819.py` (inspect file constants first) |
| [`code/state/summarize_parse_pbmc_context_zeroshot_reruns.py`](../code/state/summarize_parse_pbmc_context_zeroshot_reruns.py) | summarize parse pbmc context zeroshot reruns | `python code/state/summarize_parse_pbmc_context_zeroshot_reruns.py` (inspect file constants first) |
| [`code/state/summarize_parse_pbmc_donor_cytokine_coverage.py`](../code/state/summarize_parse_pbmc_donor_cytokine_coverage.py) | Summarize Parse-PBMC donor-cytokine coverage State ST+HVG results. | `python code/state/summarize_parse_pbmc_donor_cytokine_coverage.py` (inspect file constants first) |
| [`code/state/summarize_parse_pbmc_integrated_report.py`](../code/state/summarize_parse_pbmc_integrated_report.py) | summarize parse pbmc integrated report | `python code/state/summarize_parse_pbmc_integrated_report.py` (inspect file constants first) |
| [`code/state/write_parse_pbmc_nonstack_metrics_report_20260818.py`](../code/state/write_parse_pbmc_nonstack_metrics_report_20260818.py) | write parse pbmc nonstack metrics report 20260818 | `python code/state/write_parse_pbmc_nonstack_metrics_report_20260818.py` (inspect file constants first) |

## Core code: baselines

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`code/state/compute_mean_baselines.py`](../code/state/compute_mean_baselines.py) | Compute simple mean baselines for State-style benchmark splits. | `python code/state/compute_mean_baselines.py --help` |
| [`code/state/compute_state_official_mean_baselines.py`](../code/state/compute_state_official_mean_baselines.py) | Build State-style official mean baselines from an h5ad + split manifest. | `python code/state/compute_state_official_mean_baselines.py --help` |
| [`code/state/run_parse_pbmc_baseline_rerun.sh`](../code/state/run_parse_pbmc_baseline_rerun.sh) | run parse pbmc baseline rerun | environment variables + `bash code/state/run_parse_pbmc_baseline_rerun.sh` |
| [`code/state/run_parse_pbmc_donor_baseline_rerun.sh`](../code/state/run_parse_pbmc_donor_baseline_rerun.sh) | run parse pbmc donor baseline rerun | environment variables + `bash code/state/run_parse_pbmc_donor_baseline_rerun.sh` |

## Core code: data utilities

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`code/state/build_split_manifest.py`](../code/state/build_split_manifest.py) | Build benchmark split manifests for State-style perturbation experiments. | `python code/state/build_split_manifest.py --help` |
| [`code/state/extract_h5ad_to_gene_list_clean.py`](../code/state/extract_h5ad_to_gene_list_clean.py) | extract h5ad to gene list clean | `python code/state/extract_h5ad_to_gene_list_clean.py --help` |
| [`code/state/extract_h5ad_to_gene_list_stream_rows.py`](../code/state/extract_h5ad_to_gene_list_stream_rows.py) | extract h5ad to gene list stream rows | `python code/state/extract_h5ad_to_gene_list_stream_rows.py --help` |
| [`code/state/extract_h5ad_to_se_protein_gene_space_fast.py`](../code/state/extract_h5ad_to_se_protein_gene_space_fast.py) | Fast column filter for large CSR h5ad files using SE protein gene keys. | `python code/state/extract_h5ad_to_se_protein_gene_space_fast.py --help` |
| [`code/state/extract_hvg_only_h5ad.py`](../code/state/extract_hvg_only_h5ad.py) | Create a compact HVG-only h5ad from a State processed h5ad. | `python code/state/extract_hvg_only_h5ad.py --help` |
| [`code/state/extract_raw_h5ad_to_hvg_list_fast.py`](../code/state/extract_raw_h5ad_to_hvg_list_fast.py) | extract raw h5ad to hvg list fast | `python code/state/extract_raw_h5ad_to_hvg_list_fast.py --help` |
| [`code/state/extract_single_h5ad_to_gene_list_clean.py`](../code/state/extract_single_h5ad_to_gene_list_clean.py) | extract single h5ad to gene list clean | `python code/state/extract_single_h5ad_to_gene_list_clean.py --help` |
| [`code/state/filter_h5ad_to_se_protein_genes.py`](../code/state/filter_h5ad_to_se_protein_genes.py) | Filter a large h5ad to genes present in State Encoder protein_embeddings.pt. | `python code/state/filter_h5ad_to_se_protein_genes.py --help` |
| [`code/state/inspect_h5ad_h5py_light.py`](../code/state/inspect_h5ad_h5py_light.py) | inspect h5ad h5py light | `python code/state/inspect_h5ad_h5py_light.py --help` |
| [`code/state/plot_parse_pbmc_context_donor_sorted_results.py`](../code/state/plot_parse_pbmc_context_donor_sorted_results.py) | plot parse pbmc context donor sorted results | `python code/state/plot_parse_pbmc_context_donor_sorted_results.py` (inspect file constants first) |
| [`code/state/plot_parse_pbmc_context_zeroshot_sorted_consecutive_results.py`](../code/state/plot_parse_pbmc_context_zeroshot_sorted_consecutive_results.py) | plot parse pbmc context zeroshot sorted consecutive results | `python code/state/plot_parse_pbmc_context_zeroshot_sorted_consecutive_results.py` (inspect file constants first) |
| [`code/state/run_extract_parse_pbmc_hvg_only.sh`](../code/state/run_extract_parse_pbmc_hvg_only.sh) | run extract parse pbmc hvg only | environment variables + `bash code/state/run_extract_parse_pbmc_hvg_only.sh` |
| [`code/state/run_extract_parse_pbmc_raw_to_se_protein_gene_space.sh`](../code/state/run_extract_parse_pbmc_raw_to_se_protein_gene_space.sh) | run extract parse pbmc raw to se protein gene space | environment variables + `bash code/state/run_extract_parse_pbmc_raw_to_se_protein_gene_space.sh` |
| [`code/state/sample_h5ad_pair_for_cell_eval.py`](../code/state/sample_h5ad_pair_for_cell_eval.py) | Create sampled pred/real h5ad pairs for faster cell-eval. | `python code/state/sample_h5ad_pair_for_cell_eval.py --help` |
| [`code/state/sort_h5ad_by_obs_columns.py`](../code/state/sort_h5ad_by_obs_columns.py) | sort h5ad by obs columns | `python code/state/sort_h5ad_by_obs_columns.py --help` |
| [`code/state/sort_h5ad_by_obs_columns_highmem_dense.py`](../code/state/sort_h5ad_by_obs_columns_highmem_dense.py) | sort h5ad by obs columns highmem dense | `python code/state/sort_h5ad_by_obs_columns_highmem_dense.py --help` |
| [`code/state/sort_h5ad_shards_for_consecutive_loading.py`](../code/state/sort_h5ad_shards_for_consecutive_loading.py) | sort h5ad shards for consecutive loading | `python code/state/sort_h5ad_shards_for_consecutive_loading.py --help` |
| [`code/state/split_dense_h5ad_by_categorical_obs_stream.py`](../code/state/split_dense_h5ad_by_categorical_obs_stream.py) | Stream-split a dense H5AD by a categorical obs column. | `python code/state/split_dense_h5ad_by_categorical_obs_stream.py --help` |
| [`code/state/split_h5ad_by_obs_column_for_cell_eval.py`](../code/state/split_h5ad_by_obs_column_for_cell_eval.py) | Split paired cell-eval AnnData files by an obs column. | `python code/state/split_h5ad_by_obs_column_for_cell_eval.py --help` |
| [`code/state/split_h5ad_by_obs_values.py`](../code/state/split_h5ad_by_obs_values.py) | Split a large h5ad into one file per obs-column value. | `python code/state/split_h5ad_by_obs_values.py --help` |
| [`code/state/split_h5ad_by_obs_values_highmem.py`](../code/state/split_h5ad_by_obs_values_highmem.py) | High-memory splitter for a large h5ad. | `python code/state/split_h5ad_by_obs_values_highmem.py --help` |
| [`code/state/split_sparse_h5ad_by_categorical_obs.py`](../code/state/split_sparse_h5ad_by_categorical_obs.py) | Split a sparse CSR h5ad by a categorical obs column without loading X fully. | `python code/state/split_sparse_h5ad_by_categorical_obs.py --help` |
| [`code/state/validate_h5ad_group_contiguity.py`](../code/state/validate_h5ad_group_contiguity.py) | validate h5ad group contiguity | `python code/state/validate_h5ad_group_contiguity.py --help` |
| [`code/state/validate_split_manifest.py`](../code/state/validate_split_manifest.py) | Validate benchmark split manifests produced by build_split_manifest.py. | `python code/state/validate_split_manifest.py --help` |

## Core code: evaluation

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`code/state/compute_cell_eval_plus_de_recovery_metrics.py`](../code/state/compute_cell_eval_plus_de_recovery_metrics.py) | compute cell eval plus de recovery metrics | `python code/state/compute_cell_eval_plus_de_recovery_metrics.py --help` |
| [`code/state/compute_cell_eval_plus_delta_metrics.py`](../code/state/compute_cell_eval_plus_delta_metrics.py) | compute cell eval plus delta metrics | `python code/state/compute_cell_eval_plus_delta_metrics.py --help` |
| [`code/state/compute_cell_eval_plus_distribution_metrics.py`](../code/state/compute_cell_eval_plus_distribution_metrics.py) | compute cell eval plus distribution metrics | `python code/state/compute_cell_eval_plus_distribution_metrics.py --help` |
| [`code/state/fit_frozen_eval_pca_from_h5ad.py`](../code/state/fit_frozen_eval_pca_from_h5ad.py) | fit frozen eval pca from h5ad | `python code/state/fit_frozen_eval_pca_from_h5ad.py --help` |
| [`code/state/run_cell_eval_plus_all_for_pair.sh`](../code/state/run_cell_eval_plus_all_for_pair.sh) | Generic Cell-Eval+ wrapper for one pred/real AnnData pair. | environment variables + `bash code/state/run_cell_eval_plus_all_for_pair.sh` |
| [`code/state/run_cell_eval_plus_donor1_fewshot_state.sh`](../code/state/run_cell_eval_plus_donor1_fewshot_state.sh) | run cell eval plus donor1 fewshot state | `bash code/state/run_cell_eval_plus_donor1_fewshot_state.sh` (inspect header/path variables first) |

## Core code: other

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`code/state/Pipeline.sh`](../code/state/Pipeline.sh) | Pipeline | environment variables + `bash code/state/Pipeline.sh` |
| [`code/state/Pipeline_use_env.sh`](../code/state/Pipeline_use_env.sh) | Pipeline use env | environment variables + `bash code/state/Pipeline_use_env.sh` |
| [`code/state/add_var_aliases_for_cell_load.py`](../code/state/add_var_aliases_for_cell_load.py) | add var aliases for cell load | `python code/state/add_var_aliases_for_cell_load.py --help` |
| [`code/state/archive_state_prediction_adatas_to_datafast.sh`](../code/state/archive_state_prediction_adatas_to_datafast.sh) | Archive/move State prediction AnnData files from /data to /data_fast. | environment variables + `bash code/state/archive_state_prediction_adatas_to_datafast.sh` |
| [`code/state/build_parse_pbmc_context_zeroshot_reruns.py`](../code/state/build_parse_pbmc_context_zeroshot_reruns.py) | build parse pbmc context zeroshot reruns | `python code/state/build_parse_pbmc_context_zeroshot_reruns.py --help` |
| [`code/state/build_parse_pbmc_donor_cytokine_coverage.py`](../code/state/build_parse_pbmc_donor_cytokine_coverage.py) | build parse pbmc donor cytokine coverage | `python code/state/build_parse_pbmc_donor_cytokine_coverage.py --help` |
| [`code/state/compress_intermediate_candidates.sh`](../code/state/compress_intermediate_candidates.sh) | Non-destructive compressor for large intermediate files under /data/zyfeng. | environment variables + `bash code/state/compress_intermediate_candidates.sh` |
| [`code/state/create_parse_pbmc_target_bundle.py`](../code/state/create_parse_pbmc_target_bundle.py) | create parse pbmc target bundle | `python code/state/create_parse_pbmc_target_bundle.py --help` |
| [`code/state/export_markdown_to_basic_pdf.py`](../code/state/export_markdown_to_basic_pdf.py) | export markdown to basic pdf | `python code/state/export_markdown_to_basic_pdf.py --help` |
| [`code/state/run_parse_pbmc_pca_donor_celltype.sh`](../code/state/run_parse_pbmc_pca_donor_celltype.sh) | run parse pbmc pca donor celltype | environment variables + `bash code/state/run_parse_pbmc_pca_donor_celltype.sh` |
| [`code/state/sample_stack_h5ad_pair_matched_stratified.py`](../code/state/sample_stack_h5ad_pair_matched_stratified.py) | Create Stack pred/real matched sampled h5ad pairs with optional HVG overlap. | `python code/state/sample_stack_h5ad_pair_matched_stratified.py --help` |
| [`code/state/subset_st_se_adatas_to_hvg2000.py`](../code/state/subset_st_se_adatas_to_hvg2000.py) | Subset ST+SE prediction/real AnnData outputs to genes shared with State HVGs. | `python code/state/subset_st_se_adatas_to_hvg2000.py --help` |

## Repository tools

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`tools/build_code_catalog.py`](../tools/build_code_catalog.py) | Generate a searchable Markdown catalog for every Python and Shell script. | `python tools/build_code_catalog.py --help` |
| [`tools/build_inventory.sh`](../tools/build_inventory.sh) | build inventory | `bash tools/build_inventory.sh` (inspect header/path variables first) |
| [`tools/sync_selected_artifacts.sh`](../tools/sync_selected_artifacts.sh) | sync selected artifacts | `bash tools/sync_selected_artifacts.sh` (inspect header/path variables first) |
| [`tools/validate_benchmark_repo.py`](../tools/validate_benchmark_repo.py) | Dependency-free structural validation for the AIVC benchmark repository. | `python tools/validate_benchmark_repo.py` (inspect file constants first) |
| [`tools/validate_benchmark_repo.sh`](../tools/validate_benchmark_repo.sh) | validate benchmark repo | environment variables + `bash tools/validate_benchmark_repo.sh` |

## Workflow: CellFlow

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`workflows/cellflow_parse_pbmc/00_build_prepared_dataset.sh`](../workflows/cellflow_parse_pbmc/00_build_prepared_dataset.sh) | 00 build prepared dataset | environment variables + `bash workflows/cellflow_parse_pbmc/00_build_prepared_dataset.sh` |
| [`workflows/cellflow_parse_pbmc/01_build_cellflow_manifests.sh`](../workflows/cellflow_parse_pbmc/01_build_cellflow_manifests.sh) | 01 build cellflow manifests | environment variables + `bash workflows/cellflow_parse_pbmc/01_build_cellflow_manifests.sh` |
| [`workflows/cellflow_parse_pbmc/build_protein_hvg2000_cellflow_prepared.py`](../workflows/cellflow_parse_pbmc/build_protein_hvg2000_cellflow_prepared.py) | build protein hvg2000 cellflow prepared | `python workflows/cellflow_parse_pbmc/build_protein_hvg2000_cellflow_prepared.py --help` |
| [`workflows/cellflow_parse_pbmc/make_cellflow_compatible_manifest.py`](../workflows/cellflow_parse_pbmc/make_cellflow_compatible_manifest.py) | make cellflow compatible manifest | `python workflows/cellflow_parse_pbmc/make_cellflow_compatible_manifest.py --help` |
| [`workflows/cellflow_parse_pbmc/run_cell_eval_celltype_by_celltype.sh`](../workflows/cellflow_parse_pbmc/run_cell_eval_celltype_by_celltype.sh) | CellFlow celltype zero-shot evaluation grouped by held-out cell_type. | environment variables + `bash workflows/cellflow_parse_pbmc/run_cell_eval_celltype_by_celltype.sh` |
| [`workflows/cellflow_parse_pbmc/run_cell_eval_donor_by_donor.sh`](../workflows/cellflow_parse_pbmc/run_cell_eval_donor_by_donor.sh) | CellFlow donor zero-shot evaluation grouped by held-out donor. | environment variables + `bash workflows/cellflow_parse_pbmc/run_cell_eval_donor_by_donor.sh` |
| [`workflows/cellflow_parse_pbmc/run_donor_celltype_parallel_gpu0_gpu2.sh`](../workflows/cellflow_parse_pbmc/run_donor_celltype_parallel_gpu0_gpu2.sh) | run donor celltype parallel gpu0 gpu2 | `bash workflows/cellflow_parse_pbmc/run_donor_celltype_parallel_gpu0_gpu2.sh` (inspect header/path variables first) |
| [`workflows/cellflow_parse_pbmc/run_one.sh`](../workflows/cellflow_parse_pbmc/run_one.sh) | run one | environment variables + `bash workflows/cellflow_parse_pbmc/run_one.sh` |
| [`workflows/cellflow_parse_pbmc/run_predict_eval_full_sequential.sh`](../workflows/cellflow_parse_pbmc/run_predict_eval_full_sequential.sh) | run predict eval full sequential | `bash workflows/cellflow_parse_pbmc/run_predict_eval_full_sequential.sh` (inspect header/path variables first) |

## Workflow: State / Parse-PBMC

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`workflows/state_parse_pbmc/baselines_st_hvg/run_all_baselines_sequential.sh`](../workflows/state_parse_pbmc/baselines_st_hvg/run_all_baselines_sequential.sh) | run all baselines sequential | `bash workflows/state_parse_pbmc/baselines_st_hvg/run_all_baselines_sequential.sh` (inspect header/path variables first) |
| [`workflows/state_parse_pbmc/baselines_st_hvg/run_one_baseline_cell_eval.sh`](../workflows/state_parse_pbmc/baselines_st_hvg/run_one_baseline_cell_eval.sh) | run one baseline cell eval | `bash run_one_baseline_cell_eval.sh <donor\|celltype>` |
| [`workflows/state_parse_pbmc/baselines_st_hvg/summarize_baselines_vs_st_hvg.py`](../workflows/state_parse_pbmc/baselines_st_hvg/summarize_baselines_vs_st_hvg.py) | summarize baselines vs st hvg | `python workflows/state_parse_pbmc/baselines_st_hvg/summarize_baselines_vs_st_hvg.py` (inspect file constants first) |
| [`workflows/state_parse_pbmc/st_hvg/00_prepare_sorted_h5ad_and_toml.sh`](../workflows/state_parse_pbmc/st_hvg/00_prepare_sorted_h5ad_and_toml.sh) | 00 prepare sorted h5ad and toml | environment variables + `bash workflows/state_parse_pbmc/st_hvg/00_prepare_sorted_h5ad_and_toml.sh` |
| [`workflows/state_parse_pbmc/st_hvg/01_run_one_train_predict_full.sh`](../workflows/state_parse_pbmc/st_hvg/01_run_one_train_predict_full.sh) | 01 run one train predict full | `bash 01_run_one_train_predict_full.sh <donor\|celltype> <gpu_id>` |
| [`workflows/state_parse_pbmc/st_hvg/02_run_st_hvg_parallel.sh`](../workflows/state_parse_pbmc/st_hvg/02_run_st_hvg_parallel.sh) | 02 run st hvg parallel | environment variables + `bash workflows/state_parse_pbmc/st_hvg/02_run_st_hvg_parallel.sh` |
| [`workflows/state_parse_pbmc/st_se/00_prepare_sorted_h5ad_and_toml.sh`](../workflows/state_parse_pbmc/st_se/00_prepare_sorted_h5ad_and_toml.sh) | 00 prepare sorted h5ad and toml | environment variables + `bash workflows/state_parse_pbmc/st_se/00_prepare_sorted_h5ad_and_toml.sh` |
| [`workflows/state_parse_pbmc/st_se/01_run_one_train_predict_full.sh`](../workflows/state_parse_pbmc/st_se/01_run_one_train_predict_full.sh) | 01 run one train predict full | `bash 01_run_one_train_predict_full.sh <donor\|celltype> <gpu_id>` |
| [`workflows/state_parse_pbmc/st_se/02_run_st_se_parallel.sh`](../workflows/state_parse_pbmc/st_se/02_run_st_se_parallel.sh) | 02 run st se parallel | environment variables + `bash workflows/state_parse_pbmc/st_se/02_run_st_se_parallel.sh` |
| [`workflows/state_parse_pbmc/st_se/cell_eval_celltype_best_full_fast.sh`](../workflows/state_parse_pbmc/st_se/cell_eval_celltype_best_full_fast.sh) | Full cell-eval for Parse-PBMC State ST+SE celltype zero-shot. | `` |
| [`workflows/state_parse_pbmc/st_se/cell_eval_donor_best_full_by_donor_datafast.sh`](../workflows/state_parse_pbmc/st_se/cell_eval_donor_best_full_by_donor_datafast.sh) | Full cell-eval only for Parse-PBMC State ST+SE donor zero-shot. | environment variables + `bash workflows/state_parse_pbmc/st_se/cell_eval_donor_best_full_by_donor_datafast.sh` |
| [`workflows/state_parse_pbmc/st_se/cell_eval_split_donors_parallel.sh`](../workflows/state_parse_pbmc/st_se/cell_eval_split_donors_parallel.sh) | Run cell-eval independently for each split donor h5ad pair. | environment variables + `bash workflows/state_parse_pbmc/st_se/cell_eval_split_donors_parallel.sh` |
| [`workflows/state_parse_pbmc/st_se/fullspace_celltype/01_fit_native_pca_and_split_real.sh`](../workflows/state_parse_pbmc/st_se/fullspace_celltype/01_fit_native_pca_and_split_real.sh) | 01 fit native pca and split real | environment variables + `bash workflows/state_parse_pbmc/st_se/fullspace_celltype/01_fit_native_pca_and_split_real.sh` |
| [`workflows/state_parse_pbmc/st_se/fullspace_celltype/01_split_real_only.sh`](../workflows/state_parse_pbmc/st_se/fullspace_celltype/01_split_real_only.sh) | 01 split real only | environment variables + `bash workflows/state_parse_pbmc/st_se/fullspace_celltype/01_split_real_only.sh` |
| [`workflows/state_parse_pbmc/st_se/fullspace_celltype/02_split_pred_after_real_cleanup.sh`](../workflows/state_parse_pbmc/st_se/fullspace_celltype/02_split_pred_after_real_cleanup.sh) | 02 split pred after real cleanup | environment variables + `bash workflows/state_parse_pbmc/st_se/fullspace_celltype/02_split_pred_after_real_cleanup.sh` |
| [`workflows/state_parse_pbmc/st_se/fullspace_celltype/03_run_fullspace_cell_eval_plus_by_celltype.sh`](../workflows/state_parse_pbmc/st_se/fullspace_celltype/03_run_fullspace_cell_eval_plus_by_celltype.sh) | 03 run fullspace cell eval plus by celltype | environment variables + `bash workflows/state_parse_pbmc/st_se/fullspace_celltype/03_run_fullspace_cell_eval_plus_by_celltype.sh` |
| [`workflows/state_parse_pbmc/st_se/fullspace_celltype/04_verify_pred_split_and_cleanup.sh`](../workflows/state_parse_pbmc/st_se/fullspace_celltype/04_verify_pred_split_and_cleanup.sh) | 04 verify pred split and cleanup | environment variables + `bash workflows/state_parse_pbmc/st_se/fullspace_celltype/04_verify_pred_split_and_cleanup.sh` |
| [`workflows/state_parse_pbmc/st_se/fullspace_celltype/05_run_eval_plus_from_jinhe_full_cell_eval.sh`](../workflows/state_parse_pbmc/st_se/fullspace_celltype/05_run_eval_plus_from_jinhe_full_cell_eval.sh) | Reuse the completed external Cell-Eval full DE files and calculate the | environment variables + `bash workflows/state_parse_pbmc/st_se/fullspace_celltype/05_run_eval_plus_from_jinhe_full_cell_eval.sh` |
| [`workflows/state_parse_pbmc/st_se/fullspace_celltype/06_refresh_final_report_and_ppt_after_eval_plus.sh`](../workflows/state_parse_pbmc/st_se/fullspace_celltype/06_refresh_final_report_and_ppt_after_eval_plus.sh) | 06 refresh final report and ppt after eval plus | environment variables + `bash workflows/state_parse_pbmc/st_se/fullspace_celltype/06_refresh_final_report_and_ppt_after_eval_plus.sh` |
| [`workflows/state_parse_pbmc/st_se/fullspace_celltype/cleanup_original_sources_after_verify.sh`](../workflows/state_parse_pbmc/st_se/fullspace_celltype/cleanup_original_sources_after_verify.sh) | cleanup original sources after verify | environment variables + `bash workflows/state_parse_pbmc/st_se/fullspace_celltype/cleanup_original_sources_after_verify.sh` |
| [`workflows/state_parse_pbmc/st_se/predict_celltype_best_anndata_fast.sh`](../workflows/state_parse_pbmc/st_se/predict_celltype_best_anndata_fast.sh) | Predict-only for Parse-PBMC State ST+SE celltype zero-shot using current best.ckpt. | `` |
| [`workflows/state_parse_pbmc/st_se/predict_donor_best_full_cell_eval.sh`](../workflows/state_parse_pbmc/st_se/predict_donor_best_full_cell_eval.sh) | Predict + full cell-eval for Parse-PBMC ST+SE donor zero-shot using current best.ckpt. | environment variables + `bash workflows/state_parse_pbmc/st_se/predict_donor_best_full_cell_eval.sh` |
| [`workflows/state_parse_pbmc/st_se/predict_donor_best_full_cell_eval_fast.sh`](../workflows/state_parse_pbmc/st_se/predict_donor_best_full_cell_eval_fast.sh) | Fast full predict + full cell-eval for Parse-PBMC ST+SE donor zero-shot. | environment variables + `bash workflows/state_parse_pbmc/st_se/predict_donor_best_full_cell_eval_fast.sh` |
| [`workflows/state_parse_pbmc/st_se/resume_celltype_from_last_40k.sh`](../workflows/state_parse_pbmc/st_se/resume_celltype_from_last_40k.sh) | Resume Parse-PBMC ST+SE celltype zero-shot training from the existing last.ckpt. | environment variables + `bash workflows/state_parse_pbmc/st_se/resume_celltype_from_last_40k.sh` |
| [`workflows/state_parse_pbmc/st_se/run_cell_eval_st_se_celltype_split_full.sh`](../workflows/state_parse_pbmc/st_se/run_cell_eval_st_se_celltype_split_full.sh) | Run full cell-eval for each split State ST+SE celltype pair. | environment variables + `bash workflows/state_parse_pbmc/st_se/run_cell_eval_st_se_celltype_split_full.sh` |
| [`workflows/state_parse_pbmc/st_se/run_split_then_cell_eval_donor_st_se.sh`](../workflows/state_parse_pbmc/st_se/run_split_then_cell_eval_donor_st_se.sh) | Convenience entrypoint: | environment variables + `bash workflows/state_parse_pbmc/st_se/run_split_then_cell_eval_donor_st_se.sh` |
| [`workflows/state_parse_pbmc/st_se/run_stse_celltype_hvg2000_stream_rows_local_cache.sh`](../workflows/state_parse_pbmc/st_se/run_stse_celltype_hvg2000_stream_rows_local_cache.sh) | Fast ST+SE celltype full-protein -> HVG2000 extraction using sequential row streaming. | environment variables + `bash workflows/state_parse_pbmc/st_se/run_stse_celltype_hvg2000_stream_rows_local_cache.sh` |
| [`workflows/state_parse_pbmc/st_se/run_stse_hvg2000_extract_cell_eval_plus_highmem.sh`](../workflows/state_parse_pbmc/st_se/run_stse_hvg2000_extract_cell_eval_plus_highmem.sh) | Extract State ST+SE full-protein prediction/real h5ads into clean 2000-HVG h5ads, | environment variables + `bash workflows/state_parse_pbmc/st_se/run_stse_hvg2000_extract_cell_eval_plus_highmem.sh` |
| [`workflows/state_parse_pbmc/st_se/split_celltype_st_se_eval_adatas_by_celltype.sh`](../workflows/state_parse_pbmc/st_se/split_celltype_st_se_eval_adatas_by_celltype.sh) | Split archived Parse-PBMC State ST+SE celltype prediction AnnData files by held-out cell_type. | environment variables + `bash workflows/state_parse_pbmc/st_se/split_celltype_st_se_eval_adatas_by_celltype.sh` |
| [`workflows/state_parse_pbmc/st_se/split_donor_adatas_for_cell_eval.sh`](../workflows/state_parse_pbmc/st_se/split_donor_adatas_for_cell_eval.sh) | Split State ST+SE donor zero-shot prediction AnnData files into one directory | environment variables + `bash workflows/state_parse_pbmc/st_se/split_donor_adatas_for_cell_eval.sh` |
| [`workflows/state_parse_pbmc/st_se/stse_celltype_copy_local_extract_hvg2000_cleanup.sh`](../workflows/state_parse_pbmc/st_se/stse_celltype_copy_local_extract_hvg2000_cleanup.sh) | Stage State ST+SE celltype full-space h5ads from /data_fast to /data one-by-one, | environment variables + `bash workflows/state_parse_pbmc/st_se/stse_celltype_copy_local_extract_hvg2000_cleanup.sh` |
| [`workflows/state_parse_pbmc/stack_celltype/copy_stack_celltype_eval_adatas_to_data.sh`](../workflows/state_parse_pbmc/stack_celltype/copy_stack_celltype_eval_adatas_to_data.sh) | copy stack celltype eval adatas to data | environment variables + `bash workflows/state_parse_pbmc/stack_celltype/copy_stack_celltype_eval_adatas_to_data.sh` |
| [`workflows/state_parse_pbmc/stack_celltype/run_big_celltype_full_de_sampled_metrics_plus.sh`](../workflows/state_parse_pbmc/stack_celltype/run_big_celltype_full_de_sampled_metrics_plus.sh) | Large-celltype evaluation with decoupled DE and sampled AnnData metrics. | environment variables + `bash workflows/state_parse_pbmc/stack_celltype/run_big_celltype_full_de_sampled_metrics_plus.sh` |
| [`workflows/state_parse_pbmc/stack_celltype/run_stack_and_stse_celltype_sampled_cell_eval_plus.sh`](../workflows/state_parse_pbmc/stack_celltype/run_stack_and_stse_celltype_sampled_cell_eval_plus.sh) | Fast sampled cell-eval + Cell-Eval+ for large Stack and State ST+SE Parse-PBMC celltype outputs. | environment variables + `bash workflows/state_parse_pbmc/stack_celltype/run_stack_and_stse_celltype_sampled_cell_eval_plus.sh` |
| [`workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_cell_eval_full_combined.sh`](../workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_cell_eval_full_combined.sh) | Stack Parse-PBMC celltype zero-shot full cell-eval on the combined 4-celltype files. | environment variables + `bash workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_cell_eval_full_combined.sh` |
| [`workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_split_cell_eval_full_parallel2.sh`](../workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_split_cell_eval_full_parallel2.sh) | Run full cell-eval for Stack Parse-PBMC celltype split pairs. | environment variables + `bash workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_split_cell_eval_full_parallel2.sh` |
| [`workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_split_cell_eval_reuse_de_skip_highmem.sh`](../workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_split_cell_eval_reuse_de_skip_highmem.sh) | Re-run Stack Parse-PBMC celltype split cell-eval while skipping high-memory metrics. | environment variables + `bash workflows/state_parse_pbmc/stack_celltype/run_stack_celltype_split_cell_eval_reuse_de_skip_highmem.sh` |
| [`workflows/state_parse_pbmc/stack_celltype/split_stack_celltype_eval_adatas_by_celltype.sh`](../workflows/state_parse_pbmc/stack_celltype/split_stack_celltype_eval_adatas_by_celltype.sh) | Split Stack celltype combined pred/real h5ad into one pair per held-out cell_type. | environment variables + `bash workflows/state_parse_pbmc/stack_celltype/split_stack_celltype_eval_adatas_by_celltype.sh` |
| [`workflows/state_parse_pbmc/stack_celltype/split_stack_celltype_eval_adatas_by_celltype_highmem.sh`](../workflows/state_parse_pbmc/stack_celltype/split_stack_celltype_eval_adatas_by_celltype_highmem.sh) | High-memory Stack celltype h5ad splitter. | environment variables + `bash workflows/state_parse_pbmc/stack_celltype/split_stack_celltype_eval_adatas_by_celltype_highmem.sh` |
| [`workflows/state_parse_pbmc/stack_matched/copy_stack_donor_individual_sources_to_data.sh`](../workflows/state_parse_pbmc/stack_matched/copy_stack_donor_individual_sources_to_data.sh) | copy stack donor individual sources to data | environment variables + `bash workflows/state_parse_pbmc/stack_matched/copy_stack_donor_individual_sources_to_data.sh` |
| [`workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_hvg_cell_eval_plus.sh`](../workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_hvg_cell_eval_plus.sh) | Stack Parse-PBMC matched stratified HVG-overlap evaluation. | environment variables + `bash workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_hvg_cell_eval_plus.sh` |
| [`workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_hvg_cell_eval_plus_local_io.sh`](../workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_hvg_cell_eval_plus_local_io.sh) | Local-IO Stack Parse-PBMC matched stratified HVG-overlap evaluation. | environment variables + `bash workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_hvg_cell_eval_plus_local_io.sh` |
| [`workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_native_cell_eval_plus_local_io.sh`](../workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_native_cell_eval_plus_local_io.sh) | Stack Parse-PBMC native-gene evaluation. | environment variables + `bash workflows/state_parse_pbmc/stack_matched/run_stack_matched_stratified_native_cell_eval_plus_local_io.sh` |

## Workflow: extra metrics

| 文件 | 用途 | 调用入口 |
|---|---|---|
| [`workflows/extra_metrics/fit_parse_pbmc_frozen_pca_templates.sh`](../workflows/extra_metrics/fit_parse_pbmc_frozen_pca_templates.sh) | fit parse pbmc frozen pca templates | environment variables + `bash workflows/extra_metrics/fit_parse_pbmc_frozen_pca_templates.sh` |
| [`workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/check_manifest_files.sh`](../workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/check_manifest_files.sh) | check manifest files | environment variables + `bash workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/check_manifest_files.sh` |
| [`workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/collect_cell_eval_plus_summaries.py`](../workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/collect_cell_eval_plus_summaries.py) | collect cell eval plus summaries | `python workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/collect_cell_eval_plus_summaries.py --help` |
| [`workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/merge_context_de_files.py`](../workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/merge_context_de_files.py) | merge context de files | `python workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/merge_context_de_files.py --help` |
| [`workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/run_from_manifest_sequential.sh`](../workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/run_from_manifest_sequential.sh) | run from manifest sequential | environment variables + `bash workflows/extra_metrics/parse_pbmc_completed_cell_eval_plus/run_from_manifest_sequential.sh` |
| [`workflows/extra_metrics/parse_pbmc_pending_cell_eval_plus_20260817/run_de_recovery_only_from_manifest.sh`](../workflows/extra_metrics/parse_pbmc_pending_cell_eval_plus_20260817/run_de_recovery_only_from_manifest.sh) | run de recovery only from manifest | environment variables + `bash workflows/extra_metrics/parse_pbmc_pending_cell_eval_plus_20260817/run_de_recovery_only_from_manifest.sh` |
| [`workflows/extra_metrics/parse_pbmc_pending_cell_eval_plus_20260817/run_pending_all_metrics_from_manifest.sh`](../workflows/extra_metrics/parse_pbmc_pending_cell_eval_plus_20260817/run_pending_all_metrics_from_manifest.sh) | run pending all metrics from manifest | environment variables + `bash workflows/extra_metrics/parse_pbmc_pending_cell_eval_plus_20260817/run_pending_all_metrics_from_manifest.sh` |

## 维护说明

当前索引共 141 个 Python/Shell 文件。新增、重命名或删除脚本后运行：

```bash
make catalog
make validate
```
