# Parse-PBMC donor/celltype 评估完成状态

检查时间：2026-08-17

判定规则：只根据文件产物判断，不根据进程表。

- Cell-Eval complete：对应任务下存在每个 held-out context 的 `*_results.csv`、`*_agg_results.csv`、`*_real_de.csv`、`*_pred_de.csv`。
- Extra metrics complete：在 `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus` 下存在 `delta`、`distribution`、`de_recovery` 三类输出。
- Stack custom summary 不等同于统一 extra metrics；单独备注。

| 模型 | donor cell-eval | donor extra | celltype cell-eval | celltype extra | 备注 |
|---|---|---|---|---|---|
| ST_HVG | 完成 | 完成 | 完成 | 完成 | HVG2000 口径；donor 3 个、celltype 4 个 held-out context 均有 full cell-eval 和 Cell-Eval+。 |
| ST_SE | 完成 | 未跑 | 未完成 | 未跑 | donor full cell-eval 在 `/data/jin_he/benchmark/celleval/cell_eval_full_by_donor`；celltype 目前只有 combined `adata_pred/adata_real`，拆分/读取失败，未见 `results/de/agg`。 |
| CellFlow | 完成 | 完成 | 完成 | 完成 | donor 3 个、celltype 4 个 held-out context 均有 full cell-eval 和 Cell-Eval+。 |
| PerturbDiff | 完成 | 未跑 | 完成 | 未跑 | donor 在 `pbmc_donor_zero_shot/.../cell_eval/full_by_donor`；celltype 在 `pbmc_celltype_zero_shot/.../cell_eval/full_by_cell_type`。尚未纳入统一 Cell-Eval+ extra metrics。 |
| Stack | 完成 | 未跑 | 部分完成 | 未跑 | donor full/by-donor cell-eval 完成，另有 donor custom summary；celltype 只看到 `B Intermediate-Memory` 完整，`CD14 Mono` 只有 DE 文件，`CD4 Memory`/`pDC` 未见输出。 |
| perturbation_mean_baseline | 完成 | 完成 | 完成 | 完成 | donor/celltype 均完成 full cell-eval 和 Cell-Eval+。 |
| context_mean_baseline | 完成 | 完成 | 完成 | 完成 | donor/celltype 均完成 full cell-eval 和 Cell-Eval+。 |

## 已完成 full cell-eval 的任务

### donor

- ST_HVG
- ST_SE
- CellFlow
- PerturbDiff
- Stack
- perturbation_mean_baseline
- context_mean_baseline

### celltype

- ST_HVG
- CellFlow
- PerturbDiff
- perturbation_mean_baseline
- context_mean_baseline

## 已完成统一 Cell-Eval+ extra metrics 的任务

### donor

- ST_HVG
- CellFlow
- perturbation_mean_baseline
- context_mean_baseline

### celltype

- ST_HVG
- CellFlow
- perturbation_mean_baseline
- context_mean_baseline

## 未完成或需补齐

1. ST_SE donor：已有 full cell-eval，但还没有统一 Cell-Eval+ extra metrics。
2. ST_SE celltype：cell-eval 未完成；当前 combined `adata_real.h5ad`/`adata_pred.h5ad` 读取拆分卡住，需要改为按 celltype 重建 real/pred 后再评估。
3. PerturbDiff donor/celltype：full cell-eval 已完成，但还没有统一 Cell-Eval+ extra metrics。
4. Stack donor：full/by-donor cell-eval 已完成，另有 custom summary；但还没有统一 Cell-Eval+ extra metrics。
5. Stack celltype：cell-eval 只部分完成，需要补 `CD14 Mono` results/agg，并补 `CD4 Memory`、`pDC` 全部输出；之后再考虑统一 extra metrics。

## 关键路径

- ST_HVG / CellFlow / baseline extra metrics：`/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus`
- ST_SE donor cell-eval：`/data/jin_he/benchmark/celleval/cell_eval_full_by_donor`
- ST_SE celltype combined adata：`/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt`
- PerturbDiff donor cell-eval：`/data_fast/jin_he/projects/PerturbDiff/runs/pbmc_donor_zero_shot/from_scratch_pbmc_hvg2000_donor_zero_shot_8train_1val_3test_4gpu/cell_eval/full_by_donor`
- PerturbDiff celltype cell-eval：`/data_fast/jin_he/projects/PerturbDiff/runs/pbmc_celltype_zero_shot/from_scratch_pbmc_hvg2000_celltype_zero_shot_13train_1val_4test_1gpu/cell_eval/full_by_cell_type`
- Stack donor cell-eval：`/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval_by_donor/cell_eval_all_3donors_by_donor`
- Stack donor custom summary：`/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval_by_donor/donor_metric_summary`
- Stack celltype partial cell-eval：`/data_fast/xue_li4/stack_model/stack_parse_pbmc_celltype_fine_tuning/generation/eval/cell_eval_by_celltype`
