# Pending Parse-PBMC Cell-Eval+ run commands

Created: 2026-08-17
Updated: 2026-08-17 after PerturbDiff h5ad paths were found.

Base directory:

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_pending_cell_eval_plus_20260817
mkdir -p logs
```

## 1. PerturbDiff donor full extra metrics

Uses:

```text
/data/jin_he/projects/04perturbdiff/data/sampling_donor_pbmc_hvg2000_zero_shot_8_10/diffusion_predict_20260807_145711.h5ad
/data/jin_he/projects/04perturbdiff/data/sampling_donor_pbmc_hvg2000_zero_shot_8_10/diffusion_true_20260807_145711.h5ad
```

Run:

```bash
mkdir -p logs
MODEL_FILTER=PerturbDiff TASK_FILTER=donor \
MAX_CELLS_PER_GROUP_DIST=500 MMD_SUBSAMPLE=500 N_SLICED_PROJECTIONS=64 \
nohup bash run_pending_all_metrics_from_manifest.sh \
  > logs/run_perturbdiff_donor_all_cell_eval_plus.$(date +%Y%m%d_%H%M%S).nohup.log 2>&1 &
```

Output:

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_pending_cell_eval_plus_20260817/PerturbDiff/donor
```

## 2. PerturbDiff celltype full extra metrics

Uses:

```text
/data/jin_he/projects/04perturbdiff/data/sampling_celltpye_pbmc_hvg2000_zero_shot_8_10/diffusion_predict_20260813_032226.h5ad
/data/jin_he/projects/04perturbdiff/data/sampling_celltpye_pbmc_hvg2000_zero_shot_8_10/diffusion_true_20260813_032226.h5ad
```

Run:

```bash
mkdir -p logs
MODEL_FILTER=PerturbDiff TASK_FILTER=celltype \
MAX_CELLS_PER_GROUP_DIST=500 MMD_SUBSAMPLE=500 N_SLICED_PROJECTIONS=64 \
nohup bash run_pending_all_metrics_from_manifest.sh \
  > logs/run_perturbdiff_celltype_all_cell_eval_plus.$(date +%Y%m%d_%H%M%S).nohup.log 2>&1 &
```

Output:

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_pending_cell_eval_plus_20260817/PerturbDiff/celltype
```

## 3. ST+SE donor full extra metrics

```bash
mkdir -p logs
MODEL_FILTER=ST_SE TASK_FILTER=donor \
MAX_CELLS_PER_GROUP_DIST=500 MMD_SUBSAMPLE=500 N_SLICED_PROJECTIONS=64 \
nohup bash run_pending_all_metrics_from_manifest.sh \
  > logs/run_st_se_donor_all_cell_eval_plus.$(date +%Y%m%d_%H%M%S).nohup.log 2>&1 &
```

Output:

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_pending_cell_eval_plus_20260817/ST_SE/donor
```

## 4. Stack donor full extra metrics

```bash
mkdir -p logs
MODEL_FILTER=Stack TASK_FILTER=donor \
MAX_CELLS_PER_GROUP_DIST=500 MMD_SUBSAMPLE=500 N_SLICED_PROJECTIONS=64 \
nohup bash run_pending_all_metrics_from_manifest.sh \
  > logs/run_stack_donor_all_cell_eval_plus.$(date +%Y%m%d_%H%M%S).nohup.log 2>&1 &
```

Output:

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_pending_cell_eval_plus_20260817/Stack/donor
```

## 5. Optional: run all pending rows sequentially

This runs ST_SE donor, Stack donor, PerturbDiff donor, and PerturbDiff celltype sequentially.

```bash
mkdir -p logs
MAX_CELLS_PER_GROUP_DIST=500 MMD_SUBSAMPLE=500 N_SLICED_PROJECTIONS=64 \
nohup bash run_pending_all_metrics_from_manifest.sh \
  > logs/run_all_pending_cell_eval_plus.$(date +%Y%m%d_%H%M%S).nohup.log 2>&1 &
```

## Notes

- `ST_SE/celltype` is not included because full cell-eval has not completed.
- `Stack/celltype` is not included because split full cell-eval is currently running. Add it after all four split celltypes produce complete `*_results.csv`, `*_agg_results.csv`, `*_real_de.csv`, and `*_pred_de.csv`.
- The shared runner uses frozen Parse-PBMC PCA/gamma templates and common HVG2000 gene list.
- For `task=donor`, DE merge keeps only `Donor*` contexts. For `task=celltype`, DE merge keeps all paired celltype contexts.
