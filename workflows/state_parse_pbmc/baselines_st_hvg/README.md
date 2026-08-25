# Parse-PBMC protein-HVG2000 ST+HVG State-style mean baselines

This directory computes baselines for the 20260804 ST+HVG zero-shot tasks using State repository semantics.

Implemented by:

```text
/data/zyfeng/State/Script/compute_state_official_mean_baselines.py
```

Reference implementations checked in the State repo:

```text
/data/zyfeng/State/git_clone/state/src/state/tx/models/context_mean.py
/data/zyfeng/State/git_clone/state/src/state/tx/models/perturb_mean.py
```

## Baseline definitions

`context_mean`:

```text
For each context c:
  mean_c = mean(visible non-control perturbed cells in c)
If c has no visible perturbed cells:
  fallback to mean(visible control/PBS cells in c)
For control eval cells:
  prediction = real control expression
```

In zero-shot held-out context tasks, target contexts have only visible PBS/control cells, so `context_mean` mostly becomes a target-context control / no-change baseline.

`perturbation_mean`:

```text
For each visible context c:
  ctrl_mean_c = mean(control cells in c)
  delta_c,p = mean(perturbed cells in c,p) - ctrl_mean_c
For each perturbation p:
  delta_p = equal-context-weighted mean_c(delta_c,p)
For each eval cell in target context:
  prediction = matched target-context control cell + delta_p
For control eval cells:
  prediction = real control expression
```

This is not the same as direct mean expression of all cells with cytokine p. It is a control-corrected perturbation offset baseline.

## Input

```text
/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_protein_hvg2000_20260804/st_hvg_sorted/<task>/train_data.h5ad
```

The current h5ad is already 2000 protein-HVG genes, so the wrapper uses `--feature-space all`.

## Output

```text
/data/zyfeng/State/results/baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/<task>/seed_42/
```

Each task writes:

```text
perturbation_mean/adata_pred.h5ad
perturbation_mean/adata_real.h5ad
perturbation_mean/*_results.csv
context_mean/adata_pred.h5ad
context_mean/adata_real.h5ad
context_mean/*_results.csv
run_summary.json
```

## Run full cell-eval

Donor only:

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/baselines_st_hvg
nohup bash run_one_baseline_cell_eval.sh donor > baseline_donor.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Celltype only:

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/baselines_st_hvg
nohup bash run_one_baseline_cell_eval.sh celltype > baseline_celltype.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Sequential donor then celltype:

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/baselines_st_hvg
nohup bash run_all_baselines_sequential.sh > baseline_all_sequential.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## Fast smoke test

```bash
PROFILE=minimal MAX_EVAL_CELLS_PER_COMBO=200 bash run_one_baseline_cell_eval.sh donor
```

## Space control

Full baseline writes predicted and real adatas for both baselines. Delete those adatas after cell-eval finishes if only CSV metrics are needed:

```bash
DELETE_ADATAS_AFTER_EVAL=1 bash run_one_baseline_cell_eval.sh donor
```
