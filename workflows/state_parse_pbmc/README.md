# Parse-PBMC Context Zero-Shot: ST+HVG and ST+SE, Protein Gene-Space Split 20260804

This directory contains scripts for the two control-visible context zero-shot tasks:

- Unseen donor context: val `Donor1`; test `Donor6, Donor3, Donor4`.
- Unseen celltype context: val `cDC`; test `B Intermediate/Memory, CD4 Memory, CD14 Mono, pDC`.

Both tasks use 150K training steps, sorted h5ad files, `use_consecutive_loading=true`, best checkpoint prediction, and full cell-eval by default.

## Inputs

### ST+HVG

Processed protein-HVG2000 h5ad:

```text
/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad
```

This file has:

```text
.X = dense normalized/log1p protein-HVG2000 expression
.obsm["X_hvg"] = hardlink to .X
```

### ST+SE

Existing donor/cytokine-sorted ST+SE h5ad:

```text
/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad
```

This file has:

```text
.X = normalized/log1p full protein-space expression, sparse CSR
.obsm["X_state"] = SE embedding
```

For donor zero-shot, this existing sorted file is reused via symlink. For celltype zero-shot, the script creates a new celltype/cytokine-sorted ST+SE h5ad.

## Step 1: prepare sorted h5ad and TOML

### ST+HVG

This creates two sorted 2,000-HVG h5ad files and matching TOMLs:

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_hvg
nohup bash 00_prepare_sorted_h5ad_and_toml.sh \
  > prepare_st_hvg_sorted.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Outputs:

```text
/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_protein_hvg2000_20260804/st_hvg_sorted
/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg
```

### ST+SE

This reuses donor-sorted ST+SE h5ad and creates a new celltype-sorted ST+SE h5ad:

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_se
nohup bash 00_prepare_sorted_h5ad_and_toml.sh \
  > prepare_st_se_sorted.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Outputs:

```text
/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_protein_hvg2000_20260804/st_se_sorted
/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se
```

## Step 2: train / predict / cell-eval

### ST+HVG, run donor and celltype in parallel

Default GPUs are `0` for donor and `1` for celltype. Override as needed.

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_hvg
GPU_DONOR=0 GPU_CELLTYPE=1 bash 02_run_st_hvg_parallel.sh
```

Run one task only:

```bash
bash 01_run_one_train_predict_full.sh donor 0
bash 01_run_one_train_predict_full.sh celltype 1
```

### ST+SE, run donor and celltype training in parallel

Default ST+SE scripts now run training only (`RUN_PREDICT=0`) to avoid immediately launching very large protein-space prediction/cell-eval. Default GPUs are `2` for donor and `3` for celltype.

Both donor and celltype use sorted h5ad plus `use_consecutive_loading=true`. For ST+SE celltype, the script also loads a local safe-consecutive patch:

```text
/data/zyfeng/State/Script/patches/cell_load_safe_consecutive/sitecustomize.py
```

This patch keeps the normal batch-aware HDF5 fast path, but if `cell_load` hits the known `ctrl_expr_batch` length mismatch, it falls back to per-item fetch for that batch only. This avoids the full no-consecutive slowdown while preventing the previous `IndexError`.

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_se
GPU_DONOR=2 GPU_CELLTYPE=3 bash 02_run_st_se_parallel.sh
```

Run one task only:

```bash
bash 01_run_one_train_predict_full.sh donor 2
bash 01_run_one_train_predict_full.sh celltype 3

# If prediction/cell-eval is needed later:
RUN_PREDICT=1 bash 01_run_one_train_predict_full.sh donor 2
RUN_PREDICT=1 bash 01_run_one_train_predict_full.sh celltype 3
```

## Default training parameters

### ST+HVG

```text
TRAIN_MAX_STEPS=150000
TRAIN_BATCH_SIZE=16
CELL_SET_LEN=256
DATA_NUM_WORKERS=16
TRAIN_VAL_FREQ=5000
TRAIN_CKPT_EVERY_N_STEPS=5000
EMBED_KEY=X_hvg
OUTPUT_SPACE=gene
USE_CONSECUTIVE_LOADING=true
```

### ST+SE

```text
TRAIN_MAX_STEPS=150000
TRAIN_BATCH_SIZE=32
CELL_SET_LEN=512
DATA_NUM_WORKERS=16
TRAIN_VAL_FREQ=5000
TRAIN_CKPT_EVERY_N_STEPS=5000
EMBED_KEY=X_state
OUTPUT_SPACE=all
USE_CONSECUTIVE_LOADING=true for donor by default
USE_CONSECUTIVE_LOADING=true for celltype by default
SAFE_CONSECUTIVE_FALLBACK=1
```

## Prediction and cell-eval defaults

```text
PREDICT_CHECKPOINT=best.ckpt, fallback to final.ckpt/last.ckpt if needed
PREDICT_PROFILE=full
PREDICT_PSEUDOBULK=0
PREDICT_SKIP_ADATAS=0
PREDICT_SHARED_ONLY=0
```

Important: ST+SE defaults to training only. Full single-cell cell-eval can write very large `adata_pred.h5ad` and `adata_real.h5ad`, especially for ST+SE with `output_space=all`. If disk becomes limiting, rerun prediction with:

```bash
PREDICT_PROFILE=minimal PREDICT_SKIP_ADATAS=1 bash 01_run_one_train_predict_full.sh donor 0
```

or for DE-only metrics:

```bash
PREDICT_PROFILE=de PREDICT_SKIP_ADATAS=1 bash 01_run_one_train_predict_full.sh donor 0
```

## Result directories

ST+HVG:

```text
/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg
```

ST+SE:

```text
/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se
```
