# Parse-PBMC CellFlow Protein-HVG2000 Context Zero-Shot

## 目标

用和 State 20260804 相同的 protein-HVG2000 表达空间和 donor/celltype zero-shot 划分，重新跑 CellFlow。

任务：

| 任务 | context | val | test |
|---|---|---|---|
| donor zero-shot | `donor` | Donor1 | Donor6, Donor3, Donor4 |
| celltype zero-shot | `cell_type` | cDC | B Intermediate/Memory, CD4 Memory, CD14 Mono, pDC |

## 为什么需要重新构建 prepared h5ad

需要。原因是 CellFlow 这次应同时满足：

1. `.X` 是新的 State protein-HVG2000 normalized/log1p 表达空间。
2. `.var_names` 和 State ST+HVG 完全一致。
3. `.obs` 保留 Parse-PBMC 的 `donor/cell_type/cytokine` 等列。
4. `.uns` 中包含 CellFlow 官方的 `esm2_embeddings` 和 `donor_embeddings`。

因此不是直接使用 CellFlow official `pbmc_parse.h5ad`，也不是重新从 raw Parse-PBMC 按旧 State HVG 提取，而是：

```text
State processed protein-HVG2000 h5ad
  + CellFlow official .uns embeddings
  -> CellFlow-ready protein-HVG2000 h5ad
```

## 1. 构建 CellFlow-ready h5ad

```bash
cd /data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804
nohup bash 00_build_prepared_dataset.sh \
  > logs/build_prepared_dataset.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

输出：

```text
/data/zyfeng/CellFlow/Parse_PBMC/protein_hvg2000_cellflow_embeddings/pbmc_protein_hvg2000_cellflow_embeddings.h5ad
```

这个步骤会复制 74G h5ad，因此主要耗时来自磁盘 I/O。

## 2. 生成 CellFlow 兼容 manifest

State 新 manifest 的 protocol 是 `zeroshot_control_visible_multi_context`，当前 CellFlow 脚本识别旧名 `zeroshot`。因此需要生成适配版 manifest：

```bash
cd /data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804
bash 01_build_cellflow_manifests.sh
```

输出在：

```text
/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/cellflow_protein_hvg2000/
```

## 3. 运行单个任务

donor：

```bash
cd /data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804
bash run_one.sh donor.env 0
```

celltype：

```bash
cd /data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804
bash run_one.sh celltype.env 2
```

## 4. 并行运行 donor 和 celltype

默认 donor 用 GPU0，celltype 用 GPU2：

```bash
cd /data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804
bash run_donor_celltype_parallel_gpu0_gpu2.sh
```

## 5. 当前默认参数

| 参数 | 默认值 |
|---|---:|
| `SAMPLE_REP` | `X_pca` |
| `N_PCS` | 100 |
| `NUM_ITERATIONS` | 50000 |
| `TRAIN_BATCH_SIZE` | 256 |
| `VALID_FREQ` | 5000 |
| `LEARNING_RATE` | 5e-5 |
| `GRADIENT_ACCUMULATION_STEPS` | 10 |
| `CYTOKINE_REP_KEY` | `esm2_embeddings` |
| `DONOR_REP_KEY` | `donor_embeddings` |
| `CELL_EVAL_PROFILE` | `minimal` |

`SAMPLE_REP=X_pca` 表示使用 CellFlow 原流程：先在 train-visible cells 上 fit PCA，再将预测反投影回 2000 HVG gene expression 做 cell-eval。

如果只想训练不预测：

```bash
RUN_PREDICT="false"
RUN_CELL_EVAL="0"
```

写到对应 `.env` 后再运行。
