# Parse-PBMC 虚拟细胞模型 Benchmark Protocol

版本：2026-07-30  
工作目录约束：脚本、临时文件、结果优先放在 `/data/zyfeng`；不要使用 `/tmp` 作为中间文件目录。

## 1. 背景与目标

### 1.1 虚拟细胞模型任务定义

Parse-PBMC cytokine 数据包含多个 donor、cell type 和 cytokine perturbation。虚拟细胞模型的目标是：

```text
给定某个 context 下的 control/PBS basal expression
+ 指定 cytokine perturbation
-> 预测该 context 下 cytokine 处理后的表达分布
```

这里的核心不是只预测平均表达，而是预测 perturbation-induced expression distribution。因此评估重点放在：

- perturbation-control delta 是否方向正确；
- 差异表达基因集合是否重合；
- 预测分布是否可与真实 perturbation 分布区分；
- 在 unseen donor / unseen celltype / unseen cytokine 组合上的泛化能力。

### 1.2 State 模型背景

State 的 ST 模型以细胞集合为输入，学习从 basal/control state 到 perturbation state 的分布映射。当前主要用了两个版本：

| 版本 | 输入 | 输出 | 说明 |
|---|---|---|---|
| State ST+HVG | 2000 HVG 表达 `X_hvg` | 2000 HVG expression | 不依赖 SE，直接在目标数据集 HVG 空间训练。 |
| State ST+SE | SE-600M cell embedding `X_state` | protein gene space expression | 使用预训练 State Encoder 表示，gene space 过滤到 SE protein-coding vocabulary。 |

重要设定：State zero-shot 里 held-out context 的 control cells 是可见的。源码逻辑会把 held-out context 的 PBS cells 加入 train subset，同时把该 context 的 perturbed cells 放到 val/test。含义是：

```text
可见：held-out donor/celltype 的 basal/control state
不可见：held-out donor/celltype 对 cytokine 的真实 perturbation response
```

这符合模型输入形式：`control/basal + perturbation embedding -> perturbed expression`。

### 1.3 CellFlow 模型背景

CellFlow 是基于 flow / OT 思路的 perturbation prediction 模型。当前做过三类 CellFlow 尝试：

| 流程 | 输入和表示 | 目的 |
|---|---|---|
| state-matched stabilized | State 2000 HVG -> PCA=100 -> CellFlow -> inverse PCA -> cell-eval | 与 State split 对齐，做横向比较。 |
| original-condition official PBMC | CellFlow 官方 `pbmc_parse.h5ad`，使用官方 `donor_cytokine` condition 和 embeddings | 诊断 CellFlow 原文流程是否可训练。 |
| donor-cytokine coverage CellFlow | 当前 k1/k2/k4/k8 coverage split，使用 State HVG + CellFlow 官方 embeddings + PCA | 与 State coverage 任务对齐比较。 |

CellFlow 训练通常在 PCA / low-dimensional representation 上进行，最终需要 inverse PCA 反投影回 gene expression 后再跑 cell-eval。因此 CellFlow 的 validation 指标和最终 cell-eval 指标不一定一致。

## 2. 任务划分总览

### 2.1 已完成的核心四任务

| 任务 | context 轴 | protocol | held-out context | State ST+HVG | baseline | CellFlow state-matched | 备注 |
|---|---|---|---|---|---|---|---|
| celltype few-shot | `cell_type` | few-shot | `pDC`, alpha=0.3 | 完成 | 完成 | 完成 | pDC 少量 perturbation visible。 |
| celltype zero-shot | `cell_type` | zero-shot | `pDC` | 完成 | 完成 | 完成 | held-out pDC perturbation response 不可见。 |
| donor few-shot | `donor` | few-shot | `Donor1`, alpha=0.3 | 完成 | 完成 | 完成 | Donor1 部分 perturbation visible。 |
| donor zero-shot | `donor` | zero-shot | `Donor1` | 完成 | 完成 | 完成 | 同时完成 ST+SE。 |

核心报告：

```text
/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723/parse_pbmc_integrated_summary_report_zh.md
/data/zyfeng/State/results/summary/parse_pbmc_state_cellflow_baseline_comparison/parse_pbmc_state_cellflow_baseline_report_zh.md
```

### 2.2 已完成的新 context zero-shot 任务

这两个任务用于更严格地看多个 unseen donor/celltype 的泛化，而不是只看 Donor1 或 pDC。

| 任务 | train | val | test | 状态 |
|---|---|---|---|---|
| donor8 train / 1 val / 3 test | Donor3, Donor7, Donor2, Donor6, Donor1, Donor4, Donor5, Donor8 | Donor9 | Donor10, Donor11, Donor12 | State ST+HVG 完成 100k。 |
| celltype13 train / 1 val / 4 test | 13 个常见 celltype | cDC | HSPC, MAIT, Plasmablast, pDC | State ST+HVG 完成 100k。 |

结果目录：

```text
/data/zyfeng/State/results/state/parse_pbmc_donor8_train1_val3_test_zeroshot_sorted_consecutive
/data/zyfeng/State/results/state/parse_pbmc_celltype13_train1_val4_test_zeroshot_sorted_consecutive
```

汇总报告与图：

```text
/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_sorted_consecutive_100k/parse_pbmc_context_zeroshot_sorted_consecutive_summary_zh.md
/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_sorted_consecutive_100k/combined_cell_eval_metric_grid.png
```

### 2.3 已部分完成的 donor-cytokine coverage 任务

目标：测试可见 donor 数量 k 对 unseen donor + cytokine perturbation 预测的影响。

| 模型 | k | 状态 |
|---|---:|---|
| State ST+HVG | 1 | 已完成 best ckpt predict + cell-eval。 |
| State ST+HVG | 2 | 已用 last ckpt predict + cell-eval。 |
| State ST+HVG | 4 | 尚未完整整理/需补跑。 |
| State ST+HVG | 8 | 尚未完整整理/需补跑。 |
| CellFlow PCA | 4 | 已有结果。 |
| CellFlow PCA | 1/2 | 训练/预测修复过程中，需确认最终产物。 |
| CellFlow PCA | 8 | 需补跑或确认状态。 |

对比报告：

```text
/data/zyfeng/State/results/summary/parse_pbmc_donor_cytokine_coverage_state_cellflow/parse_pbmc_donor_cytokine_coverage_state_cellflow_comparison_zh.md
```

### 2.4 建议新增但尚未完整进行的任务

| 建议任务 | 目的 | 优先级 |
|---|---|---|
| State ST+HVG coverage k4/k8 完整训练评估 | 与 k1/k2 形成完整 donor coverage 曲线。 | 高 |
| CellFlow coverage k1/k2/k4/k8 同 k 对齐 | 判断 CellFlow 在 coverage 任务上是否明显弱于 State。 | 高 |
| State ST+SE celltype zero-shot | 测试 SE 是否改善 celltype distribution shift。 | 中高 |
| State ST+SE donor8/val/test 任务 | 与 ST+HVG 新 donor 任务对齐。 | 中 |
| held-out control 不可见版本 | 更严格外推，但不与 State 默认 zero-shot 直接公平比较。 | 低/诊断 |
| multi-seed seed 0/1/2/42 | 判断结果稳定性，尤其 celltype 差异。 | 中 |

## 3. 数据介绍与处理

### 3.1 主要数据路径

| 数据 | 路径 | 说明 |
|---|---|---|
| State HVG-only processed h5ad | `/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad` | 9,697,974 cells × 2000 HVGs，保留完整 obs。 |
| State SE protein sorted h5ad | `/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad` | ST+SE 使用，18,308 protein-coding genes，含 `obsm/X_state`。 |
| CellFlow official processed PBMC | `/data/zyfeng/CellFlow/Parse_PBMC/offical_dataset/pbmc_parse.h5ad` | 官方处理版 PBMC。 |
| CellFlow + State HVG + official embeddings | `/data/zyfeng/CellFlow/Parse_PBMC/state_hvg_cellflow_embeddings/pbmc_state_hvg_cellflow_embeddings.h5ad` | 结合 State HVG expression 与 CellFlow embeddings。 |
| 旧 State processed 原文件备份 | `/data_fast/zyfeng/Parse_PBMC/processed_data/train_data.h5ad` | 之前移到 data_fast 的处理后文件。 |
| 旧 CellFlow 结果 | `/data_fast/zyfeng/results/cellflow/Parse_PBMC` | 四任务 state-matched 旧结果。 |

### 3.2 HVG-only 数据提取

目的：State ST+HVG 只需要 2000 HVG 表达，不需要全 gene expression。提取 HVG-only 可以节省空间并降低 I/O。

脚本：

```text
/data/zyfeng/State/Script/extract_hvg_only_h5ad.py
/data/zyfeng/State/Script/run_extract_parse_pbmc_hvg_only.sh
```

执行方式：

```bash
cd /data/zyfeng/State/Script
bash run_extract_parse_pbmc_hvg_only.sh
```

注意：保留完整 obs，避免后续 State/CellFlow 使用额外 metadata 时缺列。

### 3.3 排序处理与 consecutive loading

State 的 `use_consecutive_loading=true` 要求 h5ad 按 context/perturbation 连续排列，否则会报错。为新 context zero-shot 任务生成了两个排序版 h5ad：

| 任务 | 排序字段 | 输出 h5ad |
|---|---|---|
| donor task | `donor,cytokine,cell_type` | `/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/donor8_train1_val3_test_zeroshot/train_data.h5ad` |
| celltype task | `cell_type,cytokine,donor` | `/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/celltype13_train1_val4_test_zeroshot/train_data.h5ad` |

排序脚本：

```text
/data/zyfeng/State/Script/sort_h5ad_by_obs_columns_highmem_dense.py
/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/donor8_train1_val3_test_zeroshot/sort_h5ad_for_consecutive_highmem.sh
/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/celltype13_train1_val4_test_zeroshot/sort_h5ad_for_consecutive_highmem.sh
```

排序验证：

```text
/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/donor8_train1_val3_test_zeroshot/contiguity_validation_donor_cytokine.json
/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/celltype13_train1_val4_test_zeroshot/contiguity_validation_celltype_cytokine.json
```

重要实现：排序后只实际写一份 `/X`，如果源文件 `/obsm/X_hvg` 与 `/X` 是 hardlink，则输出文件也让 `/obsm/X_hvg` hardlink 到 `/X`，避免文件体积从约 74G 变成约 146G。

### 3.4 split/TOML 配置

新 context zero-shot 的 sorted TOML：

```text
/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_reruns_sorted/seed_42/donor8_train1_val3_test_zeroshot/parse_pbmc_donor8_train1_val3_test_zeroshot_seed42_sorted.toml
/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_reruns_sorted/seed_42/celltype13_train1_val4_test_zeroshot/parse_pbmc_celltype13_train1_val4_test_zeroshot_seed42_sorted.toml
```

State zero-shot split 解释：

- `[training] dataset = "train"` 表示所有未被 zero-shot 覆盖的 context 用于训练。
- `[zeroshot] dataset.Context = "val"/"test"` 表示该 context 的 perturbed cells 进入 val/test。
- held-out context 的 control/PBS cells 会作为 train subset 可见，同时也用于 val/test basal mapping 和 cell-eval 对照。

### 3.5 PCA 数据分布分析

PCA 分析目录：

```text
/data/zyfeng/State/results/summary/parse_pbmc_pca_donor_celltype
```

关键图片：

![PCA by cell type](../parse_pbmc_pca_donor_celltype/pca_by_cell_type.png)

![PCA by donor](../parse_pbmc_pca_donor_celltype/pca_by_donor.png)

结论：celltype 对全局表达分布的解释远强于 donor。

| 分组 | centroid distance mean | median | min | max |
|---|---:|---:|---:|---:|
| donor | 1.595 | 1.423 | 0.464 | 3.692 |
| cell_type | 9.570 | 10.076 | 1.876 | 14.385 |

这解释了为什么 celltype zero-shot 一般比 donor zero-shot 更难：held-out celltype 往往不是轻微 batch/context shift，而是整体表达状态变化。

## 4. 参数、环境与运行方式

### 4.1 State ST+HVG 旧四任务

脚本目录：

```text
/data/zyfeng/State/Script/env_files/Parse_PBMC_celltype_context
/data/zyfeng/State/Script/env_files/Parse_PBMC_donor_context
```

典型运行方式：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_celltype_context/zeroshot
CUDA_VISIBLE_DEVICES=3 nohup bash run_all.sh > run_all_gpu3.$(date +%Y%m%d_%H%M%S).log 2>&1 &

cd /data/zyfeng/State/Script/env_files/Parse_PBMC_donor_context/zeroshot
CUDA_VISIBLE_DEVICES=6 nohup bash run_all.sh > run_all_gpu6.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

主要参数：

| 参数 | ST+HVG 旧四任务 |
|---|---|
| `EMBED_KEY` | `X_hvg` |
| `OUTPUT_SPACE` | `gene` |
| `TRAIN_MAX_STEPS` | 80k |
| `TRAIN_BATCH_SIZE` | 32 |
| `CELL_SET_LEN` | 512 |
| `hidden_dim` | 768 |
| encoder/decoder layers | 4/4 |
| `num_workers` | 通常 16 |
| `control_pert` | `PBS` |
| predict profile | `minimal` |

耗时量级：State ST+HVG zero-shot 完整训练约 14-17 小时；donor/celltype few-shot 曾因空间问题中断后用 best checkpoint 补跑 predict/cell-eval。

### 4.2 State ST+SE

脚本目录：

```text
/data/zyfeng/State/Script/env_files/Parse_PBMC_ST_SE
```

关键步骤：

```bash
# 1. SE embedding 处理
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_ST_SE
bash prepare_se_processed_data.sh

# 2. filter 到 SE protein-coding genes
bash run_filter_se_h5ad_to_protein_genes.sh

# 3. 按 donor/cytokine 排序以支持 consecutive loading
bash run_sort_protein_h5ad_by_donor_cytokine.sh

# 4. donor zero-shot 训练
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_ST_SE/donor_context/zeroshot
CUDA_VISIBLE_DEVICES=1 nohup bash run_all_sorted.sh > run_all_st_se_donor_zeroshot.$(date +%Y%m%d_%H%M%S).log 2>&1 &

# 5. 用 best ckpt 补 predict + cell-eval
CUDA_VISIBLE_DEVICES=1 nohup bash run_predict_best_sorted.sh > predict_best_st_se_donor_zeroshot.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

主要参数：

| 参数 | ST+SE donor zero-shot |
|---|---|
| `EMBED_KEY` | `X_state` |
| `OUTPUT_SPACE` | `all` |
| gene space | 18,308 protein-coding genes |
| `TRAIN_MAX_STEPS` | 80k 目标，实际中途使用 best ckpt |
| `TRAIN_BATCH_SIZE` | 16 |
| `CELL_SET_LEN` | 256 |
| `num_workers` | 4 |
| `use_consecutive_loading` | true |

ST+SE 的训练能跑，但 predict + cell-eval 在 protein gene space 下极重，cell-eval wall-clock 明显长于 2000 HVG。

### 4.3 新 context zero-shot sorted/consecutive 100k 任务

脚本目录：

```text
/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42
```

Donor 任务运行：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/donor8_train1_val3_test_zeroshot
CUDA_VISIBLE_DEVICES=0 nohup bash run_train_predict_minimal_sorted_consecutive.sh \
  > run_train_predict_minimal_sorted_consecutive_100k_nopseudobulk_gpu0.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Celltype 任务运行：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/celltype13_train1_val4_test_zeroshot
CUDA_VISIBLE_DEVICES=2 nohup bash run_train_predict_minimal_sorted_consecutive.sh \
  > run_train_predict_minimal_sorted_consecutive_100k_nopseudobulk_gpu2.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

关键 env：

```text
/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/donor8_train1_val3_test_zeroshot/state_st_hvg_sorted_consecutive.env
/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/celltype13_train1_val4_test_zeroshot/state_st_hvg_sorted_consecutive.env
```

主要参数：

| 参数 | 设置 |
|---|---|
| `EMBED_KEY` | `X_hvg` |
| `OUTPUT_SPACE` | `gene` |
| `DATA_NUM_WORKERS` | 16 |
| `USE_CONSECUTIVE_LOADING` | true |
| `TRAIN_MAX_STEPS` | 100000 |
| `TRAIN_BATCH_SIZE` | 16 |
| `CELL_SET_LEN` | 256 |
| `VAL_SUBSAMPLE_FRACTION` | 0.02 |
| `training.val_freq` | 2000 |
| `PREDICT_PROFILE` | minimal |
| `PREDICT_PSEUDOBULK` | 0 |
| `PREDICT_SKIP_ADATAS` | 1 |

注意：如果 `PREDICT_PSEUDOBULK=1`，DE 指标会因为 pseudobulk target/ref membership 过少而出现 `de_nsig_counts_real=0`，因此做 DE-level cell-eval 时必须关掉。

### 4.4 CellFlow state-matched / official embeddings

旧 state-matched 四任务脚本：

```text
/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_state_matched
```

结合 State HVG 与 CellFlow official embeddings 的流程：

```text
/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_state_hvg_official_embeddings
/data/zyfeng/CellFlow/Script/state_matched/run_parse_pbmc_cellflow_state_matched.py
```

官方 original-condition 对照：

```text
/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_original_condition
/data/zyfeng/CellFlow/Script/pbmc_original_condition/run_pbmc_original_condition.py
```

Coverage CellFlow：

```text
/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_donor_cytokine_coverage/global/seed_42
```

单任务运行示例：

```bash
cd /data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_donor_cytokine_coverage/global/seed_42
CUDA_VISIBLE_DEVICES=0 nohup bash run_one.sh k4 > logs/k4_pca_gpu0.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

并行脚本：

```bash
bash run_k1_k2_k4_k8_parallel2.sh
bash run_k1_k2_k4_k8_parallel4_gpu0_gpu2.sh
```

## 5. 结果汇总与解释

### 5.1 四任务 State / baseline / CellFlow 综合结果

综合图：

![integrated metrics](../parse_pbmc_integrated_report_20260723/integrated_selected_metric_grid.png)

不含 CellFlow 的图，用于避免 CellFlow 极端值压缩 y 轴：

![integrated no cellflow](../parse_pbmc_integrated_report_20260723/integrated_selected_metric_grid_no_cellflow.png)

核心观察：

- State ST+HVG 在四个核心任务上整体优于 CellFlow state-matched 和 mean baselines。
- Donor 任务普遍好于 celltype 任务，原因包括 donor 间表达分布更近、test context 的 perturbation signal 更稳定。
- ST+SE donor zero-shot 相比 ST+HVG 在部分指标上提升，尤其 `overlap_at_N`、`precision_at_N`、`pearson_delta` 和 MSE/MAE 表现更好；但代价是 protein gene space predict/cell-eval 很慢。
- Context mean baseline 的 MSE/MAE 可能很低，但 DE overlap/precision 为 0 或很低，因此不能只看均值误差。

Donor zero-shot ST+HVG/ST+SE/baseline 对比：

![donor ST comparison](../parse_pbmc_integrated_report_20260723/donor_zeroshot_st_hvg_st_se_comparison.png)

### 5.2 新 donor8 train / val / test 结果

训练与速度：

![donor training](../parse_pbmc_context_zeroshot_sorted_consecutive_100k/donor8_train1_val3_test/donor8_train1_val3_test_training_loss_speed.png)

Cell-eval：

![donor cell eval](../parse_pbmc_context_zeroshot_sorted_consecutive_100k/donor8_train1_val3_test/donor8_train1_val3_test_cell_eval_metric_grid.png)

| target donor | overlap_at_N | precision_at_N | pearson_delta | mse | mae | discrimination_score_l1 |
|---|---:|---:|---:|---:|---:|---:|
| Donor10 | 0.295 | 0.357 | 0.488 | 0.000919 | 0.0152 | 0.890 |
| Donor11 | 0.343 | 0.381 | 0.521 | 0.000858 | 0.0150 | 0.836 |
| Donor12 | 0.347 | 0.394 | 0.509 | 0.000724 | 0.0139 | 0.833 |

解释：三个 unseen donor 表现比较稳定，说明在 donor axis 上，State 能较好利用 held-out donor control basal state 和训练 donor 中学到的 cytokine effect 泛化到新 donor。

### 5.3 新 celltype13 train / val / test 结果

训练与速度：

![celltype training](../parse_pbmc_context_zeroshot_sorted_consecutive_100k/celltype13_train1_val4_test/celltype13_train1_val4_test_training_loss_speed.png)

Cell-eval：

![celltype cell eval](../parse_pbmc_context_zeroshot_sorted_consecutive_100k/celltype13_train1_val4_test/celltype13_train1_val4_test_cell_eval_metric_grid.png)

| target celltype | overlap_at_N | precision_at_N | pearson_delta | mse | mae | discrimination_score_l1 |
|---|---:|---:|---:|---:|---:|---:|
| MAIT | 0.184 | 0.220 | 0.584 | 0.00106 | 0.0138 | 0.993 |
| pDC | 0.043 | 0.078 | 0.249 | 0.00967 | 0.0421 | 0.726 |
| Plasmablast | 0.023 | 0.027 | 0.124 | 0.01798 | 0.0518 | 0.658 |
| HSPC | 0.013 | 0.023 | 0.117 | 0.01461 | 0.0515 | 0.764 |

Celltype 内差异诊断：

```text
/data/zyfeng/State/results/summary/parse_pbmc_celltype_zeroshot_variation/celltype_variation_diagnosis_zh.md
```

![celltype variation](../parse_pbmc_celltype_zeroshot_variation/celltype_level_factors_and_metrics.png)

![perturbation strength](../parse_pbmc_celltype_zeroshot_variation/perturbation_level_de_strength_vs_performance.png)

解释：

- MAIT 最好：细胞数多、真实 perturbation DE signal 强、PCA 上离训练 celltype 最近。
- Plasmablast 差：细胞数最少，真实 DE 数量极低，很多 perturbation 接近弱响应，DE 排序指标天然不稳定。
- HSPC/pDC 差：真实 DE 数量不高，但预测 DE 数明显偏多，说明存在 over-prediction 或 expression shift calibration 问题。
- perturbation 层面 `de_nsig_counts_real` 与 `pearson_delta` Spearman 相关约 0.74，说明真实扰动效应强弱是结果差异的重要来源。

### 5.4 Donor-cytokine coverage 初步结果

对比图：

![coverage metric grid](../parse_pbmc_donor_cytokine_coverage_state_cellflow/state_cellflow_metric_comparison_grid.png)

当前结果量级：

| model | k | overlap_at_N | precision_at_N | pearson_delta | mse | mae | discrimination_score_l1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| State ST+HVG | 1 | 0.318 | 0.346 | 0.418 | 0.000670 | 0.00937 | 0.736 |
| State ST+HVG | 2 | 0.316 | 0.345 | 0.396 | 0.001155 | 0.0131 | 0.815 |
| CellFlow PCA | 4 | 0.210 | 0.278 | 0.190 | 0.002513 | 0.0218 | 0.572 |

解释：目前 k 不一致，不能作最终公平结论。但从量级看，CellFlow k4 的 overlap/precision 没有完全崩坏，明显好于早期 state-matched 四任务中 celltype 任务的表现；但 `pearson_delta` 仍低于 State。

## 6. 指标体系

### 6.1 当前 cell-eval 指标

| 指标 | 目的 | 越大/越小越好 |
|---|---|---|
| `overlap_at_N` | 预测 DE top genes 与真实 DE top genes 重合度 | 越大越好 |
| `precision_at_N` | 预测 DE top genes 中真实 DE 的比例 | 越大越好 |
| `pearson_delta` | 预测 perturb-control delta 与真实 delta 的相关性 | 越大越好 |
| `mse` | 表达均值误差 | 越小越好 |
| `mae` | 表达平均绝对误差 | 越小越好 |
| `discrimination_score_l1` | 预测分布是否更接近真实 perturbation 而非其他 perturbation/control | 越大越好 |
| `de_nsig_counts_real/pred` | 真实/预测显著 DE gene 数 | 诊断指标 |

注意：MSE/MAE 不能单独代表 perturbation prediction 好坏。Context mean baseline 可能 MSE/MAE 很低，但 DE 指标很差。

### 6.2 已加入的诊断指标

| 指标/分析 | 目的 | 脚本 |
|---|---|---|
| perturbation cell count | 判断每个 cytokine 细胞数是否影响结果 | `/data/zyfeng/State/Script/analyze_parse_pbmc_perturbation_difficulty.py` |
| real DE strength | 判断真实 response 强弱是否影响预测 | `/data/zyfeng/State/Script/analyze_parse_pbmc_perturbation_difficulty.py` |
| real mean abs delta / L2 delta / cosine distance | 衡量 perturbation-control 表达差异强度 | `/data/zyfeng/State/Script/analyze_parse_pbmc_perturbation_difficulty.py` |
| donor/celltype PCA centroid distance | 衡量 held-out context 是否远离训练分布 | PCA 分析输出目录 `/data/zyfeng/State/results/summary/parse_pbmc_pca_donor_celltype` |
| celltype-level factor correlation | 分析 celltype 间差异来源 | `/data/zyfeng/State/Script/analyze_celltype_zeroshot_variation.py` |
| CellFlow validation curves | 判断 CellFlow training/validation 是否稳定 | `/data/zyfeng/State/Script/add_cellflow_validation_to_integrated_report.py` |

### 6.3 建议新增的指标

| 建议指标 | 目的 | 建议脚本位置 |
|---|---|---|
| calibration ratio: `de_nsig_counts_pred / de_nsig_counts_real` | 判断模型是否过预测或欠预测 DE 数量 | 可加入 `/data/zyfeng/State/Script/analyze_celltype_zeroshot_variation.py` |
| delta norm ratio: `||delta_pred|| / ||delta_real||` | 判断 perturbation effect 幅度是否被放大/压缩 | 建议新建 `/data/zyfeng/State/Script/compute_parse_pbmc_delta_calibration_metrics.py` |
| per-perturbation direction agreement | 判断 DE genes 方向是否一致，而不只看集合重叠 | 可扩展 `analyze_parse_pbmc_perturbation_difficulty.py` |
| context-nearest-neighbor baseline | 与最近训练 celltype/donor 的 response 做 baseline 比较 | 建议新建 `/data/zyfeng/State/Script/compute_nearest_context_response_baseline.py` |
| bootstrap confidence interval | 给 overlap/pearson 等指标加置信区间 | 建议新建 `/data/zyfeng/State/Script/bootstrap_cell_eval_metrics.py` |
| per-cell distribution metrics: MMD / energy distance / Wasserstein | 捕捉分布形状，而不是只看均值和 DE | 可在保存 `adata_pred/adata_real` 时计算；若 `--skip-adatas` 则无法计算 |
| low-expression gene filter sensitivity | 判断 DE 指标是否受低表达 gene 噪声影响 | 可扩展 cell-eval 前预过滤流程 |

建议优先新增：

1. `de_nsig_counts_pred / real` 和 `delta norm ratio`，因为当前 HSPC/pDC 的问题明显是预测 DE 过多。
2. `direction agreement`，因为 overlap/precision 不区分方向。
3. bootstrap CI，因为 Plasmablast 细胞少、真实 DE 弱，单点均值不稳定。

## 7. 复现与维护规范

### 7.1 环境

State：

```bash
conda activate state_env
export TMPDIR=/data/zyfeng/State/tmp
export NUMBA_CACHE_DIR=/data/zyfeng/State/tmp/numba_cache
export MPLCONFIGDIR=/data/zyfeng/State/tmp/matplotlib_cache
export WANDB_MODE=disabled
```

CellFlow：

```bash
conda activate cellflow
export TMPDIR=/data/zyfeng/CellFlow/tmp
export MPLCONFIGDIR=/data/zyfeng/CellFlow/tmp/matplotlib_cache
```

### 7.2 结果整理脚本

综合报告：

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python /data/zyfeng/State/Script/summarize_parse_pbmc_integrated_report.py
```

新 context zero-shot 100k 结果：

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python /data/zyfeng/State/Script/plot_parse_pbmc_context_zeroshot_sorted_consecutive_results.py
```

Celltype 差异诊断：

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python /data/zyfeng/State/Script/analyze_celltype_zeroshot_variation.py
```

Perturbation difficulty：

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python /data/zyfeng/State/Script/analyze_parse_pbmc_perturbation_difficulty.py
```

PCA 结果目录：

```text
/data/zyfeng/State/results/summary/parse_pbmc_pca_donor_celltype
```

### 7.3 文件清理原则

优先保留：

- `metrics.csv`
- `config.yaml`
- `hparams.yaml`
- `run_metadata.json`
- `*_results.csv`
- `*_agg_results.csv`
- final summary CSV/PNG/MD
- final `best.ckpt` / `last.ckpt`，如果还要补 predict

可以压缩或移动到 `/data_fast` 的中间文件：

- 大型 `adata_pred.h5ad` / `adata_real.h5ad`，如果已有 cell-eval CSV 且短期不再算 distribution metrics。
- CellFlow cache 目录 `/data/zyfeng/CellFlow/tmp/...`，确认不再 predict-only 复用时可删除。
- 未完成 run 的旧 checkpoint 目录，确认不会 resume 后再删。

## 8. 讨论与当前判断

### 8.1 State 的主要结论

State ST+HVG 在 donor zero-shot 和 donor few-shot 上表现稳定，说明模型可以利用 held-out donor control basal state 和训练 donor 中学到的 cytokine response 做泛化。ST+SE 在 Donor1 zero-shot 上进一步改善部分 DE 指标，但计算代价明显更高。

### 8.2 Celltype 任务为什么难

PCA 表明 celltype 是 Parse-PBMC 表达分布的主导来源。相比 donor，held-out celltype 更像跨细胞状态外推。因此 celltype zero-shot 结果高度依赖：

- held-out celltype 是否接近训练 celltype；
- 该 celltype 是否有足够 cells；
- 该 celltype 对 cytokine 是否有强且稳定的真实 response；
- 模型是否过预测 DE 数量。

这解释了 MAIT 明显好于 HSPC、pDC、Plasmablast。

### 8.3 CellFlow 当前定位

CellFlow state-matched 四任务结果整体弱于 State，尤其 celltype 任务。但 coverage k4 中 CellFlow 的 overlap/precision 已回到可比较量级，说明早期差结果不能简单归因于 CellFlow 模型本身，而更可能来自：

- State-style split 与 CellFlow 原文 condition 定义不一致；
- PCA 反投影影响 gene-level DE；
- donor/celltype/cytokine embedding 和 condition 粒度设置；
- validation 指标与最终 cell-eval 指标不一致。

### 8.4 下一步优先级

1. 补齐 State coverage k4/k8，形成 k1/k2/k4/k8 曲线。
2. 确认 CellFlow coverage k1/k2/k4/k8 同 k 的最终 cell-eval，避免跨 k 比较。
3. 给当前结果新增 DE calibration 和 delta norm ratio，判断 HSPC/pDC 的过预测程度。
4. 对 celltype zero-shot 做 ST+SE，判断 foundation embedding 是否缓解 celltype distribution shift。
5. 如果要汇报，建议将“donor 泛化较稳定、celltype 泛化受分布距离和真实 DE 强度强烈影响、CellFlow 在对齐流程中仍需校准”作为主线。
