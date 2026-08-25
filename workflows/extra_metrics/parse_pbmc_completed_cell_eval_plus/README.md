# Parse-PBMC completed Cell-Eval+ batch scripts

创建时间：2026-08-13

目标：对已经完成 cell-eval 的 Parse-PBMC 任务计算扩展指标。

包含模型：

```text
ST+HVG
CellFlow
perturbation mean baseline
context mean baseline
```

包含任务：

```text
donor zero-shot
celltype zero-shot
```

当前 manifest：

```text
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/parse_pbmc_completed_pairs.tsv
```

输出根目录：

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
```

## 1. 检查输入文件

```bash
bash /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/check_manifest_files.sh
```

## 2. 顺序运行全部任务

默认运行：

```text
RUN_DELTA=1
RUN_DISTRIBUTION=1
RUN_DE_RECOVERY=1
MAX_CELLS_PER_GROUP_DELTA=5000
MAX_CELLS_PER_GROUP_DIST=500
MMD_SUBSAMPLE=500
N_SLICED_PROJECTIONS=64
```

命令：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
nohup bash run_from_manifest_sequential.sh \
  > logs/run_all_parse_pbmc_completed_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## 3. 只跑 donor 或 celltype

Donor：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
TASK_FILTER=donor nohup bash run_from_manifest_sequential.sh \
  > logs/run_donor_parse_pbmc_completed_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Celltype：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
TASK_FILTER=celltype nohup bash run_from_manifest_sequential.sh \
  > logs/run_celltype_parse_pbmc_completed_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## 4. 只跑某个模型

示例：只跑 ST+HVG：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
MODEL_FILTER=ST_HVG nohup bash run_from_manifest_sequential.sh \
  > logs/run_st_hvg_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

可选模型名：

```text
ST_HVG
CellFlow
perturbation_mean_baseline
context_mean_baseline
```

## 5. 更高精度但更慢的参数

如果要更稳定的 distribution 指标：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
MAX_CELLS_PER_GROUP_DELTA=10000 \
MAX_CELLS_PER_GROUP_DIST=1000 \
MMD_SUBSAMPLE=1000 \
N_SLICED_PROJECTIONS=128 \
FORCE=1 \
nohup bash run_from_manifest_sequential.sh \
  > logs/run_all_highcap_parse_pbmc_completed_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## 6. 汇总结果

```bash
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/collect_cell_eval_plus_summaries.py
```

输出：

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/combined_cell_eval_plus_summary.csv
```

## 7. 注意

当前这些任务的 DE 明细采用 cell-eval per-context 命名：

```text
<context>_pred_de.csv
<context>_real_de.csv
```

批量脚本会自动合并为标准输入：

```text
de_inputs/merged_pred_de.csv
de_inputs/merged_real_de.csv
```

这批默认会计算：

```text
delta/global effect 扩展指标
distribution metrics with frozen PCA
DE recovery metrics from merged per-context DE CSV
```

如果后续另有标准命名的 DE CSV，可以在 manifest 里直接填入 `pred_de` 和 `real_de`，再设置：

```bash
RUN_DELTA=0 RUN_DISTRIBUTION=0 RUN_DE_RECOVERY=1
```

## 8. 2026-08-13 gene-list 匹配失败修复

如果旧日志里看到：

```text
ValueError: No genes from --gene-list are present in both pred and real
```

原因通常是 ST+HVG 的 `adata_pred/adata_real.var_names` 保存成了位置编号 `0..1999`，而 frozen PCA 模板的 gene list 是基因名。两者维度一致但名字无法匹配。

当前脚本已修复为：

```text
pred.n_vars == real.n_vars == len(gene_list)
-> 自动使用 native column order
-> 输出 evaluation_gene_space=gene_list_position_fallback
-> 保留 gene_list_hash 和 warning
```

因此 ST+HVG 任务日志里出现下面内容是预期行为，不是错误：

```text
Evaluation gene space: {'evaluation_gene_space': 'gene_list_position_fallback', ...}
```

如果维度不一致，脚本仍会退出，避免 silently mismatch genes。

批量脚本现在会显式输出每个任务的 task log，并在失败时把 task log 最后 80 行写回 batch log：

```text
[task log] /path/to/cell_eval_plus_run.YYYYMMDD_HHMMSS.log
[delta done]
[distribution done]
[de_recovery done]
[failed] MODEL/TASK exit_code=...
[failed tail]
```

建议失败后重跑单个任务先验证：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus
MODEL_FILTER=ST_HVG TASK_FILTER=donor FORCE=1 nohup bash run_from_manifest_sequential.sh \
  > logs/run_st_hvg_donor_retry.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## 9. 2026-08-13 DE feature 数字编号到 gene symbol 的映射

ST+HVG 的 `adata_pred/adata_real` 可能把 `var_names` 保存成 `0..1999`，部分 cell-eval DE CSV 里的 `feature` 也可能是同样的数字编号。当前 Cell-Eval+ 脚本统一使用 frozen PCA 模板的 gene list 做位置映射：

```text
feature i 或 adata column i
= pca_eval_genes.txt 第 i 行 gene symbol
```

批量 wrapper 在 `PARSE_PBMC_TEMPLATE_TASK=donor|celltype` 时会自动设置：

```text
GENE_LIST=<template>/pca_eval_genes.txt
DE_GENE_LIST=<template>/pca_eval_genes.txt
PCA_MODEL_IN=<template>/eval_pca.joblib
MMD_GAMMA=<template>/mmd_gamma.json
```

因此不需要手动传 `DE_GENE_LIST`。DE recovery 日志或 summary 中若出现下面字段，说明数字 feature 已被映射回 gene symbol：

```text
evaluation_gene_space=gene_list_position_mapped_de
de_feature_mapping=feature_index_to_gene_list_position
pred_de_positional_feature_min=0
pred_de_positional_feature_max=1999
real_de_positional_feature_min=0
real_de_positional_feature_max=1999
```

当前导出的显式映射表：

```text
/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv
```

## 10. CellFlow dense h5ad 高内存快速模式

CellFlow 的 `adata_pred/adata_real` 是 large dense uncompressed h5ad，但行顺序不一定按 `donor/celltype x cytokine` 连续。默认逐 group backed-mode 读取会产生大量 HDF5 随机读，可能长时间没有 `Processed 20/N groups` 输出。

当前 wrapper 支持：

```text
PRELOAD_X_IN_MEMORY=1
```

含义：

```text
1. 先读取必要 obs / gene metadata。
2. 将 pred.X 和 real.X 一次性顺序读入 RAM。
3. 后续 delta/distribution 的 group 抽样和均值计算都从内存数组读取。
```

适用条件：

```text
单个 CellFlow Parse-PBMC task 大约 pred.X 32 GiB + real.X 32 GiB。
建议可用内存 >= 150 GiB；当前 900 GiB 机器可用。
```

推荐 CellFlow 重跑命令：

```bash
cd /data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus

MODEL_FILTER=CellFlow TASK_FILTER=donor FORCE=1 PRELOAD_X_IN_MEMORY=1 \
MAX_CELLS_PER_GROUP_DELTA=5000 MAX_CELLS_PER_GROUP_DIST=500 MMD_SUBSAMPLE=500 \
nohup bash run_from_manifest_sequential.sh \
  > logs/run_cellflow_donor_highmem.$(date +%Y%m%d_%H%M%S).log 2>&1 &

MODEL_FILTER=CellFlow TASK_FILTER=celltype FORCE=1 PRELOAD_X_IN_MEMORY=1 \
MAX_CELLS_PER_GROUP_DELTA=5000 MAX_CELLS_PER_GROUP_DIST=500 MMD_SUBSAMPLE=500 \
nohup bash run_from_manifest_sequential.sh \
  > logs/run_cellflow_celltype_highmem.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```
