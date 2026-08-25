# 复现指南

## 0. 复现层级

本项目支持三种复现范围：

| 层级 | 所需输入 | 可复现内容 |
|---|---|---|
| 报告复现 | 仓库内紧凑结果表 | 汇总图、报告、PPT |
| 评估复现 | `adata_pred.h5ad` + `adata_real.h5ad` + DE CSV | Cell-Eval+ 指标与汇总 |
| 端到端复现 | Parse-PBMC、模型源码、embedding、checkpoint/算力 | 数据切分、训练、预测、全部评估 |

第三方模型源码与大文件未提交，端到端复现需自行取得。

## 1. 环境

原始服务器主要使用：

- `state_env`：State、Cell-Eval 与通用指标脚本
- CellFlow 项目环境：CellFlow 训练/预测
- 各第三方项目环境：PerturbDiff、Stack

仓库未冻结完整 lock file，因此首先检查脚本帮助和导入：

```bash
cd /path/to/AIVC-Benchmark-
make validate
conda run -n state_env python code/state/compute_cell_eval_plus_delta_metrics.py --help
```

## 2. 准备任务切分

任务定义见：

```text
configs/tasks/parse_pbmc_donor_zeroshot.yaml
configs/tasks/parse_pbmc_celltype_zeroshot.yaml
```

生成并验证 split manifest：

```bash
conda run -n state_env python code/state/build_split_manifest.py --help
conda run -n state_env python code/state/validate_split_manifest.py --help
```

State consecutive loading 需要数据按分组排序；相关入口：

```text
workflows/state_parse_pbmc/st_hvg/00_prepare_sorted_h5ad_and_toml.sh
workflows/state_parse_pbmc/st_se/00_prepare_sorted_h5ad_and_toml.sh
```

## 3. 训练与预测

### State ST+HVG

```bash
# Review and replace server paths before execution.
sed -n '1,220p' workflows/state_parse_pbmc/st_hvg/01_run_one_train_predict_full.sh
bash workflows/state_parse_pbmc/st_hvg/01_run_one_train_predict_full.sh donor 0
```

脚本中的服务器绝对路径需要按环境调整。实际 benchmark 参数见
[`state_st_hvg.yaml`](../configs/models/state_st_hvg.yaml)。

### State ST+SE

```bash
# Review and replace server paths before execution.
sed -n '1,240p' workflows/state_parse_pbmc/st_se/01_run_one_train_predict_full.sh
RUN_PREDICT=0 bash workflows/state_parse_pbmc/st_se/01_run_one_train_predict_full.sh donor 0
```

训练与预测分离。生成 full-protein prediction 后，可提取 common 2000 HVG：

```bash
conda run -n state_env python code/state/extract_h5ad_to_gene_list_clean.py \
  --adata-pred /path/adata_pred.h5ad \
  --adata-real /path/adata_real.h5ad \
  --gene-list /path/common_hvg2000.txt \
  --outdir /path/hvg2000_pair
```

### CellFlow

按 [`workflows/cellflow_parse_pbmc/README.md`](../workflows/cellflow_parse_pbmc/README.md) 执行：

```text
prepared dataset -> manifests -> train -> predict -> inverse PCA -> full Cell-Eval
```

### PerturbDiff 与 Stack

模型训练代码位于外部项目，本仓库只保存参数记录和 benchmark 后处理。Stack 在评估前必须
执行匹配采样：

```bash
conda run -n state_env python code/state/sample_stack_h5ad_pair_matched_stratified.py --help
```

## 4. Cell-Eval Full

不同安装版本的 Cell-Eval CLI 可能不同，应先运行其 `--help`。本项目中的可执行 wrapper：

```text
workflows/state_parse_pbmc/st_se/run_cell_eval_st_se_celltype_split_full.sh
workflows/cellflow_parse_pbmc/run_cell_eval_donor_by_donor.sh
workflows/cellflow_parse_pbmc/run_cell_eval_celltype_by_celltype.sh
```

输出至少保留：

```text
results.csv or metrics.csv
*_pred_de.csv
*_real_de.csv
```

## 5. Frozen PCA

首次为任务重建模板：

```bash
bash workflows/extra_metrics/fit_parse_pbmc_frozen_pca_templates.sh
```

或直接调用：

```bash
conda run -n state_env python code/state/fit_frozen_eval_pca_from_h5ad.py --help
```

拟合输入必须是 reference real cells，而不是任一模型预测。保存的 PCA 和 MMD gamma 在同一任务
的所有模型间复用。

## 6. Cell-Eval+

对一个 pair 运行 delta、distribution 和可选 DE recovery：

```bash
ADATA_PRED=/path/adata_pred.h5ad \
ADATA_REAL=/path/adata_real.h5ad \
PRED_DE=/path/pred_de.csv \
REAL_DE=/path/real_de.csv \
OUTDIR=/path/cell_eval_plus \
PERT_COL=cytokine \
CONTROL_PERT=PBS \
GROUP_COLS=donor,cytokine \
CONTROL_GROUP_COLS=donor \
GENE_LIST=/path/common_hvg2000.txt \
PCA_MODEL_IN=/path/donor_eval_pca.joblib \
MMD_GAMMA=0.0035575852582500666 \
bash code/state/run_cell_eval_plus_all_for_pair.sh
```

Celltype combined pair 改为：

```bash
GROUP_COLS=cell_type,cytokine
CONTROL_GROUP_COLS=cell_type
MMD_GAMMA=0.003854921888775256
```

单 held-out context 文件仅使用 `GROUP_COLS=cytokine`，`CONTROL_GROUP_COLS` 留空。

## 7. 汇总与报告

主汇总脚本：

```bash
sed -n '1,220p' code/state/summarize_parse_pbmc_all_completed_metrics_20260819.py
sed -n '1,220p' code/state/generate_parse_pbmc_final_evaluation_report_20260819.py
```

这些阶段脚本没有统一 CLI，且仍含服务器默认路径。重跑前应在工作副本中更新输入/输出根目录，
不要直接无参数执行，也不要覆盖仓库内阶段性 artifact。

## 8. 完成判定

一个 model × task × gene-space 组合只有在以下内容齐全时才视为完成：

- prediction pair 可读且 gene mapping 一致；
- Cell-Eval full 主表；
- pred/real DE CSV；
- delta metrics；
- common-space 下的 frozen-PCA distribution metrics；
- DE recovery metrics；
- context/cytokine macro 汇总与来源 manifest。
