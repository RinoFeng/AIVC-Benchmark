# 测试流程报告

## 流程总览

```text
Parse-PBMC processed data
  -> frozen donor/celltype split
  -> model-specific preprocessing
  -> training and checkpoint selection
  -> single-cell prediction pair
  -> gene-symbol restoration and gene-space alignment
  -> Cell-Eval full and DE CSV
  -> Cell-Eval+ delta / DE recovery / frozen-PCA distribution
  -> context x cytokine macro aggregation
  -> common-HVG and native-space reports
```

## Stage 1: 数据与切分

输入必须包含 `donor`、`cell_type`、`cytokine` 和 PBS control。donor 与 celltype 任务使用
独立 split，但 seed 均为 42。切分通过 manifest 固化，避免模型各自随机划分。

质量门：

- train/validation/test context 不重叠；
- test context 未进入模型训练；
- 每个 target context 有 PBS；
- 记录 context × cytokine cell count；
- State consecutive loading 数据通过 contiguity validation。

## Stage 2: 模型预测

各模型保留原生预处理与训练逻辑，统一要求输出可映射的单细胞 `adata_pred` 与
`adata_real`。模型参数见 [`model_parameters.md`](model_parameters.md)。

质量门：

- pred/real 的表达尺度和 gene order 可确认；
- obs 中的 context 与 cytokine 标签保留；
- 输出 checkpoint、seed 和模型 variant 可追溯；
- Stack 在进入统计评估前完成分层细胞数匹配。

## Stage 3: Cell-Eval Full

Cell-Eval 负责基础指标和 DE 统计。按 held-out donor/cell type 分文件执行可降低峰值内存，
也便于失败重跑。最终使用 `full`，而不是训练期 `minimal`。

质量门：

- 每个 test context 有完整指标文件；
- `pred_de.csv` 与 `real_de.csv` 均非空；
- target 名称能映射回 cytokine；
- 不把中断任务的部分 CSV 混入汇总。

## Stage 4: Cell-Eval+

Cell-Eval+ 分三个独立模块：

1. delta：全局效应方向、强度、斜率和 sign match；
2. DE recovery：复用 Cell-Eval DE CSV，不重复计算 DE；
3. distribution：common-HVG 下使用 frozen PCA 和 fixed MMD gamma。

质量门：

- `evaluation_gene_space`、`n_eval_genes`、`gene_list_hash` 一致；
- donor/celltype 使用正确 grouping；
- PCA metadata 的 gene hash 与输入一致；
- 不接受模型单独拟合 PCA 的结果进入 common-space 主表；
- 数值 sanity check 无越界、无系统性 NaN。

Sanity check 记录：
[`cell_eval_plus_sanity_check_20260814.md`](../artifacts/metrics_framework/cell_eval_plus_sanity_check_20260814.md)。

## Stage 5: 汇总

最小汇总单位为 held-out context × cytokine。先对 cytokine 等权，再对 held-out context
等权；原始 context 点与误差条一并展示，避免宏平均掩盖失败 context。

输出分两张主表：

- common 2000 HVG：严格跨模型主比较；
- native space：模型原生能力补充，明确不可严格横排的项。

## 当前结果覆盖

| task | model | common HVG core | common PCA distribution | native core | native PCA distribution |
|---|---|---:|---:|---:|---:|
| donor | Context mean | 完成 | 部分 | 同 common | 部分 |
| donor | Perturbation mean | 完成 | 完成 | 同 common | 完成 |
| donor | CellFlow | 完成 | 完成 | 同 common | 完成 |
| donor | PerturbDiff | 完成 | 完成 | 同 common | 完成 |
| donor | State ST+HVG | 完成 | 完成 | 同 common | 完成 |
| donor | State ST+SE | 完成 | 完成 | 部分 | 未纳入严格比较 |
| donor | Stack matched | 完成 | 未纳入 | 完成 | 未纳入 |
| celltype | Context mean | 完成 | 部分 | 同 common | 部分 |
| celltype | Perturbation mean | 完成 | 完成 | 同 common | 完成 |
| celltype | CellFlow | 完成 | 完成 | 同 common | 完成 |
| celltype | PerturbDiff | 完成 | 完成 | 同 common | 完成 |
| celltype | State ST+HVG | 完成 | 完成 | 同 common | 完成 |
| celltype | State ST+SE | 完成 | 完成 | 完成 | 未纳入严格比较 |
| celltype | Stack matched | 完成 | 未纳入 | 完成 | 未纳入 |

“core”指扰动识别、global delta 和 DEG recovery 的主指标。表格是最终汇总快照的覆盖状态，
不是对模型质量的判断。

## 可审计输出

- 任务配置：[`configs/tasks`](../configs/tasks)
- 评估配置：[`configs/evaluation`](../configs/evaluation)
- 模型配置：[`configs/models`](../configs/models)
- 批量运行 manifest：[`workflows/extra_metrics`](../workflows/extra_metrics)
- 文件来源：[`manifests/backup_sources.tsv`](../manifests/backup_sources.tsv)
- 最终结果：[`results_catalog.md`](results_catalog.md)
