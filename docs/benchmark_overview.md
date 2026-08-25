# Benchmark 总览

## 目标

该 benchmark 评估虚拟细胞模型能否在**训练中未见过的实验条件**下，预测细胞受到
cytokine 干预后的表达响应。重点不是只比较一个相关系数，而是回答五个递进问题：

1. 模型能否识别正确干预？
2. 模型能否恢复整体响应方向与强度？
3. 模型能否找回关键差异基因及其方向？
4. 模型能否恢复单细胞分布，而不只是平均表达？
5. 模型在不同 donor、cell type 和 cytokine 上是否稳定？

## 任务

### Unseen donor

- 训练：Donor2/5/7/8/9/10/11/12
- 验证：Donor1
- 测试：Donor3/4/6
- 评估单位：`donor × cytokine`
- control：同 donor 的 PBS

### Unseen cell type

- 训练：13 个 cell type
- 验证：cDC
- 测试：B Intermediate/Memory、CD14 Mono、CD4 Memory、pDC
- 评估单位：`cell_type × cytokine`
- control：同 cell type 的 PBS

完整机器可读定义位于 [`configs/tasks`](../configs/tasks)。

## 模型

| 名称 | 输入/输出特点 | benchmark 中的角色 |
|---|---|---|
| State ST+HVG | 2000 HVG 训练与预测 | common-space 主模型 |
| State ST+SE | State embedding 输入，全 protein space 输出 | native/full-space 与 common-HVG 双重评估 |
| CellFlow | PCA 表示中的 flow model | common-space 主模型 |
| PerturbDiff | 2000 维条件扩散模型 | common-space 主模型 |
| Stack | prompt/query 生成，约 15k native genes | 匹配采样后评估 |
| Context mean | 同 context 的可见 response 均值 | 低成本 baseline |
| Perturbation mean | 可见 context 的平均 perturbation delta | 强 mean baseline |

## 比较层次

### Common 2000 HVG

这是跨模型主表。所有模型对齐到同一个 2000-gene list，并复用同任务的 frozen PCA 和
MMD gamma。该层尽可能排除输出空间和 PCA 坐标系差异。

### Native space

该层回答“模型按原生配置能做到什么”，但不构成严格公平排名。ST+SE 和 Stack 的输出
维度远大于 2000 HVG，误差、DE 数量和分布统计都可能随 gene universe 改变。

## 结果入口

- 最终综合报告：
  [`parse_pbmc_virtual_cell_evaluation_final_report_zh.md`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/parse_pbmc_virtual_cell_evaluation_final_report_zh.md)
- 主结果表：
  [`main_common_hvg2000_task_model_summary_wide.csv`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/main_common_hvg2000_task_model_summary_wide.csv)
- Native-space 表：
  [`main_native_space_task_model_summary_wide.csv`](../artifacts/parse_pbmc_all_completed_metrics_report_20260819/main_native_space_task_model_summary_wide.csv)
- 完整索引：[`results_catalog.md`](results_catalog.md)

## 当前边界

当前结论主要来自一个 cytokine 数据集，不能直接外推到小分子药物、剂量响应、时间响应或
独立实验平台。项目下一步应加入 Tahoe、剂量/时间、few-shot、独立验证和严格 repeated DE。
