# 多扰动组合预测 Benchmark

## 当前结论与入口

优先阅读[最终汇总与完成审计](final_review_20261027/组合扰动预测测评_最终汇总与完成审计_zh.md)。
该版本已加入2026-10-28审查修订：DE有效组、共同支持precision、PBMC预算/输出口径、留donor覆盖、CODEX条件均值。
历史部署报告中的待办或失败模型不属于最新正式比较；保留历史代码是为了追溯，不代表完成评测。

| 数据与任务 | 正式模型 | 训练与测试逻辑 | 强基线 |
|---|---|---|---|
| Dong/CINEMA-OT PBMC cytokine | CellFlow、CODEX | singles只训练control/单因子；LOCO训练其余组合，测试完整留出组合；另做留donor | 不变化、加和、IFN-β-only、零增量/零交互 |
| Norman CRISPRa | SAMS-VAE、PerturbNet | singles与5折组合留出；两个单基因均可见；四臂充分支持主分析117组合 | 不变化、单因子、加和、零交互 |
| ComboSciPlex A549 小分子 | CODEX、scBalFlow | 完整四臂的7组合；singles与7折LOCO，不能把其余组合混入主表 | 不变化、单药、加和、零交互 |
| O'Neil 功能协同 | 均值、Ridge、ExtraTrees | 无序药对隔离的5折；训练内验证选点 | 全局均值、细胞系均值、身份特征 |

## 阅读顺序

1. [简版冻结方案](benchmark_plan_20261020/组合扰动预测测评方案_带教汇报简版_zh.md)。
2. [模型原理、架构与适用边界](reports_curated_20261023/03_组合预测模型原理架构与适用边界_zh.md)。
3. [v2结果](benchmark_v2_20261021/report/v2_results_zh.md)：修正版CODEX与CellFlow训练预算。
4. [PBMC增量与标签敏感性](pbmc_followup_20261022/report/PBMC组合增量与标签敏感性报告_zh.md)：条件均值/抽样、三seed、跨donor、编码对照。
5. [新增模型配置与运行合同](new_models_benchmark_20261023/README.md)：PerturbNet、scBalFlow本地适配；不是原论文严格复现。
6. [最新最终报告](final_review_20261027/组合扰动预测测评_最终汇总与完成审计_zh.md)与[完整多层汇总表](final_review_20261027/tables/new_models_all_layers.csv)。

## 执行阶段与参数

保留各版本原有 `scripts/`、`configs/`、顶层runner与 `contracts/`；合同目录保存原runs中的小型参数文件，不含权重或预测。
入口详见[全脚本索引](../../docs/research_script_index.md)。顺序为：

1. 原始数据及标签审计，确认control/A/B/AB、组分、时间/剂量元数据。
2. 冻结组合级划分，训练数据选择基因、PCA、带宽，不使用测试组合调参。
3. 小规模工程检查通过后按各折训练；测试组合不能进入表达VAE或验证集。
4. 同一基因空间、相同源control合同生成A/B/AB；检查完成标记，不凭日志停止判断完成。
5. 统一评估器计算总效应、增量、交互、分布与辅助DE，再进行组合宏平均。

| 模型 | 本地已记录参数示例 | 解释限制 |
|---|---|---|
| CellFlow | 2000基因、训练PCA100；100k及最高500k预算的验证选点 | PBMC三seed表用100k，不是500k三次重复 |
| CODEX | Gaussian抽样与条件均值分开报告 | 条件均值改善不证明生成分布改善 |
| PerturbNet | 表达VAE hidden128/latent10/1层/ZINB/700epochs；20flows、hidden1024、50epochs | GO条件先验复用，表达VAE和响应流按折重训 |
| scBalFlow | 两阶段；FM dim256/4层/6头，200epochs，Heun50步 | dummy剂量不是实际剂量响应验证，不能用测试R2路由 |

其他具体lr/batch/epoch以合同和代码为准。第三方代码、预训练先验与环境必须另外获取。

## 评价边界

`gain = baseline RMSE - model RMSE`：正值更好，不是百分比。总响应、第二因子增量、交互分别计算，不相加为总分。
显著DE使用等细胞数MWU+BH重复计算，当前为辅助，不是native cell-eval；NaN和有效组数必须一起报告。
看到LOCO改善不等于掌握新组分外推。组合表达预测与O'Neil功能协同评分不能直接比较数值或合并排行榜。
当前模型未稳定全面超过强参照，不能据单指标宣称组合机制或临床疗效得到验证。
