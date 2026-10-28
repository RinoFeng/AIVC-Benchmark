# 组合扰动预测最终汇总（2026-10-27）

主报告：[组合扰动预测测评：最终汇总与完成审计](组合扰动预测测评_最终汇总与完成审计_zh.md)。

这是独立汇总目录，不替换历史实验。三类表达两档主实验完成，新加入PerturbNet/scBalFlow已全折评价，另有O'Neil简单基线。2026-10-28修订后，主报告只展示已完成正式评测的模型；未评测或工程检查未通过的模型仅保留在审计台账，不列入正文。效果不佳的已完成结果及指标限制仍如实保留。

## 文件

| 目录/文件 | 用途 |
|---|---|
| `audit/main_run_audit.csv` | 40个主输出逐项核验 |
| `audit/followup_run_audit.csv` | 52个PBMC后续任务核验 |
| `audit/FINAL_VALIDATION.json` | 报告、图、覆盖和基线验证结论 |
| `tables/plan_completion.csv` | 对照原方案的完成/阻塞/后续项目 |
| `tables/completed_evaluations.csv` | 报告展示的已完成评测任务 |
| `audit/report_revision_20261028_before/` | 本次精简前的报告与生成脚本快照 |
| `tables/new_models_all_layers.csv` | Norman/ComboSciPlex新旧模型多层指标，主分析与全覆盖 |
| `tables/paired_model_differences.csv` | 新旧模型的配对差异及组合bootstrap |
| `tables/PBMC_*.csv` | PBMC已完成实验的不同口径汇总 |
| `oneil/` | 本次新增功能评分五折基线、合同、验证、逐样本预测 |
| `figures/` | 六组PNG和PDF；报告逐图解释 |
| `logs/` | 本次脚本执行及初次问题排查日志 |
| `artifact_manifest.csv` | 正式脚本、表格、图片、报告SHA-256 |

`oneil_initial_tie_diagnostic_not_final/`仅供追溯：首轮常数预测并列时按名字打破并列，不用于最终排序结论；正式`oneil/`改为截止位并列的分数权重，无需任选一个药物名排前。

## 复现

```bash
cd /data/zyfeng/CellFlow/combination_resources_20261012/final_review_20261027
bash run_review.sh
```

入口自带日志、flock及退出记录。默认复核历史结果并重建报告，不重复已完成模型训练或O'Neil基线。O'Neil基线若不存在则自动补跑（4线程CPU）；已完成时校验代码/输入哈希，不静默改变合同。源码修改后需要明确新实验版本，不覆盖既有结果。

本次新增图使用英文轴标签，中文报告中逐一解释；未生成新的幻灯片或报告PDF。每幅图均有PDF矢量版。
