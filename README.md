# AIVC Benchmark

面向 AI 虚拟细胞（AIVC）扰动预测模型的可复现 benchmark 项目。当前版本以
Parse-PBMC 为主，系统比较 unseen donor 与 unseen cell type 两类零样本泛化任务，
覆盖 State ST+HVG、State ST+SE、CellFlow、PerturbDiff、Stack 和两个 mean
baseline。

本仓库不只是结果备份：它把**任务定义、模型实际运行参数、统一评估协议、执行脚本、
结果表与阶段报告**组织为一套可审计的 benchmark 工作流。

## Benchmark At A Glance

| 项目 | 当前范围 |
|---|---|
| 数据集 | Parse-PBMC cytokine perturbation |
| 泛化任务 | unseen donor；unseen cell type |
| 主比较空间 | common 2000 HVG |
| 补充比较 | 各模型 native gene space |
| 模型 | State ST+HVG、State ST+SE、CellFlow、PerturbDiff、Stack |
| Baseline | context mean、perturbation mean |
| 指标层级 | 扰动识别、全局效应、DEG 恢复、分布恢复、稳健性 |
| 固定设置 | seed 42；PBS control；frozen evaluation PCA；fixed MMD gamma |

## Repository Layout

```text
configs/       机器可读的任务、模型和评估协议配置
docs/          benchmark 设计、参数、复现、脚本和结果说明
environment/   评估环境与外部模型环境边界
code/          数据处理、评估、汇总、绘图和报告生成代码
workflows/     State、CellFlow、baseline、Stack 和扩展指标执行脚本
artifacts/     精选结果表、图片、报告与演示文稿
manifests/     文件来源、纳入范围、校验和及大文件排除记录
tools/         仓库校验、清单刷新和维护脚本
```

## Start Here

1. 阅读 [benchmark 总览](docs/benchmark_overview.md)，理解任务和比较边界。
2. 查看 [统一评估协议](docs/evaluation_protocol.md)，固定 gene space、分组与 PCA。
3. 查看 [模型参数](docs/model_parameters.md)，核对每个模型的实际生效配置。
4. 阅读 [环境说明](environment/README.md)，准备评估环境和外部模型项目。
5. 按 [复现指南](docs/reproduction_guide.md) 准备数据并执行评估。
6. 在 [脚本手册](docs/script_reference.md) 中查询单个程序的输入、输出和示例。
7. 在 [全量代码目录](docs/code_catalog.md) 中检查每个 Python/Shell 文件的调用入口。
8. 从 [结果目录](docs/results_catalog.md) 进入主表、图片和最终报告。

常用命令：

```bash
make validate       # 检查配置、Shell、核心 Python 语法和仓库体积
make inventory      # 刷新文件清单及 SHA-256
make catalog        # 刷新全量代码目录
make help
```

## Comparison Rules

- **主结论使用 common 2000 HVG。** 不把不同输出维度的 native-space 数值直接解释为
  模型能力差异。
- **native-space 仅作原生配置补充。** ST+SE 与 Stack 的原生空间明显大于 2000 HVG。
- **同一任务复用 frozen PCA 和 MMD gamma。** 不为每个模型单独拟合 evaluation PCA。
- **以 held-out context × cytokine 为评估单位。** 汇总时优先 context macro，而非按细胞数加权。
- **显著性类 DE 指标谨慎解释。** p-value/FDR 会受细胞数影响，effect-size ranking 指标优先。
- **Stack 使用匹配后的 pred/real pair。** 原始 prompt/query 生成机制会导致预测与真实细胞数不同。

详细规则见 [evaluation_protocol.md](docs/evaluation_protocol.md)。

## Reproducibility Boundary

Git 仓库包含可复现代码、配置和紧凑结果，但不包含：

- 原始或处理后的 AnnData（`*.h5ad`）；
- 模型 checkpoint 与大规模 embedding；
- 完整预测矩阵、长格式中间表和运行日志；
- frozen PCA 二进制文件（可由脚本和元数据重建）；
- 外部模型项目本身的源码与环境。

这些文件的服务器来源与排除原因记录在
[backup_sources.tsv](manifests/backup_sources.tsv) 和
[excluded_large_files.tsv](manifests/excluded_large_files.tsv)。在新环境复现时，需要先获得相应数据和
模型实现，再根据配置调整绝对路径。

## Status

当前仓库是 2026 年 8 月阶段性快照。Parse-PBMC 两类零样本任务及主要模型结果已纳入；
Tahoe、剂量/时间响应、few-shot、独立验证集和严格 equal-cell repeated DE 属于后续扩展。
已知限制见 [known_limitations.md](docs/known_limitations.md)。

## Maintainer Sync

在原始服务器刷新精选结果：

```bash
cd /data/zyfeng/aivc-benchmark-backup
bash tools/sync_selected_artifacts.sh
bash tools/build_inventory.sh
```

workflow 中保留的绝对路径用于来源审计；迁移到其他环境时需要改成相应数据根目录。

## Confidentiality And License

该仓库用于私有研究协作。未授予开源许可证，默认版权限制适用。未经确认，不应公开传播
未发表结果、公司模板、内部路径或第三方模型资产。
