# 多扰动组合预测研究包

2026-10-12。本轮审阅19个已下载工具＋已有CellFlow，共20个方法；取得19篇公开全文/作者论文的本地存档，PHAROS以可检索正文和官方复现材料补充，未取得完整本地全文。不是20个模型均已复现。

## 建议阅读顺序

1. [完整合并报告](multi_perturbation_literature_and_benchmark_report_zh.md)：文献、研究框架、新数据在同一文件中。
2. [逐模型文献总结](01_model_literature_review_zh.md)：机制、组合证据、限制与适用数据。
3. [评测研究框架](02_benchmark_research_framework_zh.md)：任务留出、信息合同、强基线、五层指标、执行阶段。
4. [新增数据及下载状态](03_new_data_audit_zh.md)：sciPlex4完成；iNeuron受磁盘保护暂停；4i源站访问受限。

## 关键发现

- biolord原论文双基因预测是两个单因子预测delta相加，应作为学习型加和基线。
- Squidiff双药验证的4i是蛋白/形态成像，不是RNA。
- MARSY的单药响应是多任务训练标签，不是默认推理输入。
- T1仅single训练和T2见过其他组合必须分表；不由“additive split”名称猜训练信息。
- 组合整体重建、第二因子增量、非加和交互、药效协同是不同层次。

## 可执行资源

- [模型任务矩阵](tables/model_task_matrix.csv)：20模型，优先级、现有运行证据、接口/许可阻碍。
- [文献来源与SHA256](tables/paper_archive_inventory.csv)、`papers/`：留档原文，不对外再分发授权不明全文。
- [研究配置草案](configs/benchmark_protocol.json)：DRAFT，尚未正式冻结，不启动训练。
- `scripts/check_condition_manifest.py`：按细胞manifest检查组合与组分泄漏；9项合成断言通过。
- `scripts/download_sciplex4.py`、`scripts/audit_sciplex4.py`：官方下载与低内存完整性检查，已执行完成。
- `scripts/download_ineurons.py`：固定官方commit及SHA256，150GiB空闲保护，当前因空间不足退出。
- [过程记录](execution_record_zh.md)。

本轮没有启动任何GPU训练，没有更改state_env/cellflow依赖，没有删除原数据。PDF解析器仅安装在本目录`vendor/`。
