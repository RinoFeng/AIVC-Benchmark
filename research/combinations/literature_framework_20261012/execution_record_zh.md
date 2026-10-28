# 执行过程与完成边界

日期2026-10-12，目录`/data/zyfeng/CellFlow/combination_resources_20261012/literature_framework_20261012`。

1. 读取此前模型清单、组合数据生物审计、PBMC三组合正式及组合特异性报告；不查进程、不修改旧结果。
2. 通过期刊、arXiv、Europe PMC和官方源码核对方法。执行`fetch_literature.py`，保存全文、文本、首次失败记录；补取Squidiff出版社正文、MARSY/DeepSynergy全文及CellFlow/MatchMaker作者PDF。最终19篇存档，PHAROS完整抓取403/429，保留公开正文与源码证据边界。
3. 在本目录`vendor/`通过`python -m pip install --target ... pypdf`安装小型PDF解析依赖；不改已有模型环境。某些PDF字体符号抽取有警告，原始PDF保留供核对；没有将抽取公式当唯一实现依据。
4. 经PHAROS复现追溯GSM7056151，读取GEO SOFT、FTP列表，按文件下载而非12.5GB整包。执行`download_sciplex4.py`，6/6成功，gzip完整性和SHA256留档。
5. 执行`audit_sciplex4.py`，分块读取192,432,512条稀疏坐标，确认58,347基因×266,662原始barcode范围和整数计数。没有全量dense；未做RDS反序列化/细胞QC/训练。
6. CellFlow全文追溯iNeuron官方HF资源，记录commit、LFS SHA256、7,235,766,706字节大小。运行`download_ineurons.py`时因`/data`余量低于150GiB退出，未写大文件；不是下载成功。4i官方源页面403/429，记录阻碍，不绕过授权。
7. 写逐模型综述、框架、数据补充和20模型矩阵。框架采用分模态、分seen-level、分control信息合同、强single/加和基线、组合交互、跨背景验证，不把临床探索当真值。
8. 运行`build_review_artifacts.py`，生成paper/source/hash清单、DRAFT配置和虚构4细胞manifest。
9. 运行`check_condition_manifest.py --self-test`，9断言通过；示例检查passed。另做脚本语法、配置JSON和Markdown本地链接检查，见`logs/final_validation.log`。

主要日志：`logs/fetch_literature.log`、`logs/download_sciplex4.log`、`logs/audit_sciplex4.log`、`logs/download_ineurons.log`、`logs/build_review_artifacts.log`、`logs/contract_selftest.log`、`logs/final_validation.log`。

未完成/未启动：新模型环境部署与训练、sciPlex4训练对象、iNeuron实际下载与QC、4i下载、PHAROS完整补充材料审阅。所有后续模型适配均需单独工程检查；本轮没有声称框架已成为一键运行20个模型的流水线。
