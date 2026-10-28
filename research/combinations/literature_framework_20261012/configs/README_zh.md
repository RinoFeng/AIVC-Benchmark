# 研究合同文件

`benchmark_protocol.json`为方案草案，不会启动训练。`example_condition_manifest.csv`为4个虚构细胞，仅用于检查脚本，不是正式生物数据。

实际CSV每行一个细胞，要求：
- dataset_id：来源数据，不能只写模型名。
- obs_id：该数据集内全局唯一barcode；lane内重复barcode须前缀化。
- source_experiment：可追溯的实验/样本。
- context：选定背景键，可为donor|cell_type|time，但heldout-context参数必须精确匹配该键。
- components：JSON字符串数组，如 `["IFNb","IL6"]`；control是 `[]`。
- dose_map：JSON对象，keys和成分完全相同。确无剂量时值写 `presence_only`，不能捏造数字。control为 `{}`。
- time：实际时间标签，未知写 `unknown_not_dose_time_validated`，不能当一致时间证据。
- split：train/val/test。

默认combo合同对所有剂量/背景保持组合整组留出，防止AB/BA漏入训练。此检查不适合未经调整直接判断dose-interpolation的合法性。component模式必须传测试未见成分，且不能在train/val任何含它的组合中出现；验证使用另外的成分集合。context_combo允许目标control参与训练（transductive），若要完全inductive需额外禁止目标context所有训练行。

检查器仅查metadata；不会证明原始分组正确、不会检查预训练encoder是否泄漏，也不会替代四臂覆盖审计或真实独立实验确认。正式训练wrapper尚需按模型逐一适配，不在本次启动。
