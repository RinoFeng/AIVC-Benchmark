# SLE 跨数据集迁移与 State 测试

范围：2026 年 8 月至 10 月的已整理研究。目标是评估迁移可靠性并生成候选 cytokine 排名，不是证明某因子致病或其阻断具有疗效。

## 报告与结果

1. [综合方法、证据与 UMAP](reports/SLE_mapping_review_20261009/SLE_mapping_and_State_testing_comprehensive_report_20261009_zh.md)：旧 anchor/adapter、整合工具、scANVI reference/query、joint reference、Kang 验证与 State 测试。
2. [统一三分支比较](reports/SLE_three_branch_State_report_20261015/SLE_three_branch_State_comprehensive_report_20261015_zh.md)：unadapted、mapping、joint 的 reference、State 与疾病方向排名。
3. [五分支排名整合](reports/SLE_five_branch_cytokine_rankings_20261016/SLE_five_branch_cytokine_rankings_zh.md)：加入 SE 分支，与 scANVI 分支区分。
4. [同向/反向排名](reports/SLE_five_branch_cytokine_rankings_20261016/opposite_direction/opposite_direction_readme_zh.md)及[90 因子 cosine 表](reports/SLE_five_branch_cytokine_rankings_20261016/opposite_direction/all_methods_cosine_bidirectional_ranks.csv)。
5. [Parse 到 SLE 反向映射](reports/Parse_to_SLE_mapping_brief_20261021/Parse_to_SLE_mapping_brief_zh.md)：正反方向 SE 适配、SLE reference/query QC 与 UMAP。

## 工作流

| 阶段 | 代码目录 | 用途与顺序 |
|---|---|---|
| 数据审计、旧 adapter、整合工具 | [sle_external_validation](Script/sle_external_validation) | 准备数据、control 兼容性、训练/验证分离、输入 gate 与 stress test；失败分支标为敏感性分析 |
| 真实 IFN-β 迁移验证 | [kang_ifnb_transfer](Script/kang_ifnb_transfer) | 不变化、实测效应搬用、State 读取 control 的比较 |
| latent 与训练规模探索 | [scanvi_state_pilot](Script/scanvi_state_pilot)、[100k](Script/scanvi_state_100k)、[fullscale](Script/scanvi_state_fullscale) | 历史 pilot 不冒充全类型、原规模正式结果 |
| 全类型 reference 与 State | [scanvi_state_alltypes](Script/scanvi_state_alltypes) | 审计、reference、编码、训练、Parse 测试、SLE 预测 |
| 三分支冻结比较 | [sle_three_branch_20261013](Script/sle_three_branch_20261013) | reference → encode → QC → 分支独立 State 训练 → 预测 → Flare 排名 |
| SE diagonal 与重训 | [代表性 diagonal](Script/sle_se_diagonal_representative_20261015)、[适配后重训](Script/sle_se_adapter_retrain_20261015) | 与 scANVI latent 分支分开解释 |
| 反向映射 | [sle_reverse_mapping_20261020](Script/sle_reverse_mapping_20261020) | Parse query 到 SLE reference；不是疾病预测准确性的替代证据 |

三分支源码中的 reference 设置为 latent=128、hidden=256、2 层、NB；训练包含独立验证与 early stopping。
State 训练入口默认150k步、有效batch=32；微批大小/BF16由启动脚本控制。以上仅指该版本，不适用于所有历史分支。
实际重跑前需检查对应入口和配置，不能用跨版本默认值补齐缺失参数。

## 结果如何解释

- UMAP 混合用于展示，必须同时看类型保留、donor 保留、域区分和 Parse 扰动保留；不能仅以混合好坏判定能否预测。
- SLE Healthy/Flare/Managed 是观察性状态，不是给同一患者施加90种因子的实验真值。
- cosine 同向靠前是疾病方向模拟候选；反向只是潜在逆转方向，不等于治疗有效。
- 排名在每个方法、细胞类型和疾病对比内定义。不同 latent 空间的 cosine 绝对值不直接排名模型；跨方法比较用一致性与真实响应验证。
- C2/C4 存在患者重叠及历史多轮查看；必须按报告中的独立性审计解释，不能自动称为全新盲测。
- 原始临床表、患者级结果、完整矩阵与运行日志留在服务器；本仓库只是紧凑证据和代码快照。
