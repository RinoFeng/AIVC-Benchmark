# 已知限制

## 数据范围

- 当前主结论集中在 Parse-PBMC cytokine 数据，不代表小分子药物、CRISPR 或其他平台。
- Tahoe 和独立验证集尚未进入同等完整的最终主表。
- 当前没有系统剂量响应、时间响应和 few-shot 曲线。

## 统计协议

- Cell-Eval full DE 的显著性受 pred/real/control cell count 影响。
- 严格 equal-cell repeated DE 尚未完成；PR-AUC、ROC-AUC 和显著 DE 数应作为辅助。
- Top100 偏向核心高效应基因，Top500 偏向更广响应；任何单一 K 都不能代表全部机制恢复。
- Bootstrap 的有效重复单位是 held-out context/perturbation，而不是单细胞。

## Gene Space

- Common 2000 HVG 是公平主比较，但不能评价 HVG 之外的机制。
- Native-space gene universe 不同，数值不能直接视为严格模型排名。
- ST+SE full-protein 与 Stack native-space 的 frozen-PCA distribution 未进入严格横向排名。
- Stack 与 common HVG 的实际交集可能少于 2000，必须记录实际 gene count。

## 模型与计算

- Stack 原始 prompt/query 预测细胞数与 real 不一致，当前通过分层匹配缓解，但匹配本身改变了
  评估样本组成。
- 大型 dense H5AD 会产生极高内存与 I/O 开销；部分 workflow 使用拆分、采样或 preload。
- 第三方模型源码 commit、完整环境 lock 和 checkpoint 未收录，端到端 bitwise 复现尚不可保证。
- 历史 workflow 含服务器绝对路径，迁移时需要显式参数化。

## 指标解释

- 高 `pearson_delta` 不等于恢复了单细胞分布或关键机制。
- 高 PDS 只说明正确干预在真实 response 库中最可辨识，不代表准确的效应大小。
- 分布距离依赖固定 PCA、采样 cap 和 bandwidth；不同设置下数值不可直接比较。
- 当前 group 内 KMeans abundance 未冻结 cluster，只能诊断，不能用于主排名。
- mean baseline 可能在平均效应指标上很强，因此模型只有稳定超越 baseline 才能证明学习到
  context-specific response。

## 后续优先级

1. 增加 Tahoe、小分子剂量/时间任务和独立验证集。
2. 实现 equal-cell repeated DE 与 paired bootstrap difference。
3. 补充 context interaction、pathway/GSEA 和机制一致性。
4. 冻结容器、依赖 lock、外部源码 commit 和数据版本 hash。
5. 将历史绝对路径 workflow 重构为统一配置驱动 CLI。
