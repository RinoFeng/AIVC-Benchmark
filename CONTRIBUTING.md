# Contributing

该仓库目前为私有 benchmark。新增模型、任务或结果时应遵循以下规则。

## 新增模型

1. 在 `configs/models/<model>.yaml` 记录实际生效参数与来源。
2. 明确 native gene space、输出尺度、seed 和 checkpoint 选择规则。
3. 生成 common-HVG pair，并记录 gene-list hash。
4. 完成 donor 与 celltype 的 Cell-Eval full 和 Cell-Eval+。
5. 若协议有例外，在配置和 `docs/known_limitations.md` 同时说明。

## 新增任务

1. 在 `configs/tasks` 固定 context、perturbation、control 和 split。
2. 从 reference real cells 拟合任务级 frozen PCA 与 MMD gamma。
3. 定义评估单位、control matching 和 macro aggregation。
4. 添加 source manifest 与完成状态。

## 结果提交

- 提交紧凑 CSV、图、MD/PDF 报告，不提交 H5AD、checkpoint、日志或大中间表。
- 每张主图应能追溯到输入 CSV 和生成脚本。
- 不覆盖历史 artifact；新阶段使用新的日期目录。
- 报告必须区分 common-space 与 native-space。
- 失败或缺失指标使用空值并解释，不用 0 冒充实际结果。

## 提交前检查

```bash
make validate
make inventory
git status --short
```

不要提交凭据、SSH key、内部 token 或无授权的第三方资产。
