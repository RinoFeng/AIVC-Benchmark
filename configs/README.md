# Benchmark Configs

配置文件用于把任务定义、模型实际参数和评估规则从历史运行脚本中提取出来，便于审计和后续
配置驱动重构。

```text
tasks/       context split、control、grouping 和 aggregation
models/      模型实际生效参数、gene space 和特殊 benchmark 处理
evaluation/  common-HVG 主协议与 native-space 补充协议
```

共同约定：

- `schema_version`：当前配置结构版本；
- `*_id`：稳定逻辑名称，不使用易变化的绝对路径；
- `provenance.source`：参数证据来源；
- 数值写实际日志/脚本确认值，不用推测默认值；
- 特殊采样、缺失指标和不可比项必须显式记录。

当前 YAML 是协议记录，不会自动驱动所有历史 workflow。新增统一 runner 前，不应假设修改 YAML
会改变旧 Shell 脚本行为。
