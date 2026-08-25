# Pipeline Usage

主脚本：

- [Pipeline.sh](/data/zyfeng/State/Script/Pipeline.sh)

## 1. 结果目录规范

`Pipeline.sh` 现在固定使用以下结果目录：

```text
/data/zyfeng/State/results/<model>/<dataset>/<protocol>/<context>/alpha_<x>/seed_<y>/
```

对应的 split 目录：

```text
/data/zyfeng/State/splits/<dataset>/<protocol>/<context>/alpha_<x>/seed_<y>/
```

例如：

```text
/data/zyfeng/State/results/state/replogle/fewshot/k562/alpha_0.3/seed_42/
/data/zyfeng/State/splits/replogle/fewshot/k562/alpha_0.3/seed_42/
```

## 2. 每个 run 的标准元信息

每个结果目录下都会写入：

`run_metadata.json`

至少包含：

1. `model`
2. `dataset`
3. `protocol`
4. `alpha`
5. `seed`
6. `manifest_path`

另外还补充了：

1. `validation_json_path`
2. `validation_md_path`
3. `result_dir`
4. `split_dir`
5. `state_toml_path`
6. `context`

这样后续就可以稳定支持 `aggregate_benchmark_results.py`。

## 3. 当前流程顺序

`Pipeline.sh` 的顺序已经固定为：

1. 生成 split manifest
2. 校验 split manifest
3. 写 `run_metadata.json`
4. 打印 `State preprocess/train/predict` 命令
5. 如果开关打开，再真正执行 `state`

## 4. 默认行为

当前脚本默认：

1. `RUN_SPLIT_BUILD=1`
2. `RUN_SPLIT_VALIDATE=1`
3. `RUN_PREPROCESS=0`
4. `RUN_TRAIN=0`
5. `RUN_PREDICT=0`

也就是说：

1. 默认会生成 split 并做校验
2. 默认不会真正运行 `state`

这符合当前阶段“先固定 benchmark 协议，再手动启动训练”的目标。

## 5. 协议支持情况

目前 `build_split_manifest.py` 支持：

1. `in_distribution`
2. `fewshot`
3. `zeroshot`
4. `perturb_holdout`

但从 `State` 训练接口角度看，当前能直接映射到 `State TOML` 的只有：

1. `fewshot`
2. `zeroshot`

原因是 `State` 官方 TOML 当前天然表达的是 context-level `fewshot / zeroshot` 规则。

因此：

1. `in_distribution`
2. `perturb_holdout`

目前可以完成：

1. split 生成
2. split 校验
3. 结果目录规范化
4. metadata 固定

但若要直接喂给 `state tx train`，还需要后续补一个自定义 loader 或额外 split 适配层。

## 6. 你现在最常改的参数

在 [Pipeline.sh](/data/zyfeng/State/Script/Pipeline.sh) 顶部修改：

1. `PROTOCOL`
2. `TARGET_CONTEXT`
3. `ALPHA`
4. `SEED`
5. `RUN_PREPROCESS`
6. `RUN_TRAIN`
7. `RUN_PREDICT`
