# `compute_mean_baselines.py` 使用说明

本文档说明脚本 [compute_mean_baselines.py](/data/zyfeng/State/Script/compute_mean_baselines.py) 的当前用途、参数含义，以及与 `cell-eval` 的正确衔接方式。

## 1. 当前脚本职责

这个脚本现在只负责 baseline 构建，不再在脚本内部直接调用 `cell-eval`。

它做的事情是：

1. 读取已经预处理好的 `train_data.h5ad`
2. 读取 benchmark split manifest
3. 按 split 可见性规则，在 `train + control` 可见细胞上计算均值 baseline
4. 默认裁剪到 `var['highly_variable']` 对应的 HVG 表达空间
5. 导出每个 baseline 对应的：
   - `adata_pred.h5ad`
   - `adata_real.h5ad`
   - `baseline_summary.json`
5. 写出总览文件 `run_summary.json`

后续评测需要单独调用：

```bash
cell-eval run ...
```

这样做的目的是把“baseline 生成”和“cell-eval 评估”拆成两个独立进程，避免在同一个 Python 进程里同时堆积大矩阵和评测中间结果，尤其是在 Parse_PBMC donor 这种大规模场景下更稳定。

## 2. 支持的 baseline

目前支持：

- `perturbation_mean`
- `context_mean`
- `all`

### 2.1 `perturbation_mean`

对训练可见数据中的每个 perturbation 求平均表达：

```text
prediction(cell with perturbation p) = mean(visible cells with perturbation p)
```

这个 baseline 使用 perturbation 信息，不使用目标 context 特异信息。

### 2.2 `context_mean`

对训练可见数据中的每个 context 求平均表达：

```text
prediction(cell in context c) = mean(visible cells in context c)
```

这个 baseline 使用 context 信息，不使用 perturbation 信息。

注意：

- baseline 的均值仍然从 `train + control` 可见细胞中计算
- 输出的 `adata_pred.h5ad` / `adata_real.h5ad` 包含 `test + control` 细胞
- 这是 `cell-eval run` 的要求，因为它需要在 real/pred AnnData 中找到 control perturbation

## 3. 输入文件

### 3.1 `--adata-path`

通常指向 State 预处理后的：

```bash
/data/zyfeng/State/.../processed_data/train_data.h5ad
```

作用：

- 提供表达矩阵 `X`
- 提供 `obs` 中的 context / perturbation / batch 等元信息

建议始终使用 State 预处理后的表达空间，这样 baseline 和 State 模型预测结果处于同一空间，更适合直接比较。

默认情况下，脚本会使用 `var['highly_variable']` 对应的 HVG genes。对于当前 Parse_PBMC 流程，这会把输出限制在 2000 genes，从而和 State `eval_best.ckpt/adata_pred.h5ad` 的评估空间对齐。

如果输入 h5ad 中存在 `obsm['X_hvg']`，脚本会优先直接读取这个矩阵，而不是从全基因 `X` 中临时切列。当前 Parse_PBMC processed 数据就包含 `obsm['X_hvg']`，这也是大规模 donor baseline 的推荐路径。

### 3.2 `--manifest-path`

split manifest JSON，一般由 `build_split_manifest.py` 生成。

作用：

- 指定协议类型：`fewshot` / `zeroshot` / `perturb_holdout`
- 指定哪些细胞属于 `train / val / test / control`
- 约束 baseline 只能使用训练可见的细胞来计算均值

这是最关键的输入之一。没有 manifest，就无法保证 baseline 遵守 benchmark 可见性规则。

## 4. 输出结构

如果运行：

```bash
--baseline all
```

则典型输出如下：

```text
output_dir/
├── run_summary.json
├── perturbation_mean/
│   ├── baseline_summary.json
│   ├── adata_pred.h5ad
│   └── adata_real.h5ad
└── context_mean/
    ├── baseline_summary.json
    ├── adata_pred.h5ad
    └── adata_real.h5ad
```

注意：

- 这里不再包含 `cell-eval` 输出
- `cell-eval` 结果会在后续单独执行 `cell-eval run` 后写入对应目录
- 输出的 `adata_pred.h5ad` / `adata_real.h5ad` 覆盖 manifest 中的 `test + control` split

## 5. 参数说明

### 5.1 `--adata-path`

输入表达矩阵文件路径。

示例：

```bash
--adata-path /data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad
```

### 5.2 `--manifest-path`

split manifest 的 JSON 路径。

示例：

```bash
--manifest-path /data/zyfeng/State/splits/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/parse_pbmc_fewshot_seed42_manifest.json
```

### 5.3 `--output-dir`

baseline 输出目录。

示例：

```bash
--output-dir /data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42
```

### 5.4 `--baseline`

指定运行哪个 baseline。

可选值：

- `perturbation_mean`
- `context_mean`
- `all`

推荐日常直接使用：

```bash
--baseline all
```

### 5.5 `--chunk-size`

分块读取 `h5ad.X` 时的行块大小。

作用：

- 控制大数据集读取时单次载入内存的规模

默认值：

```bash
--chunk-size 32768
```

通常不需要改。

### 5.6 `--matrix-key`

当前仅支持：

```bash
--matrix-key X
```

保留这个参数主要是为了接口兼容，当前无需改动。

### 5.7 `--num-threads`

这个参数现在主要用于运行记录和后续 wrapper 传参，本脚本本身不会像 `cell-eval` 一样显式多线程并行评测。

示例：

```bash
--num-threads 8
```

### 5.8 `--feature-space`

控制 baseline 输出的基因空间。

默认值：

```bash
--feature-space highly_variable
```

含义：

- `highly_variable`：只输出 `adata.var['highly_variable'] == True` 的基因，默认用于对齐 State HVG 评估结果
- `all`：输出所有基因，不建议用于当前 Parse_PBMC donor baseline，因为会生成非常大的 h5ad 文件

当前 Parse_PBMC donor baseline 应使用默认 `highly_variable`，不要使用 `all`。

### 5.9 `--max-eval-cells-per-combo`

控制是否对评测集按 `(context, perturbation)` 组合做下采样。

当前默认值是：

```bash
--max-eval-cells-per-combo 0
```

含义：

- `0`：不下采样，保留全量评测细胞
- 正整数：每个 `(context, perturbation)` 组合最多保留这么多细胞

目前为了避免结果偏差，默认全量输出，不做下采样。

### 5.10 `--subsample-seed`

只有在 `--max-eval-cells-per-combo` 大于 0 时才会生效。

作用：

- 控制下采样时的随机种子

默认值：

```bash
--subsample-seed 42
```

## 6. 推荐运行方式

推荐不要手动分两步敲很多命令，而是直接调用封装好的 rerun 脚本：

[run_parse_pbmc_baseline_rerun.sh](/data/zyfeng/State/Script/run_parse_pbmc_baseline_rerun.sh)

默认情况下，它会按以下顺序执行：

1. `compute_mean_baselines.py`
2. `cell-eval run` for `perturbation_mean`
3. `cell-eval run` for `context_mean`

第 1 步会生成每个 baseline 的 `test + control`：

- `adata_pred.h5ad`
- `adata_real.h5ad`
- `baseline_summary.json`

如果只想生成 h5ad、不继续评测，需要显式设置：

```bash
RUN_CELL_EVAL=0 bash /data/zyfeng/State/Script/run_parse_pbmc_baseline_rerun.sh ...
```

如果 baseline h5ad 已经生成完成，只想从已有文件继续跑 `cell-eval`，可以设置：

```bash
SKIP_BASELINE_BUILD=1 bash /data/zyfeng/State/Script/run_parse_pbmc_baseline_rerun.sh ...
```

该模式会检查两个 baseline 目录下是否存在 `adata_pred.h5ad` 和 `adata_real.h5ad`，缺文件会直接报错退出。

## 7. 典型命令

### 7.1 donor few-shot

```bash
bash /data/zyfeng/State/Script/run_parse_pbmc_baseline_rerun.sh donor fewshot Donor1 0.3 42
```

### 7.2 donor zero-shot

```bash
bash /data/zyfeng/State/Script/run_parse_pbmc_baseline_rerun.sh donor zeroshot Donor1 0.3 42
```

### 7.3 celltype few-shot

```bash
bash /data/zyfeng/State/Script/run_parse_pbmc_baseline_rerun.sh celltype fewshot pDC 0.3 42
```

### 7.4 celltype zero-shot

```bash
bash /data/zyfeng/State/Script/run_parse_pbmc_baseline_rerun.sh celltype zeroshot pDC 0.3 42
```

## 8. 结果解释

构建完成后，每个 baseline 子目录下会先有：

- `adata_pred.h5ad`
- `adata_real.h5ad`
- `baseline_summary.json`

在 `cell-eval run` 完成后，还会追加生成：

- `*_agg_results.csv`
- 其他 `cell-eval` 评测输出

如果只看到 `adata_pred.h5ad` / `adata_real.h5ad`，说明 baseline 构建完成了，但评测还没跑或者评测中断了。
