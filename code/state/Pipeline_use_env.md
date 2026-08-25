# Pipeline Env Driver

主脚本：

- [Pipeline_use_env.sh](/data/zyfeng/State/Script/Pipeline_use_env.sh)

模板配置：

- [pipeline_env_template.env](/data/zyfeng/State/Script/pipeline_env_template.env)

## 1. 使用方式

这个版本不再要求你修改脚本本体，而是传入一个外部配置文件：

```bash
bash /data/zyfeng/State/Script/Pipeline_use_env.sh /path/to/your_pipeline.env
```

例如：

```bash
bash /data/zyfeng/State/Script/Pipeline_use_env.sh /data/zyfeng/State/Script/pipeline_env_template.env
```

## 2. 配置文件该怎么写

配置文件是普通的 shell `env` 文件，本质上就是一组变量赋值：

```bash
DATASET="replogle"
PROTOCOL="fewshot"
SEED="42"
RAW_ADATA_PATH="/data_fast/jony/AIVC/datasets/Replogle_Nadig/replogle.h5ad"
CONTEXT_COL="cell_line"
PERT_COL="gene"
CONTROL_PERT="non-targeting"
TARGET_CONTEXT="k562"
ALPHA="0.3"
```

要求：

1. 每行一个变量赋值
2. 建议字符串全部加双引号
3. 可以引用前面已定义变量，例如 `METADATA_PATH="${RAW_ADATA_PATH}"`
4. 不要写任意 shell 命令，只写变量

## 3. 变量分类

### 3.1 核心身份变量

这些变量决定这次 run 是什么实验。

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `PROJECT_ROOT` | 否 | 项目根目录，默认 `/data/zyfeng/State` |
| `MODEL` | 否 | 模型名，默认 `state` |
| `MODEL_CONFIG_NAME` | 否 | 传给 `state tx train` 的 `model=...` 配置名，默认跟 `MODEL` 相同 |
| `DATASET` | 是 | 数据集逻辑名，例如 `replogle` |
| `PROTOCOL` | 是 | `in_distribution` / `fewshot` / `zeroshot` / `perturb_holdout` |
| `SEED` | 是 | 随机种子，用于 split 和结果目录命名 |
| `RUN_TAG` | 否 | 同一 `seed` 下区分不同超参数实验的附加标签；设置后结果写到 `seed_<y>/<RUN_TAG>/` |

### 3.2 数据路径变量

这些变量定义数据和预处理目录。

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `RAW_ADATA_PATH` | 是 | 原始数据路径，通常是 `h5ad` |
| `METADATA_PATH` | 否 | metadata 来源路径；默认等于 `RAW_ADATA_PATH` |
| `STATE_DATASET_DIR` | 是 | `State` 训练数据目录，例如 `/data/zyfeng/State/replogle/data/processed_data`；若不存在，pipeline 会自动 `mkdir -p`，并打印明确日志 |

### 3.3 元信息列变量

这些变量必须和数据中的真实列名一致。

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `CONTEXT_COL` | 是 | context 列，例如 `cell_line`、`donor`、`cell_type` |
| `PERT_COL` | 是 | 扰动列，例如 `gene`、`drug`、`cytokine` |
| `CONTROL_PERT` | 是 | control 标签，例如 `non-targeting` |
| `BATCH_COL` | 否 | batch/source 列，例如 `gem_group`、`library_id` |
| `MIN_CELLS_PER_COMBO` | 否 | 最小 `context x perturbation` 细胞数，默认 `20` |

### 3.4 协议变量

不同协议使用不同变量。

#### `fewshot`

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `TARGET_CONTEXT` | 是 | few-shot 目标 context，例如 `k562` |
| `ALPHA` | 是 | support 比例，例如 `0.1`、`0.3`、`0.5` |
| `VAL_FRAC` | 否 | 在 held-out perturbations 中划分验证集比例，默认 `0.1` |

#### `zeroshot`

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `TARGET_CONTEXT` | 是 | 要整体留出的 context |
| `VAL_CONTEXTS` | 否 | 可选验证 context，多个用逗号分隔 |

#### `in_distribution`

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `TARGET_CONTEXT` | 是 | 参与随机拆分的 context；多个可逗号分隔 |
| `TRAIN_FRAC` | 否 | 训练集细胞比例，默认 `0.7` |
| `VAL_FRAC` | 否 | 验证集细胞比例，默认 `0.1` |

#### `perturb_holdout`

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `HOLDOUT_FRAC` | 条件必需 | 全局 held-out perturbation 比例 |
| `HOLDOUT_PERTS` | 条件必需 | 明确指定 held-out perturbation 列表，多个用逗号分隔 |
| `VAL_FRAC` | 否 | held-out perturbation 中划分验证子集比例，默认 `0.1` |

规则：

1. `perturb_holdout` 至少要设置 `HOLDOUT_FRAC` 或 `HOLDOUT_PERTS` 之一
2. `fewshot` 必须设置 `ALPHA`
3. `fewshot / zeroshot / in_distribution` 通常都需要 `TARGET_CONTEXT`

### 3.5 运行环境变量

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `CONDA_ENV` | 否 | conda 环境名，默认 `state_env` |
| `WANDB_MODE` | 否 | 默认 `disabled` |
| `NUMBA_CACHE_DIR` | 否 | `numba` 缓存目录；默认 `${PROJECT_ROOT}/tmp/numba_cache` |
| `MPLCONFIGDIR` | 否 | `matplotlib` 缓存目录；默认 `${PROJECT_ROOT}/tmp/matplotlib_cache` |

### 3.6 脚本路径变量

通常不用改。

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `SPLIT_SCRIPT` | 否 | split 生成脚本路径 |
| `VALIDATE_SCRIPT` | 否 | split 校验脚本路径 |

### 3.7 输出目录变量

通常不用改。

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `RESULTS_ROOT` | 否 | benchmark 结果根目录 |
| `SPLITS_ROOT` | 否 | split 结果根目录 |

### 3.8 State 超参数变量

只有在你准备真正训练时才需要关注。

| 变量 | 是否必需 | 说明 |
| --- | --- | --- |
| `NUM_HVGS` | 否 | preprocess 时 HVG 数量，默认 `2000` |
| `EMBED_KEY` | 否 | `State` 输入 embedding key，默认 `X_hvg` |
| `OUTPUT_SPACE` | 否 | `State` 输出空间，默认 `gene` |
| `DATA_NUM_WORKERS` | 否 | dataloader worker 数，默认 `4` |
| `TRAIN_MAX_STEPS` | 否 | 训练步数，默认 `200` |
| `TRAIN_CKPT_EVERY_N_STEPS` | 否 | checkpoint 保存间隔，默认 `2000` |
| `TRAIN_BATCH_SIZE` | 否 | batch size，默认 `8` |
| `TRAIN_LR` | 否 | 学习率，默认 `1e-3` |
| `CELL_SET_LEN` | 否 | `State` 模型参数，默认 `256` |
| `MODEL_HIDDEN_DIM` | 否 | `State` 隐层维度；不设则不显式覆盖 |
| `MODEL_BATCH_ENCODER` | 否 | 是否开启 batch encoder，例如 `True` / `False` |
| `STATE_TRAIN_EXTRA_ARGS` | 否 | 额外透传给 `state tx train` 的原始 Hydra 覆盖参数，多个参数用空格分隔 |
| `WANDB_TAGS` | 否 | 传给 `wandb.tags` 的标签字符串 |
| `PREDICT_CHECKPOINT` | 否 | 默认 `final.ckpt` |

### 3.9 执行开关变量

默认安全，不会运行 `state`。

| 变量 | 默认值 | 说明 |
| --- | --- | --- |
| `RUN_SPLIT_BUILD` | `1` | 是否生成 split |
| `RUN_SPLIT_VALIDATE` | `1` | 是否校验 split |
| `RUN_PREPROCESS` | `0` | 是否运行 `state tx preprocess_train` |
| `RUN_TRAIN` | `0` | 是否运行 `state tx train` |
| `RUN_PREDICT` | `0` | 是否运行 `state tx predict` |

## 4. 一个推荐写法

### 4.1 Replogle few-shot

```bash
PROJECT_ROOT="/data/zyfeng/State"
MODEL="state"
DATASET="replogle"
PROTOCOL="fewshot"
SEED="42"

RAW_ADATA_PATH="/data_fast/jony/AIVC/datasets/Replogle_Nadig/replogle.h5ad"
METADATA_PATH="${RAW_ADATA_PATH}"
STATE_DATASET_DIR="/data/zyfeng/State/replogle/data/processed_data"

CONTEXT_COL="cell_line"
PERT_COL="gene"
CONTROL_PERT="non-targeting"
BATCH_COL="gem_group"

TARGET_CONTEXT="k562"
ALPHA="0.3"
VAL_FRAC="0.1"

RUN_SPLIT_BUILD="1"
RUN_SPLIT_VALIDATE="1"
RUN_PREPROCESS="0"
RUN_TRAIN="0"
RUN_PREDICT="0"
```

### 4.2 Replogle zeroshot

```bash
PROJECT_ROOT="/data/zyfeng/State"
MODEL="state"
DATASET="replogle"
PROTOCOL="zeroshot"
SEED="42"

RAW_ADATA_PATH="/data_fast/jony/AIVC/datasets/Replogle_Nadig/replogle.h5ad"
METADATA_PATH="${RAW_ADATA_PATH}"
STATE_DATASET_DIR="/data/zyfeng/State/replogle/data/processed_data"

CONTEXT_COL="cell_line"
PERT_COL="gene"
CONTROL_PERT="non-targeting"
BATCH_COL="gem_group"

TARGET_CONTEXT="k562"

RUN_SPLIT_BUILD="1"
RUN_SPLIT_VALIDATE="1"
RUN_PREPROCESS="0"
RUN_TRAIN="0"
RUN_PREDICT="0"
```

## 5. 结果目录规范

这个脚本仍然使用固定目录规范：

```text
/data/zyfeng/State/results/<model>/<dataset>/<protocol>/<context>/alpha_<x>/seed_<y>/
```

以及：

```text
/data/zyfeng/State/splits/<dataset>/<protocol>/<context>/alpha_<x>/seed_<y>/
```

每个 run 都会写：

`run_metadata.json`

其中至少包含：

1. `model`
2. `dataset`
3. `protocol`
4. `alpha`
5. `seed`
6. `manifest_path`

## 6. 当前与 State 的兼容情况

可以直接生成 `State TOML` 并进入训练框架的协议：

1. `fewshot`
2. `zeroshot`

目前只支持 split/validation/metadata 固定，还不能直接无缝进入 `State` 训练接口的协议：

1. `in_distribution`
2. `perturb_holdout`
