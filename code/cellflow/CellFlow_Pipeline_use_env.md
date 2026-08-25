# CellFlow Pipeline Use Env

这套文件的目标不是替代 `CellFlow` notebook 本身，而是把你当前已经跑通的流程整理成一套**可复用、可配置、目录规范固定**的驱动方式。

## 文件

- [CellFlow_Pipeline_use_env.sh](/data/zyfeng/CellFlow/Script/CellFlow_Pipeline_use_env.sh)
- [prepare_cellflow_notebook.py](/data/zyfeng/CellFlow/Script/prepare_cellflow_notebook.py)
- [cellflow_pipeline_env_template.env](/data/zyfeng/CellFlow/Script/cellflow_pipeline_env_template.env)
- [run_parse_pbmc_cellflow_cell_eval.sh](/data/zyfeng/CellFlow/Script/run_parse_pbmc_cellflow_cell_eval.sh)

## 设计思路

当前 `CellFlow` 的稳定流程仍然是 notebook 驱动：

1. 使用与 `State` 一致的 split manifest
2. 复用 `State` 选出的 HVG 与中间缓存
3. 在 notebook 里完成：
   - 数据恢复
   - one-hot embedding 重建
   - PCA / project
   - `prepare_data`
   - `prepare_validation_data`
   - `prepare_model`
   - `train`
   - `predict`
   - 导出 `adata_pred.h5ad` / `adata_real.h5ad`
4. 训练完成后，独立调用 `cell-eval`

因此这个 pipeline 的职责是：

- 统一路径、命名和结果目录
- 按 env 文件生成一份**run-specific notebook**
- 写 `run_metadata.json`
- 在输出存在后自动跑 `cell-eval`

## 结果目录规范

建议使用：

```text
results/cellflow/<dataset>/<protocol>/<context>/alpha_<x>/seed_<y>/<run_name>/
```

例如：

```text
/data/zyfeng/State/results/cellflow/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/full_run/
```

其中至少应包含：

- `run_metadata.json`
- `adata_pred.h5ad`
- `adata_real.h5ad`
- `cell_eval_minimal/`
- `cell_eval_de/`
- 生成后的 notebook

## 最常用用法

### 1. 准备一份本次运行专用 notebook

先复制模板 env：

```bash
cp /data/zyfeng/CellFlow/Script/cellflow_pipeline_env_template.env \
   /data/zyfeng/CellFlow/Script/env_parse_pbmc_full.env
```

按需修改里面的：

- `DATASET`
- `PROTOCOL`
- `TARGET_CONTEXT`
- `ALPHA`
- `SEED`
- `MANIFEST_PATH`
- `RUN_DIR`
- `CUDA_VISIBLE_DEVICES_CFG`

然后执行：

```bash
bash /data/zyfeng/CellFlow/Script/CellFlow_Pipeline_use_env.sh \
  /data/zyfeng/CellFlow/Script/env_parse_pbmc_full.env
```

这一步会：

1. 检查关键输入路径
2. 生成一份 run-specific notebook
3. 写 `run_metadata.json`

### 2. 打开生成后的 notebook 做训练与预测

脚本执行完成后，会提示 notebook 路径。你在 Jupyter 里打开它并执行。

### 3. 训练和预测完成后跑 cell-eval

如果 `adata_pred.h5ad` 和 `adata_real.h5ad` 已经存在，可以直接：

```bash
RUN_DIR=/data/zyfeng/State/results/cellflow/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/full_run \
bash /data/zyfeng/CellFlow/Script/run_parse_pbmc_cellflow_cell_eval.sh
```

或者在 env 文件里把：

```bash
RUN_CELL_EVAL="1"
```

然后再次执行：

```bash
bash /data/zyfeng/CellFlow/Script/CellFlow_Pipeline_use_env.sh \
  /data/zyfeng/CellFlow/Script/env_parse_pbmc_full.env
```

## `run_parse_pbmc_cellflow_cell_eval.sh`

这个脚本默认假设：

- `adata_pred.h5ad`
- `adata_real.h5ad`

位于：

```text
${RUN_DIR}/adata_pred.h5ad
${RUN_DIR}/adata_real.h5ad
```

默认参数：

- `STATE_ENV=state_env`
- `CELL_EVAL_BIN=cell-eval`
- `PERT_COL=cytokine`
- `CONTROL_PERT=PBS`
- `PROFILES="minimal de"`

示例：

```bash
RUN_DIR=/data/zyfeng/State/results/cellflow/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/full_run \
STATE_ENV=state_env \
CELL_EVAL_BIN=cell-eval \
bash /data/zyfeng/CellFlow/Script/run_parse_pbmc_cellflow_cell_eval.sh
```

## 适配其他数据集

这套 pipeline 可以直接复用到 `Parse_PBMC` 以外的数据集，但有几个前提：

1. 你已经有与 `State` 对齐的 manifest
2. 你已经确定：
   - `pert_col`
   - `control_pert`
   - `target_context`
3. 你有一份对应的 notebook 模板，或者当前模板足够接近

对新数据集，建议至少修改：

- `RAW_ADATA_PATH`
- `STATE_PROCESSED_PATH`
- `MANIFEST_PATH`
- `TARGET_CONTEXT`
- `RUN_DIR`

如果数据结构与 `Parse_PBMC` 差异较大，例如：

- context 不是 `cell_type`
- perturbation 不是 `cytokine`
- control 不是 `PBS`

则更建议先复制一份 notebook 模板再适配。

## 备注

这套脚本当前更像是：

- notebook 生成器
- 路径规范器
- 评测后处理器

而不是完全无交互的一键训练器。

原因是：你当前 `CellFlow` 工作流里，最容易出问题的部分仍然是 notebook 中的数据恢复、validation support 过滤、predict 逻辑和导出细节。先把这些步骤保留在 notebook 内可视化执行，整体更稳。
