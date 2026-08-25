# 脚本手册

本页按 benchmark 阶段列出核心脚本。历史 workflow 包含原始服务器绝对路径，执行前必须
先检查路径和环境变量。单个 Python 程序的完整参数以 `--help` 为准。

所有 Python/Shell 文件的自动索引见 [`code_catalog.md`](code_catalog.md)。该索引用于回答
“仓库里有哪些脚本、从哪里调用”；本页负责核心 benchmark 脚本的人工说明与可靠示例。

## 1. 数据切分与检查

### `build_split_manifest.py`

用途：根据 context 和 perturbation 覆盖生成可审计 split manifest。

```bash
python code/state/build_split_manifest.py \
  --dataset-name parse_pbmc \
  --adata-path /path/processed.h5ad \
  --output-dir /path/splits/donor \
  --context-col donor \
  --pert-col cytokine \
  --control-pert PBS \
  --seed 42
```

执行前用 `--help` 核对当前版本所需的 train/validation/test 参数。

### `validate_split_manifest.py`

用途：检查 manifest 与 AnnData 的 context、perturbation、control 和 cell count 是否一致。

```bash
python code/state/validate_split_manifest.py \
  --manifest-path /path/split_manifest.json \
  --adata-path /path/processed.h5ad \
  --output-dir /path/split_validation
```

### 排序和拆分工具

| 脚本 | 使用场景 |
|---|---|
| `sort_h5ad_by_obs_columns.py` | 为 consecutive loading 按 obs 列排序 |
| `validate_h5ad_group_contiguity.py` | 验证每个 group 是否连续 |
| `split_h5ad_by_obs_column_for_cell_eval.py` | 按 donor/cell type 拆分 pair |
| `split_dense_h5ad_by_categorical_obs_stream.py` | 大型 dense H5AD 流式拆分 |
| `split_sparse_h5ad_by_categorical_obs.py` | sparse H5AD 拆分 |
| `inspect_h5ad_h5py_light.py` | 不全量载入，快速查看 HDF5 结构 |

对于数百 GB H5AD，先用轻量检查确认 `X` 编码、chunk 和 compression，再决定流式还是
高内存读取。不要假设文件体积相近就有相近内存占用。

## 2. Gene-space 对齐

### `extract_h5ad_to_gene_list_clean.py`

用途：将 pred/real pair 对齐到给定 gene list，并保留一致的 obs/var 元数据。

```bash
python code/state/extract_h5ad_to_gene_list_clean.py \
  --adata-pred /path/adata_pred.h5ad \
  --adata-real /path/adata_real.h5ad \
  --outdir /path/common_hvg2000_pair \
  --gene-list /path/common_hvg2000.txt \
  --var-gene-list /path/full_var_gene_order.txt \
  --compression lzf
```

`--var-gene-list` 仅在 `var_names` 是 numeric column index 时需要。

### 其他提取脚本

| 脚本 | 说明 |
|---|---|
| `extract_single_h5ad_to_gene_list_clean.py` | 单个 H5AD 提取 |
| `extract_h5ad_to_gene_list_stream_rows.py` | 按行流式提取，低内存但受 I/O 限制 |
| `subset_st_se_adatas_to_hvg2000.py` | ST+SE full-protein pair 转 common HVG |
| `extract_h5ad_to_se_protein_gene_space_fast.py` | 提取 SE protein gene space |

## 3. Baseline

### `compute_state_official_mean_baselines.py`

用途：生成 context mean 与 perturbation mean 的单细胞预测 pair。

```bash
python code/state/compute_state_official_mean_baselines.py --help
```

批量入口：

```text
workflows/state_parse_pbmc/baselines_st_hvg/run_all_baselines_sequential.sh
workflows/state_parse_pbmc/baselines_st_hvg/run_one_baseline_cell_eval.sh
```

## 4. Cell-Eval+

### `compute_cell_eval_plus_delta_metrics.py`

输入：pred/real H5AD。输出每个 group 的 delta 指标、summary JSON 和 group counts。

```bash
python code/state/compute_cell_eval_plus_delta_metrics.py \
  --adata-pred /path/adata_pred.h5ad \
  --adata-real /path/adata_real.h5ad \
  --outdir /path/delta \
  --pert-col cytokine \
  --control-pert PBS \
  --group-cols donor,cytokine \
  --control-group-cols donor \
  --gene-list /path/common_hvg2000.txt \
  --sign-top-k 100 \
  --seed 42
```

### `compute_cell_eval_plus_distribution_metrics.py`

输入：pred/real H5AD 和 frozen PCA。输出 PCA 空间中的 distribution metrics。

```bash
python code/state/compute_cell_eval_plus_distribution_metrics.py \
  --adata-pred /path/adata_pred.h5ad \
  --adata-real /path/adata_real.h5ad \
  --outdir /path/distribution \
  --group-cols donor,cytokine \
  --control-group-cols donor \
  --gene-list /path/common_hvg2000.txt \
  --pca-model-in /path/donor/eval_pca.joblib \
  --mmd-gamma 0.0035575852582500666 \
  --max-cells-per-group 1000 \
  --mmd-subsample 1000 \
  --n-sliced-projections 128 \
  --seed 42
```

不传 `--pca-model-in` 会在当前输入上拟合 PCA，不适合正式跨模型比较。

### `compute_cell_eval_plus_de_recovery_metrics.py`

输入：Cell-Eval 已生成的 pred/real DE CSV，不重复跑 DE。

```bash
python code/state/compute_cell_eval_plus_de_recovery_metrics.py \
  --pred-de /path/pred_de.csv \
  --real-de /path/real_de.csv \
  --outdir /path/de_recovery \
  --fdr-threshold 0.05 \
  --min-abs-logfc 0.0 \
  --top-ks 50,100,200,500 \
  --gene-list /path/common_hvg2000.txt
```

### `run_cell_eval_plus_all_for_pair.sh`

通用串行 wrapper。使用环境变量而不是位置参数，完整默认值写在脚本头部。

```bash
ADATA_PRED=/path/adata_pred.h5ad \
ADATA_REAL=/path/adata_real.h5ad \
OUTDIR=/path/cell_eval_plus \
PERT_COL=cytokine \
CONTROL_PERT=PBS \
GROUP_COLS=cytokine \
GENE_LIST=/path/common_hvg2000.txt \
PCA_MODEL_IN=/path/eval_pca.joblib \
MMD_GAMMA=0.0035575852582500666 \
RUN_DE_RECOVERY=0 \
bash code/state/run_cell_eval_plus_all_for_pair.sh
```

主要性能开关：

| 变量 | 默认 | 影响 |
|---|---:|---|
| `PRELOAD_X_IN_MEMORY` | 0 | 大内存机器上减少重复 HDF5 I/O |
| `MAX_CELLS_PER_GROUP_DELTA` | 0 | 0 表示 delta 使用全量细胞 |
| `MAX_CELLS_PER_GROUP_DIST` | 1000 | distribution 每组采样上限 |
| `MMD_SUBSAMPLE` | 1000 | MMD 二次复杂度的主要速度旋钮 |
| `N_SLICED_PROJECTIONS` | 128 | sliced Wasserstein 精度/速度权衡 |

## 5. Frozen PCA

### `fit_frozen_eval_pca_from_h5ad.py`

```bash
python code/state/fit_frozen_eval_pca_from_h5ad.py \
  --h5ad /path/reference_processed.h5ad \
  --outdir /path/frozen_pca/donor \
  --task donor \
  --gene-list /path/common_hvg2000.txt \
  --train-contexts Donor2,Donor5,Donor7,Donor8,Donor9,Donor10,Donor11,Donor12 \
  --val-contexts Donor1 \
  --test-contexts Donor3,Donor4,Donor6 \
  --reference-policy train_all_plus_target_controls \
  --n-pcs 50 \
  --max-fit-cells 50000 \
  --mmd-max-cells 5000 \
  --seed 42
```

## 6. Stack 匹配

### `sample_stack_h5ad_pair_matched_stratified.py`

用途：按真实 response 细胞组成匹配 Stack pred/real pair。

```bash
python code/state/sample_stack_h5ad_pair_matched_stratified.py \
  --adata-pred /path/stack_pred.h5ad \
  --adata-real /path/stack_real.h5ad \
  --out-root /path/stack_matched \
  --context-col donor \
  --strata-cols donor,cell_type,cytokine \
  --sampling-mode real_stratified \
  --max-cells-per-stratum 0 \
  --max-control-cells-per-stratum 0 \
  --min-cells-per-stratum 10 \
  --seed 42
```

`0` 表示不设置 cap，但仍受每个 stratum 可用 pred 数限制。输出 manifest 应检查每层
`n_pred_selected == n_real_selected`。

## 7. 汇总、绘图与报告

| 脚本 | 产物 |
|---|---|
| `summarize_parse_pbmc_all_completed_metrics_20260819.py` | common/native 主表和 layer score |
| `analyze_parse_pbmc_de_topk_choice_20260819.py` | real DE 分布与 Top-K 选择 |
| `analyze_parse_pbmc_cytokine_predictability_20260820.py` | cytokine 可预测性与影响因素 |
| `generate_parse_pbmc_final_evaluation_report_20260819.py` | 最终 MD/PDF 报告 |
| `generate_aivc_ziyao_reuse_report_figures_20260819.py` | 复用报告图片的汇报 PPT |

这些阶段性汇总脚本包含原服务器默认路径，主要用于审计当时结果。迁移后应先查看文件顶部的
输入根目录，不应直接无参数执行。

## 8. Workflow 索引

- State：[`workflows/state_parse_pbmc`](../workflows/state_parse_pbmc)
- CellFlow：[`workflows/cellflow_parse_pbmc`](../workflows/cellflow_parse_pbmc)
- Extra metrics：[`workflows/extra_metrics`](../workflows/extra_metrics)
- 历史 pipeline 说明：[`code/state/Pipeline_usage.md`](../code/state/Pipeline_usage.md)
