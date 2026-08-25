# Parse-PBMC frozen evaluation PCA templates

生成时间：2026-08-13

脚本：

```text
/data/zyfeng/State/Script/fit_frozen_eval_pca_from_h5ad.py
/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/fit_parse_pbmc_frozen_pca_templates.sh
```

输入数据：

```text
/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad
```

reference policy：

```text
train_all_plus_target_controls
```

含义：

```text
train context: 使用全部 cells
val/test context: 只使用 PBS/control cells
```

这样 PCA 模板不使用模型预测，也不使用 held-out context 的 treated cells。

## Donor task template

| 项目 | 值 |
|---|---|
| 路径 | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor` |
| PCA | `eval_pca.joblib` |
| MMD gamma | `0.0035575852582500666` |
| n_eval_genes | `2000` |
| gene_list_hash | `4a1ef511791bb2cc` |
| n_reference_cells_total | `6425549` |
| n_fit_cells | `50000` |
| n_pcs | `50` |
| explained_variance_ratio_sum | `0.4572` |

## Celltype task template

| 项目 | 值 |
|---|---|
| 路径 | `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype` |
| PCA | `eval_pca.joblib` |
| MMD gamma | `0.003854921888775256` |
| n_eval_genes | `2000` |
| gene_list_hash | `4a1ef511791bb2cc` |
| n_reference_cells_total | `5574034` |
| n_fit_cells | `50000` |
| n_pcs | `50` |
| explained_variance_ratio_sum | `0.4259` |

## 后续使用

推荐使用 wrapper 自动接入模板。

Donor task，拆分后的单 donor adata：

```bash
ADATA_PRED=/path/to/adata_pred.h5ad \
ADATA_REAL=/path/to/adata_real.h5ad \
OUTDIR=/path/to/out_cell_eval_plus \
PERT_COL=cytokine \
CONTROL_PERT=PBS \
PARSE_PBMC_TEMPLATE_TASK=donor \
PARSE_PBMC_ADATA_LAYOUT=split \
RUN_DE_RECOVERY=0 \
nohup bash /data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh \
  > /path/to/out_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Celltype task，full combined adata：

```bash
ADATA_PRED=/path/to/full_adata_pred.h5ad \
ADATA_REAL=/path/to/full_adata_real.h5ad \
OUTDIR=/path/to/out_cell_eval_plus \
PERT_COL=cytokine \
CONTROL_PERT=PBS \
PARSE_PBMC_TEMPLATE_TASK=celltype \
PARSE_PBMC_ADATA_LAYOUT=full \
RUN_DE_RECOVERY=0 \
nohup bash /data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh \
  > /path/to/out_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

如果需要手工传参，使用以下路径。

Donor task distribution metrics：

```bash
PCA_MODEL_IN=/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/eval_pca.joblib
MMD_GAMMA=0.0035575852582500666
GENE_LIST=/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/pca_eval_genes.txt
```

Celltype task distribution metrics：

```bash
PCA_MODEL_IN=/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/eval_pca.joblib
MMD_GAMMA=0.003854921888775256
GENE_LIST=/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/pca_eval_genes.txt
```

对应 context 统计：

```text
donor/pca_reference_context_summary.csv
celltype/pca_reference_context_summary.csv
```
