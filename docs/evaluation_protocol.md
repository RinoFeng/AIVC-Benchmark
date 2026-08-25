# 统一评估协议

## 1. Gene Space

跨模型主比较固定使用 `common_hvg2000`：

```text
gene list -> 对齐 pred/real/control -> delta -> DE recovery -> distribution
```

固定信息：

- gene 数：2000
- hash：`4a1ef511791bb2cc`
- 映射：先把模型输出中的 `column_index` 恢复为 gene symbol，再按 gene list 排序
- 映射表：
  [`hvg2000_column_gene_map.tsv`](../artifacts/metrics_framework/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv)

`column_index` 是训练数据列顺序的稳定编号，不是每次随机生成。若缺少与原始 var 顺序的
映射，不能安全进行 gene-symbol 或 frozen-PCA 评估。

Native-space 结果必须同时记录 `evaluation_gene_space`、`n_eval_genes` 与
`gene_list_hash`，且只能作为补充。

## 2. Grouping 与 Control

| 任务 | group columns | control group columns |
|---|---|---|
| donor combined | `donor,cytokine` | `donor` |
| celltype combined | `cell_type,cytokine` | `cell_type` |
| 单 context pair | `cytokine` | 空 |

每个 response 必须减去同 held-out context 的 PBS control。跨 donor 或跨 cell type pooled
control 会引入 context composition 偏差。

## 3. Cell-Eval

最终结果使用 `--profile full`。Cell-Eval 提供：

- 扰动识别：`discrimination_score_l1/l2/cosine`
- 全局效应：`pearson_delta`、`mse/mae`、`mse_delta/mae_delta`
- DEG：overlap/precision、directionality、PR-AUC、ROC-AUC
- 其他原生项：`pearson_edistance`、`clustering_agreement`

训练期间出现的 `minimal` 仅用于快速监控，不能替代最终 full evaluation。

## 4. 扩展指标

### Global effect

- `spearman_delta`：gene response 排序一致性
- `delta_cosine_similarity`：整体 response 向量方向
- `log2_delta_norm_ratio`：响应强度是否被低估或高估，0 最好
- `delta_slope/intercept/R2`：线性缩放、系统偏移和解释度
- `sign_match_real_topK`：真实强响应基因上的方向一致性

### DEG recovery

- `signed_recovery_at_K`：同时要求 top-K overlap 与方向正确
- `recovery_at_N_real`：按真实显著 DE 数自适应 K
- `cosine_logfc_all` / `spearman_lfc_all`：全 gene logFC 向量一致性

固定 `Top100` 保留为跨 condition 主指标；`Top500` 与 `N_real` 用作补充。真实 DE 数中位数
接近 500 并不意味着 Top500 自动更优：Top100 更关注高置信核心机制，Top500 更覆盖广泛响应，
两者回答不同问题。

### Distribution

- `energy_distance_pca`
- `mmd_rbf_pca`
- `sliced_wasserstein_pca`
- `covariance_corr_pca`
- `nn_mixing_fraction`
- PC variance metrics
- relative gain vs control

当前 `cluster_abundance_l1/js` 使用 group 内 KMeans，未冻结 cluster，只作为诊断。

## 5. Frozen Evaluation PCA

PCA 从任务 reference cells 拟合，而不是从某个模型的 `adata_pred` 拟合：

```text
train-visible real cells + target-context real PBS controls
-> common 2000 HVG
-> sample at most 50,000 cells
-> fit 50-PC PCA
-> freeze PCA and MMD gamma
```

| task | reference cells | target controls | MMD gamma | explained variance sum |
|---|---:|---:|---:|---:|
| donor | 6,425,549 | 629,701 | 0.0035575853 | 0.45722845 |
| celltype | 5,574,034 | 629,701 | 0.0038549219 | 0.42593619 |

所有模型通过 `--pca-model-in` 使用同一模板。二进制 `joblib` 未提交 Git，可使用
[`fit_frozen_eval_pca_from_h5ad.py`](../code/state/fit_frozen_eval_pca_from_h5ad.py) 重建。

## 6. Sampling

Distribution 默认每个 group 最多 1000 个细胞，MMD pairwise 计算最多 1000 个细胞；
delta 默认使用全量 group mean。采样必须固定 seed，并在结果中记录 cap。

Stack 是例外：prompt/query 生成导致 pred 与 real 细胞数不相等。正式比较前按真实
`context × secondary_context × cytokine` 分层匹配；不能直接拿未匹配结果解释显著性 DE。

## 7. Aggregation

```text
context × cytokine
-> cytokine macro
-> held-out context macro
-> task macro + bootstrap CI
```

主表不按细胞数加权，因为目标是 held-out context 泛化，而不是随机测试细胞的平均误差。
至少同时报告 macro mean、median、worst context、bootstrap 95% CI 和 paired difference。

## 8. DE 统计限制

Cell-Eval 的 full DE 使用实际 pred/real/control cell counts。FDR、PR-AUC、ROC-AUC 和显著
DE 数会受到细胞数和 gene universe 影响。因此：

- 主解释优先 effect-size ranking 和 signed recovery；
- 显著性指标作为辅助；
- 严格 benchmark 应增加 equal-cell repeated subsampling DE；
- `de_nsig_counts_pred` 接近 gene-space 上限不等于 overlap 为 100%，因为 overlap 仍比较
  pred 与 real 的 top-ranked/significant gene 集合及其排序。

机器可读协议见 [`configs/evaluation`](../configs/evaluation)。
