# Parse-PBMC Cell-Eval+ 额外指标 sanity check

检查时间：2026-08-14

## 覆盖范围

已检查以下模型和任务：

- ST_HVG: donor, celltype
- CellFlow: donor, celltype
- perturbation_mean_baseline: donor, celltype
- context_mean_baseline: donor, celltype

每个 model x task 均包含：

- delta/global effect metrics
- distribution metrics
- DE recovery metrics

## 完成情况

| task | 预期非 control groups | 说明 |
|---|---:|---|
| donor | 270 | 全部 ok |
| celltype | 360 in distribution table, 359 ok | `pDC|IL-32-beta` 只有 8 cells，被 distribution 标记为 `skipped_low_cells`；delta 输出 359 个有效 groups。 |

## 范围检查结论

未发现会导致整批结果无效的数值越界：

- correlation / cosine / recovery / sign-match / nn-mixing 等 [-1, 1] 或 [0, 1] 类指标没有越界。
- energy distance / MMD / sliced Wasserstein 没有负值。
- 没有出现大于 `1e6` 的异常爆炸数值。
- DE recovery 中 `recovery_at_N_real`、`signed_recovery_at_N_real`、`spearman_lfc_all`、`cosine_logfc_all` 范围合理。

## 需要解释的 NaN

| 指标 | 出现位置 | 判断 |
|---|---|---|
| `sign_match_real_threshold` | delta metrics 中全 NaN | 预期内。当前运行没有设置正的 `--sign-real-threshold`，threshold-specific sign match 被禁用。 |
| `directionality_among_recovered_at_50` | context_mean_baseline 中较多 NaN | 预期内。top50 交集为空时方向一致性没有定义；尤其 context mean baseline 恢复能力弱，所以 NaN 多。 |
| `covariance_corr_pca` | context_mean_baseline donor/celltype 全 NaN | 预期内但需要报告说明。context mean baseline 的预测分布在每个 group 内高度塌缩/近似零协方差，协方差向量标准差为 0，相关系数数学上未定义。不是脚本崩溃。 |

## Frozen PCA / common gene space

检查日志确认：

- donor 使用 `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/donor/eval_pca.joblib`
- celltype 使用 `/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/eval_pca.joblib`
- 所有结果使用同一 common 2000 HVG gene list hash: `4a1ef511791bb2cc`
- ST_HVG 的 `var_names=0..1999` 已通过 positional fallback 映射到 gene-list 顺序。
- DE recovery 中 ST_HVG 的 `feature=0..1999` 已通过 `feature_index_to_gene_list_position` 映射。

## 旧错误日志

仍能 grep 到两个旧错误日志：

- `ST_HVG/donor/cell_eval_plus_run.20260813_111509.log`
- `ST_HVG/celltype/cell_eval_plus_run.20260813_111550.log`

这两个是修复 gene-list positional fallback 前的失败日志。后续 `20260813_132846` 和 `20260813_132851` 已成功完成，当前有效结果不受影响。

## 指标均值摘要

| model | task | pearson_delta | spearman_delta | delta_cosine | log2_norm_ratio | sign_topK | energy_pca | mmd_pca | cov_corr | nn_mix | recovery_N_real | signed_recovery_N_real | spearman_lfc | cosine_lfc |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ST_HVG | donor | 0.2810 | 0.2017 | 0.2811 | 0.3306 | 0.6881 | 0.4743 | 0.0186 | 0.8584 | 0.3324 | 0.4744 | 0.2980 | 0.1703 | 0.1046 |
| ST_HVG | celltype | 0.1963 | 0.1641 | 0.2041 | 0.9207 | 0.6705 | 1.4899 | 0.0483 | 0.6689 | 0.2344 | 0.3072 | 0.1875 | 0.0941 | 0.0637 |
| CellFlow | donor | 0.0741 | 0.0539 | 0.0713 | 0.8664 | 0.5609 | 0.4498 | 0.0184 | 0.6654 | 0.2760 | 0.4653 | 0.2628 | 0.0870 | 0.1245 |
| CellFlow | celltype | 0.1203 | 0.0772 | 0.1193 | 2.7040 | 0.5816 | 4.3590 | 0.2015 | 0.5931 | 0.0476 | 0.3548 | 0.2164 | 0.1109 | 0.1386 |
| perturbation_mean_baseline | donor | 0.1005 | 0.0757 | 0.1016 | 2.4522 | 0.5606 | 3.5635 | 0.1678 | 0.2218 | 0.2411 | 0.3727 | 0.2195 | 0.0892 | 0.1041 |
| perturbation_mean_baseline | celltype | 0.1155 | 0.0860 | 0.1170 | 0.8772 | 0.5596 | 0.5823 | 0.0254 | 0.7842 | 0.3736 | 0.3711 | 0.2319 | 0.1078 | 0.1396 |
| context_mean_baseline | donor | -0.0058 | -0.0189 | -0.0059 | -2.4095 | 0.4965 | 5.6851 | 0.0957 | NaN | 0.0228 | 0.3404 | 0.1697 | -0.0014 | -0.0003 |
| context_mean_baseline | celltype | -0.0095 | -0.0106 | -0.0093 | -5.9315 | 0.4853 | 3.3155 | 0.0236 | NaN | 0.2043 | 0.2496 | 0.1243 | 0.0009 | 0.0024 |

## 判断

当前额外指标结果整体范围合理，未发现明显错误计算导致的异常结果。需要在后续总结中注明：

- `context_mean_baseline` 的 `covariance_corr_pca=NaN` 是分布塌缩导致的未定义值，不应当简单当作 0 或忽略。
- `relative_gain_vs_control` 可以为负，表示模型距离 real 比 no-change/control 更远；大幅负值不是越界。
- celltype 任务中 `pDC|IL-32-beta` 细胞数过低，distribution 指标跳过合理。
- ST_HVG 的 gene 名称缺失问题已经通过 column-index 映射修复；后续如果重跑或换数据，需要保留同一 gene-list 顺序。
