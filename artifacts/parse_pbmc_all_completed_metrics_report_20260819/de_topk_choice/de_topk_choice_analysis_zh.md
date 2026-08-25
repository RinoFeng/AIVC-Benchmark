# Parse-PBMC DE Top-K 选择分析



口径：主分析使用 common 2000HVG、standard full-prediction 的真实 DE 数分布；Stack matched-sampled 因采样口径不同，只在 CSV 中保留补充，不进入主推荐。



## N_real 分布统计

| source_scope            | task     | metric     | n_conditions | mean  | sd    | min    | q10    | q25   | median | q75   | q90    | q95    | max    | frac_Nreal_le_50 | frac_Nreal_ge_50 | frac_Nreal_le_100 | frac_Nreal_ge_100 | frac_Nreal_le_200 | frac_Nreal_ge_200 | frac_Nreal_le_500 | frac_Nreal_ge_500 |
| ----------------------- | -------- | ---------- | ------------ | ----- | ----- | ------ | ------ | ----- | ------ | ----- | ------ | ------ | ------ | ---------------- | ---------------- | ----------------- | ----------------- | ----------------- | ----------------- | ----------------- | ----------------- |
| common_hvg2000_standard | celltype | n_real_sig | 360.0        | 522.2 | 406.9 | 1.000  | 26.800 | 150.8 | 497.0  | 813.8 | 1126.1 | 1264.6 | 1583.0 | 0.131            | 0.869            | 0.206             | 0.797             | 0.322             | 0.678             | 0.506             | 0.494             |
| common_hvg2000_standard | donor    | n_real_sig | 270.0        | 711.8 | 367.2 | 85.000 | 246.5  | 417.5 | 658.0  | 970.5 | 1247.5 | 1366.8 | 1620.0 | 0.000            | 1.000            | 0.011             | 0.989             | 0.067             | 0.933             | 0.322             | 0.685             |



## Top-K 推荐

| task     | median_Nreal | q25_Nreal | q75_Nreal | frac_Nreal_le_100 | frac_Nreal_ge_200 | recommendation                                              |
| -------- | ------------ | --------- | --------- | ----------------- | ----------------- | ----------------------------------------------------------- |
| celltype | 497.0        | 150.8     | 813.8     | 0.206             | 0.678             | Top100 as strict-core main; add Top500/N_real in supplement |
| donor    | 658.0        | 417.5     | 970.5     | 0.011             | 0.933             | Top100 as strict-core main; add Top500/N_real in supplement |



## 图

![real_de_count_distribution_ecdf_common_hvg2000](real_de_count_distribution_ecdf_common_hvg2000.png)



![topk_metric_curves_donor_common_hvg2000](topk_metric_curves_donor_common_hvg2000.png)

![topk_metric_curves_celltype_common_hvg2000](topk_metric_curves_celltype_common_hvg2000.png)



## 解读

- `Top100` 的意义是严格 core DEG recovery：只看最强的一小段真实响应，避免 weak/noisy DEG 影响。

- 如果大部分 `N_real` 明显大于 100，`Top100` 不代表完整 DEG 恢复，而是 high-effect core 恢复。

- `Top200` 是中间敏感性分析；在当前 Parse-PBMC common 2000HVG 结果里，`N_real` 中位数更接近 500 而不是 200。

- `Top500` 更适合作为 broad DEG recovery 的固定 K 补充，尤其 celltype 的 `N_real` 中位数约 500；但它会引入更多弱效应/噪声 gene，且在小 `N_real` condition 中会超出真实显著 DE 规模。

- `recovery_at_N_real` 适合作为自适应补充，因为它随真实 DE 数变化；但不同 condition 难度和噪声也会被带入。

- 建议主表保留 `signed_recovery_at_100` 或 `overlap_at_100`，同时报告 `recovery_at_N_real`；supplementary 放 Top50/Top200/Top500 曲线。若后续需要 broad signed recovery，建议补充实现 `signed_recovery_at_500`。
