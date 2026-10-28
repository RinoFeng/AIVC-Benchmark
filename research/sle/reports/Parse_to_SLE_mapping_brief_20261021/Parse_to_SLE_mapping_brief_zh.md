# Parse→SLE 反向 mapping 简报

更新：2026-10-21。两种方法均已完成。本报告只总结整合诊断，**本轮没有新增 State 训练或 cytokine 预测**。

## 1. 为什么反过来做

以前主要尝试将 SLE 映射到 Parse。此次将 **SLE Healthy 作为目标参考，让 Parse PBS 向它适配**，检查反过来选择参考域能否缓解两套数据的差异。这里比较的是健康/对照细胞，不是疾病状态，也没有用 Managed 或 Flare 调整参数。

| 项目 | SE Diagonal | scANVI/scArches |
|---|---|---|
| 做法 | 冻结已有 SE 编码器，在 2048 维生物隐空间按细胞类型平移、缩放 Parse | 新训练 SLE Healthy-only reference，再加入 Parse query batch 进行受约束适配 |
| 拟合数据 | Parse 8 个训练 donor 的 PBS 与 C2 Healthy；复用全量可用细胞、donor 等权估计的参数 | C2 Healthy：22 donors、69,750 细胞；Parse PBS：8 donors、343,935 细胞 |
| 基因/隐空间 | 仅 SE 的 2048 生物维度，不使用附加数据集维度 | 17,517 个共同基因的原始计数；128 维 latent |
| 类型覆盖 | 14 个可兼容细胞类型 | 同样的 14 个类型 |
| 展示及 QC | 两种方法使用相同的 14,974 个细胞：Parse Donor3/4/6 与 C4 Healthy；每类型两域等量、每域最多 600 个，donor 轮询抽样 | 同左 |

**拟合细胞数与绘图细胞数不是一回事。** 14,974 个细胞只用于配对展示和 QC；稀少类型不足 600 个时保留实际可用数，没有复制补齐。C4 和 Parse Donor3/4/6 均未参与本轮拟合，但 C4 已在历史分析中查看，因此属于拟合独立的诊断复用，不是全新未触及的验证集。

## 2. SE Diagonal：位置有所靠近，但没有真正混合

![SE 空间的未适配、正向和反向适配](figures/SE_mapping_directions.png)

**读图：** 在同一细胞类型内，观察 Parse 与 SLE 两种来源是否从分离变为交错。三个面板使用相同细胞和共享的可视化 PCA，但每个面板独立拟合 UMAP，不能比较面板之间的轴坐标或点的位置。

处理公式按每个细胞类型单独计算：

```text
s = clip(sd_SLE / sd_Parse, 0.5, 2)
z_after = z + 0.25 × [(mean_SLE − mean_Parse) + (z − mean_Parse) × (s − 1)]
```

这是保守的均值/逐维尺度适配，实际缩放范围为 0.875–1.25。反向参数由交换两域统计量重新计算，不是已有正向 shrinkage 映射的严格逆函数。

| SE 分支 | 同类型中心距离 | 同类型异域邻居比例 | donor-held-out 来源 AUROC |
|---|---:|---:|---:|
| 未适配 | 0.6932 | 0.0048% | 1.000 |
| SLE→Parse，作为方向参照 | 0.5534 | 0.2094% | 1.000 |
| **Parse→SLE** | **0.5554** | **0.2326%** | **1.000** |

反向映射使中心距离缩短约 **19.9%**，但混合比例仍远低于等量随机混合参考的约 50%。不能把“中心距离缩短”理解为已经去除了批次效应。

### 固定 SLE 参考坐标的补充展示

![固定 SLE 参考的 UMAP 投影](figures/fixed_SLE_reference.png)

此图用 C2 Healthy 拟合固定的 PCA/UMAP，再转换其他细胞，可观察不同处理在同一参考图上的投影。**UMAP.transform 可能把分布外点投影到参考簇附近，图上靠近并不保证原始高维邻居也混合。** 因此结论仍以高维 QC 为主。

## 3. scANVI/scArches：本配置下反向 mapping 改善很有限

![SLE reference encoder 与 Parse query adaptation 后的配对展示](figures/scanvi_reverse_heldout.png)

左图是 **SLE reference encoder 直接编码**，不是原始表达空间，也不是 SE 未适配结果。右图是加入 Parse batch 并完成 query adaptation 后的编码。两图独立拟合 UMAP，不能比较跨面板坐标。

reference 使用 scVI→scANVI；latent 128、hidden 256、2 层，最多分别训练 100/30 epochs，query 最多 15 epochs，按验证损失选 checkpoint。scArches 冻结表达输入权重、分类器等，但共享的更深层权重仍可能更新，所以适配后两域都重新编码，不能称为完全固定不变的 SLE latent。

| scANVI 分支 | 同类型中心距离 | 同类型异域邻居比例 | donor-held-out 来源 AUROC |
|---|---:|---:|---:|
| Reference encoder only | 23.3941 | 0.04882% | 1.000 |
| Parse→SLE query adaptation | 23.3757 | 0.04902% | 1.000 |

中心距离仅下降约 **0.08%**，混合比例几乎不变。Parse 类型邻域纯度 0.6788→0.6791，SLE 为 0.7565→0.7560；类型几何大致保留，但来源分离也保留了。已知类型标签参与了监督，类型保持不能作为独立生物学验证。

## 4. QC 怎么理解

- **中心距离：** 每个类型内两域隐向量均值之间的距离，再对类型等权平均；仅适合同一方法前后比较。SE 和 scANVI 的维度、尺度不同，不能用 0.56 与 23.38 判断哪个方法更好。
- **异域邻居比例：** 每个类型内部的 30 邻居中，来自另一数据集的比例。约 50% 是当前两域等量抽样下的随机混合参照，不是必须达到的硬门槛。
- **来源 AUROC：** 标准化后用 L2 logistic 分类器识别 Parse/SLE，按 domain×donor 分组做三折验证。接近 1 表示未见 donor 的来源仍容易被区分；它反映残余来源差异，但不能单独判定预测必然失败。

## 5. 可以汇报的结论

**换成 SLE 作为参考域，并未根本解决 Parse/SLE 差异。** SE Diagonal 可有限调整位置与尺度；本次 scANVI/scArches 反向适配的高维改善很小。结果提示，问题并不只是映射方向选择，还可能涉及平台、采样、处理流程及健康人群差异；本实验不能分离各因素的因果贡献。

这不是“所有 mapping 都不可能有效”的证明，也不是 cytokine 预测可靠性的直接检验。当前不能据此宣称可以可靠外推 SLE 的扰动效应，更不能把 SLE-reference latent 直接输入旧 Parse-latent State 模型。后续若继续，应匹配 latent 重新训练 State，并通过真实外部扰动响应验证其增益；UMAP 更漂亮不应成为单独的选择依据。

## 6. 原始记录

- [SE 完整方法与结果](../../../../docs/local_only_research_sources.md#source-588061c5f551c624)
- [scANVI 完整方法与结果](../../../../docs/local_only_research_sources.md#source-fb6430c557aca4db)
- 本目录 `SE_qc_macro.csv`、`scANVI_qc_macro.csv` 保存数字来源；`figures/` 同时含 PNG 与 PDF，可用于汇报。
- scANVI 拟合目录：`/data/zyfeng/State/results/sle_external_validation_20260831/parse_to_sle_scanvi_20261020/`，细胞规模见 `PREPARED.json`，完成状态见对应 summary 目录 `COMPLETE.json`。
