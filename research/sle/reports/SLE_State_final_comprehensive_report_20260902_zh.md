# Science SLE 数据应用于 State 的最终综合分析报告

更新时间：2026-09-02  
适用范围：Science SLE PBMC 外部数据、Parse-PBMC cytokine atlas、冻结 State ST+HVG 与 ST+SE donor-zero-shot 模型  
结论状态：**完成数据审计、表达/latent 对齐试验、失败门控敏感性预测、C2/C4 复现和 delta-signature 分析；没有任何直接预测方案通过严格外部输入 gate。**

---

## 执行摘要

本项目尝试回答一个不同于常规 benchmark 的应用问题：

```text
SLE 队列中的健康人 PBMC
-> 输入已经在 Parse-PBMC cytokine 数据上训练的 State
-> 先用预注册的 12 种 cytokine 建立流程，再冻结规则扩展到 Parse-PBMC 支持的全部 90 种 cytokine
-> 比较预测变化与真实 managed SLE 相对 healthy 的疾病变化
-> 为后续 ex vivo 实验缩小 cytokine 候选范围
```

得到的结论必须分成三层：

1. **训练域内证据成立。** 在 Parse held-out donor 中，ST+HVG 的真实 cytokine response 恢复优于 perturbation-mean baseline：delta cosine 中位数 `0.347 vs 0.100`，signed recovery@100 均值 `0.337 vs 0.208`，实验 cytokine 排名 Spearman 中位数 `0.776 vs 0.413`。State 确实学到了一部分 cytokine response，而不只是复述平均干预。
2. **90 因子跨域相对排序存在重复性。** ST+SE 同一 adapter 的 C2/C4 全库排名 Spearman 为 `0.974–0.981`，IFN-beta、IFN-omega、IFN-gamma、IFN-alpha1 分别位于共识第 `1/3/5/7` 名；这支持把 I 型 IFN 轴作为有阳性参照意义的探索性实验优先级，而不是新因果发现。
3. **绝对疾病状态预测不可靠。** SLE healthy 与 Parse PBS 在表达和 latent space 中仍然高度错位。所有 ST+HVG/ST+SE adapter 均未通过独立 gate；90 种 cytokine 在 11/11 个模型-队列面板中均没有产生正 `distance gain`，严格实验候选数为 `0`。

因此，本项目目前最可靠的用途是：

> **利用模型在 Parse 训练域中学到的 cytokine response 先验，结合 C2/C4 disease signature 做探索性通路和候选排序；不能声称已经可靠生成 SLE 患者干预后的完整单细胞状态，也不能把排名直接解释为因果靶点或治疗方向。**

---

## 1. 数据来源、内容与分布

### 1.1 数据来源

| 项目 | 内容 |
|---|---|
| 本地目录 | `/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE` |
| 主文件 | `4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad` |
| 文件大小 | 12,218,251,667 bytes，约 11.38 GiB |
| 论文 | Perez et al., *Science*, 2022 |
| 题目 | *Single-cell RNA-seq reveals cell type-specific molecular and genetic associations to lupus* |
| PMID / DOI | `35389781` / `10.1126/science.abf1970` |
| 数据类型 | 成人 SLE 与健康对照 PBMC 的 multiplexed scRNA-seq |

资料入口：[PubMed](https://pubmed.ncbi.nlm.nih.gov/35389781/)、[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9297655/)、[CELLxGENE collection](https://cellxgene.cziscience.com/collections/436154da-bcf1-4130-9c8b-120ff9a888f2)。

PBMC 是 peripheral blood mononuclear cells，即外周血单个核细胞，主要包括 T 细胞、B 细胞、NK 细胞、单核细胞和少量树突细胞。

### 1.2 总体规模

| 项目 | 数量 |
|---|---:|
| Cells | 1,263,676 |
| Genes / Ensembl IDs | 30,172 |
| 唯一 gene symbols | 30,162 |
| Donors | 261 |
| Samples | 274 |
| 每 donor cells 中位数 | 4,075 |
| 每 donor cells 范围 | 456–13,543 |

### 1.3 健康与疾病状态

| 状态 | Cells | Donors | Samples | 本项目中的用途 |
|---|---:|---:|---:|---|
| Healthy / normal | 486,418 | 99 | 99 | 虚拟干预起点、healthy control、adapter 拟合来源 |
| SLE total | 777,258 | 162 | 175 | 疾病总体参照 |
| Managed SLE | 696,626 | 146 | 146 | 相对稳定/受管理疾病状态；主 disease target |
| Flare SLE | 55,120 | 19 | 19 | 活动或复发状态；只能探索性分析 |
| Treated SLE | 25,512 | 10 | 10 | 治疗后状态；适合 donor-paired 补充分析 |

11 名 SLE donor 有多个状态记录，其中 10 名有 treated 样本。重复或纵向样本不能被当成彼此独立的受试者。

### 1.4 主要细胞类型

| 原始大类 | Cells | Parse-PBMC 对应关系 |
|---|---:|---|
| CD4-positive T | 380,477 | 结合细分注释映射到 CD4 Naive / CD4 Memory |
| Classical monocyte | 307,429 | CD14 Mono |
| CD8-positive T | 248,927 | 仅部分近似映射，未进入主分析 |
| B cell | 151,570 | B Naive 等 |
| Natural killer cell | 92,554 | NK |
| Non-classical monocyte | 48,800 | CD16 Mono |
| Conventional dendritic cell | 18,203 | cDC，未进入当前主 pilot |
| Plasmacytoid dendritic cell | 5,233 | pDC，未进入当前主 pilot |

正式主分析固定为六类映射清楚且细胞量充分的细胞：

```text
B Naive, CD14 Mono, CD16 Mono,
CD4 Naive, CD4 Memory, NK
```

### 1.5 性别与人群结构

按 cell 数计，女性为 1,195,323，男性为 68,353；Asian 为 503,999，European American 为 738,773，其他人群相对较少。因为不同 donor 的细胞数差异很大，这些 cell-weighted 数量不能直接当作受试者构成。正式统计采用 donor-level pseudobulk，并在可识别时加入 age、sex 和 ancestry 协变量。

---

## 2. Processing cohort 的差异与风险

`Processing_Cohort` 更准确的中文是“样本处理批次”，不是四种完全不同的 RNA 测序平台。四批 RNA 都使用 10x Chromium Single Cell 3' v2；主要差异来自抗体染色、样本 pool、测序 run/depth 和疾病状态组成。

| Cohort | Cells | 实验差异 | 状态组成 | 合理用途 |
|---|---:|---|---|---|
| C1 | 175,273 | 未做抗体染色 | 仅 healthy，47 donor presences | 健康域/技术稳定性检查，不做病例对照 |
| C2 | 558,108 | 未做抗体染色 | healthy 22、managed 120 | `healthy -> managed` 发现集 |
| C3 | 155,034 | Mux-AbSeq/CITE-seq，16-antibody panel | healthy 18、managed 4、flare 19、treated 10 | `managed -> flare` 探索；paired treatment reversal |
| C4 | 375,261 | Mux-AbSeq/CITE-seq，99-antibody panel | healthy 44、managed 52 | `healthy -> managed` 独立复现 |

其他已知差异：

- 文库在 HiSeq 4000 或 NovaSeq 6000 上测序，但公开方法没有给出每个 cohort 对应的具体测序仪。
- 全部样本来自 23 个 pool，每个 pool 含 7–19 donors，测序深度约 6,306–29,862 reads/cell。
- C3/C4 经历 Fc block、抗体孵育和清洗；C1/C2 未染色。
- Flare 和 treated 全部位于 C3，疾病标签与处理批次接近共线。

因此采用如下冻结规则：

1. C2、C4 分别计算 `healthy -> managed`，仅在 donor-level 比较复现或做 meta-analysis。
2. C4 不参与 C2 阈值、adapter 或 cytokine 候选选择。
3. `managed -> flare` 只能在 C3 内做，且因 managed 仅 4 donors 必须标记为探索性。
4. 10 个 treated 样本优先做 donor-paired treatment-reversal，而不是与其他 donor 混合。
5. 不对四个 cohort 的 raw cells 做全局 ComBat 后直接计算疾病效应，因为技术批次与 disease label 无法充分解耦。

---

## 3. 表达矩阵、gene space 与预处理

### 3.1 原始矩阵选择

H5AD 同时含 `X` 与 `raw/X`：

| 矩阵 | 特征 | 使用决策 |
|---|---|---|
| `X` | 含负值，约 -4.66 到 10，已标准化/缩放 | 不作为 State 原始输入 |
| `raw/X` | 非零值为整数 count | 作为重新预处理起点 |

### 3.2 ST+HVG 输入公式

设原始 count 为 `C_ig`，训练使用的 18,308 protein-coding gene universe 为 `G_PC`：

```text
L_i = sum(g in G_PC) C_ig
X_ig = log(1 + 10000 * C_ig / L_i)
```

随后按训练时固定顺序投影到 2,000 HVG。SLE 可观测 1,840/2,000 genes，覆盖率 92.0%；缺失的 160 genes 在模型输入中补 0，但所有外部 disease/delta 评价只在 1,840 个真实可观测基因上进行。

早期曾错误地用全部 30,172 个 SLE raw genes 计算 library size；该版本已经作废。正式目录只使用 `se_protein_norm` 版本。

### 3.3 ST+SE 输入公式

SLE raw counts 先按 SE-600M 冻结 encoder 的输入合同处理，再得到：

```text
X_state = [Z_bio, Z_dataset]
dim(Z_bio) = 2048
dim(Z_dataset) = 10
total dimension = 2058
```

冻结 State ST+SE 接收 2058 维 `X_state`，输出 18,308 protein-coding genes。SLE 中可映射 17,521/18,308 genes，覆盖率 95.7%；787 个缺失基因不是随机缺失，不能在外部 DE/GSEA 中忽略其偏倚。

---

## 4. 研究设计与防泄漏原则

### 4.1 分析单位

所有疾病统计以 `donor × cohort × cell type` 为单位，不把单细胞当作独立重复。C2/C4 disease signature 由 donor-level raw-count pseudobulk 得到。

### 4.2 Adapter 数据隔离

所有表达或 latent adapter 只允许使用：

```text
SLE healthy + Parse PBS
```

禁止使用 managed、flare、treated 或 disease similarity 拟合/选择 adapter。C2 healthy donor 分成 calibration、tuning、validation；C4 完全冻结复现。

### 4.3 输入 gate

主要阈值为：

| Gate | 阈值 | 目的 |
|---|---:|---|
| Mean-profile Pearson | `>=0.80` | 控制均值轮廓兼容 |
| Norm ratio | `0.75–1.25` | 防止整体过度放大/缩小 |
| Donor geometry | `>=0.90` | 保留 donor 间相对结构 |
| Clipping fraction | `<=1%` | 防止靠大量截断伪造相似性 |
| Cell-type strata | 6/6 通过 | 防止只修复部分细胞类型 |
| Domain AUROC | `<=0.70` | SLE/Parse 不应被轻易区分 |
| Parse-to-SLE cell-type macro-F1 | `>=0.80` | 生物细胞类型结构仍可转移 |

通过 gate 只代表输入技术上可进入正式预测，并不自动证明 cytokine 预测正确。

### 4.4 为什么 pilot 选择这 12 种 cytokine

这 12 种不是由 SLE disease similarity、模型预测结果或统计显著性筛选出来的，也不是 Science SLE 论文直接列出的“12 个 SLE cytokines”。它们在预测前作为一个小规模、机制覆盖型 pilot panel 固定在：

```text
/data/zyfeng/State/Script/sle_external_validation/prepare_sle_state_hvg_pilot.py
DEFAULT_CYTOKINES
```

初始方案文档规定先从 Parse-PBMC 的 90 种扰动中选择 `12–16` 种，以较低计算成本同时覆盖阳性参照、SLE 相关免疫轴和低先验比较项。最终固定的 12 种及其选择目的如下：

需要说明：原始方案预先记录了上述总体选择原则和最终名单，但没有保存一张逐因子的正式打分表；下表是依据当时方案文字、positive-control 代码和最终硬编码名单整理出的选择逻辑说明，不是重新利用当前预测结果做的事后筛选。

| 类别 | Cytokines | 选择目的 | 解释边界 |
|---|---|---|---|
| 预注册 I 型 IFN 阳性参照 | IFN-alpha1、IFN-beta、IFN-omega | Science SLE 数据报告单核细胞 I 型 IFN-stimulated gene signature；用于检查模型能否恢复已知方向 | 只有这三种进入正式 IFN positive-control gate；不能因排名高就声称新发现 |
| 相邻 IFN 轴比较 | IFN-gamma | 作为 II 型 IFN，与 I 型 IFN 比较细胞类型和疾病方向差异 | 不是论文预注册的 I 型 IFN 阳性参照 |
| B 细胞存活/活化轴 | BAFF、APRIL | 覆盖 SLE 中高度关注的 B-cell survival 和 antibody-producing lineage 相关通路 | 机制相关不等于本数据已证明其致病或药效 |
| 炎症、免疫调节和 T/B 协同轴 | IL-6、IL-10、IL-21、TNF-alpha | 覆盖促炎、调节性信号、T-cell help 和广泛炎症通路，观察不同 cell type 的方向差异 | IL-10 等作用具有情境依赖性，不能预先规定为促病或保护 |
| 髓系/造血炎症比较 | GM-CSF | 扩展到单核/髓系激活相关信号，避免 panel 只由 IFN 和 B-cell 因子组成 | 属于机制候选/比较项，不是阴性对照 |
| 低直接 SLE 先验的生长因子比较 | EGF | 提供一个不同于典型免疫 cytokine 的低先验、不同信号强度比较项 | 不是严格生物学阴性对照；真正的无响应对照仍是 PBS/identity |

该 panel 的设计逻辑是“用少量因子验证工程链和已知信号”，不是产生无偏的全库排名。具体而言：

```text
3 个 I 型 IFN 阳性参照
+ 1 个 II 型 IFN 比较
+ 6 个 SLE/免疫机制候选
+ 1 个髓系比较
+ 1 个低先验生长因子比较
= 12 cytokines
```

选择过程没有读取 managed/flare disease score，因此没有直接的结果标签泄漏；但 panel 明显富集 IFN 和已知免疫通路，存在先验选择偏倚。为检验该偏倚，本项目随后冻结 donor、cell type、adapter、checkpoint、评分公式和 gate，并完成 Parse-PBMC 支持的全部 90 种非 PBS 扰动筛选。全库结果见 9.8 节；当前仍不进行多重检验后的因果或治疗声明。

---

## 5. ST+HVG：所有表达空间对齐方法

### 5.1 Unanchored

不改变经过正确归一化的 SLE 表达：

```text
X' = X
```

控制兼容结果：Pearson `0.336`，norm ratio `2.088`，0/6 strata 通过。C2 healthy donor 之间的 pairwise Pearson 中位数却为 `0.9944`，SLE consensus 与 Parse PBS 仅 `0.3360`；跨域 L2 是 SLE donor-pair L2 的 `9.13×`。因此主要问题不是健康人个体差异，而是稳定的跨研究域差异。

### 5.2 全量 mean-shift / location-scale anchor

对 cohort `c`、cell type `t`、gene `g`，用 healthy calibration 和 Parse PBS 估计：

```text
s_ctg = 1                                      # mean-shift
或 s_ctg = clipped shrinkage of sigma_P/sigma_S
b_ctg = mu_P,ctg - s_ctg * mu_S,ctg
X'_ig = clip(s_ctg * X_ig + b_ctg, 0, 14)
```

Shrinkage mean-shift 可写为：

```text
X' = clip(X + alpha * (mu_P - mu_S), 0, 14)
```

| 指标 | 原始 | Full mean-shift |
|---|---:|---:|
| Median Pearson | 0.335 | 0.998 |
| Median norm ratio | 2.079 | 1.001 |
| Donor geometry | - | 0.971 |
| 最大 validation 截断 | 0 | 9.48% |
| 通过 strata | - | 0/6 |

均值几乎完美是公式主动构造的，不是独立预测能力。强制物化输入时最大截断 15.39%，预测逆映射时达到 42.54%，可能人为制造或擦除 DE。因此该方法风险很高。

### 5.3 Detection-aware gene-wise scaling

只对两域均有足够检测率、且检测率差异受控的安全基因缩放：

```text
r_g = mu_P,g / max(mu_S,g, epsilon)
s_g = clip(exp(alpha * log(r_g)), 0.5, 2.0)
X'_g = X_g * s_g      if g is safe
X'_g = X_g            otherwise
```

| 指标 | 结果 |
|---|---:|
| Pearson | 0.319 |
| Norm ratio | 2.020 |
| 安全缩放 gene fraction | 15.35% |
| Donor geometry | 0.990 |
| 截断 | 0% |
| 通过 strata | 0/6 |

优点是严格保持零值且不截断；问题是只能安全改变少量基因，整体域偏移基本没有修复。

### 5.4 Conservative hurdle thinning

设 SLE 和 Parse 的检测率为 `d_S,g`、`d_P,g`：

```text
raw_keep_g = min(d_P,g / max(d_S,g, epsilon), 1)
p_keep,g = max(raw_keep_g, p_min) ^ gamma
```

仅当 `d_S,g > d_P,g + threshold` 时允许 thinning。对正值使用确定性随机数 `U(source_row, gene, seed)`：

```text
X_g > 0 and U >= p_keep,g  -> 0
otherwise                  -> X_g
```

相同 source cell 的 PBS/cytokine 克隆共享同一 mask，避免随机 dropout 人为制造 predicted delta。严格禁止 `zero -> positive`。

| 指标 | 原始 | Hurdle 后 |
|---|---:|---:|
| Pearson | 0.333 | 0.414 |
| Norm ratio | 2.101 | 1.175 |
| Detection MAE | 0.0856 | 0.0721 |
| Donor geometry | 1.000 | 0.945 |
| 通过 strata | - | 0/6 |

最受影响分层约 45.87% 正值被置 0，信息删除不可逆。其结果只能与同样映射过的 disease reference 在 Parse-like 坐标中比较。

### 5.5 Hurdle + positive monotonic quantile mapping

先执行 conservative hurdle。对保留下来的正值，用 healthy 与 Parse PBS 的正值分位数拟合单调函数 `f_g`：

```text
q_S,g(k) -> q_P,g(k)
mapped = f_g(X_g)
X'_g = X_g + lambda * (mapped - X_g),  X_g > 0
X'_g = 0,                             X_g = 0
```

函数通过单调 knots 插值，仍禁止零值插补。

| 指标 | 结果 |
|---|---:|
| Pearson | 0.459 |
| Spearman | 0.713 |
| Norm ratio | 0.826 |
| Detection MAE | 0.072 |
| Donor geometry | 0.840 |
| Positive-tail saturation | 1.35% |
| 映射 gene fraction | 23.48% |
| 通过 strata | 0/6 |

均值和尺度继续改善，但 donor geometry 明显下降，仍未通过。

### 5.6 PCA shift 与 PCA-CORAL

PCA 在 SLE healthy calibration 与 Parse PBS 的共同数据上拟合。设：

```text
z = (X - m) V^T
```

PCA shift：

```text
z' = z + lambda * (mu_P,z - mu_S,z)
```

PCA-CORAL：

```text
A = Sigma_S^(-1/2) Sigma_P^(1/2)
z' = z + lambda * [(mu_P,z - mu_S,z) + (z - mu_S,z)A - (z - mu_S,z)]
X' = X + (z' - z)V
```

协方差先做 shrinkage；表达输出裁到合法范围。

| Adapter | k | Profile r | Norm | Geometry | 最大截断 | Domain AUC | Gate |
|---|---:|---:|---:|---:|---:|---:|---|
| PCA shift | 32 | 0.917 | 0.974 | 0.955 | 19.6% | 1.000 | 未通过 |
| PCA-CORAL | 32 | 0.921 | 0.961 | 0.811 | 22.4% | 1.000 | 未通过 |

低维均值/协方差看似对齐，但仍完全可分，并依赖 20% 左右截断。逆向 stress 还产生 56.8%–60.8% 负值，因此不能视为安全表达映射。

---

## 6. ST+HVG：应用 State 后的结果

### 6.1 五种 failed-gate 强制敏感性预测

为了判断模型输出对预处理的敏感程度，在不改变正式 gate 的前提下，仍运行了 unanchored、mean-shift、detection-aware、conservative hurdle、hurdle+quantile。

每种方案得到 1,560 个 donor-context × condition pseudobulk，排除 PBS 后为 1,440 条评分。

| 处理 | 评价坐标 | Disease cosine 中位数 | Spearman | Signed recovery@100 | 主要风险 |
|---|---|---:|---:|---:|---|
| Unanchored | 原始 SLE | 0.019 | 0.040 | 0.180 | 严重 OOD |
| Mean-shift + inverse | 原始 SLE | 0.072 | 0.033 | 0.140 | 大量截断/逆映射失真 |
| Detection-aware + inverse | 原始 SLE | 0.039 | 0.048 | 0.180 | 基本仍是 unanchored |
| Conservative hurdle | Parse-like mapped | 0.196 | 0.072 | 0.210 | 大量不可逆 thinning |
| Hurdle + quantile | Parse-like mapped | 0.206 | 0.084 | 0.230 | thinning + 非线性重排 |

原始 SLE 与 Parse-like 坐标不能横向比较，因此不能根据 `0.206 > 0.019` 宣称 hurdle+quantile 更准确。

完整 predicted delta 对处理方法很敏感：跨方法多数 cosine 仅 `0.07–0.53`；但 cytokine 排名两两 Spearman 为 `0.649–0.964`。这说明粗粒度排名比精确基因向量稳定。

### 6.2 ST+HVG C2 低维直接预测 pilot

使用 5 个完全留出的 C2 healthy donors、6 个 cell types、12 cytokines，加 PBS，共 24,960 virtual rows 和 390 context-condition groups。

三个输入分支为 unanchored、PCA shift、PCA-CORAL。跨方法前列结果：

| Cytokine | 中位排名 | 中位 cosine | 中位 distance gain | Effect norm ratio | 最低 donor consistency |
|---|---:|---:|---:|---:|---:|
| IFN-alpha1 | 1 | 0.246 | -1.816 | 3.37 | 1.00 |
| IFN-beta | 2 | 0.222 | -4.552 | 5.74 | 1.00 |
| IFN-omega | 3 | 0.222 | -4.268 | 5.21 | 1.00 |
| IFN-gamma | 4 | 0.210 | -2.281 | 3.46 | 1.00 |
| GM-CSF | 5 | 0.105 | -1.981 | 3.09 | 0.90 |
| IL-21 | 6 | 0.074 | -1.402 | 2.42 | 1.00 |

IFN 方向稳定，但所有 12 cytokines 的 distance gain 都为负，且效应幅度过冲。因此该 pilot 没有严格候选。由于 C2 gate 未通过，ST+HVG 没有把直接患者输入路线升级为正式 C4 prediction；C4 的 ST+HVG 证据来自后述 delta-signature transfer，而不是直接 SLE input prediction。

---

## 7. ST+SE：raw embedding 与所有 latent 对齐方法

### 7.1 Raw SE embedding 审计

平衡审计集为 88,125 cells × 18,308 genes，经冻结 SE-600M encoder 得到 2058 维 `X_state`。Parse 使用 59,012 个已编码参考细胞。

| 指标 | 结果 | Gate | 判断 |
|---|---:|---:|---|
| SLE vs Parse domain AUROC，full2058 | 1.000 | `<=0.70` | 完全可分 |
| SLE vs Parse domain AUROC，bio2048 | 1.000 | `<=0.70` | 问题不只在 dataset code |
| Parse-to-SLE cell-type F1，C2 | 0.193 | `>=0.80` | 跨域坐标不兼容 |
| Parse-to-SLE cell-type F1，C4 | 0.136 | `>=0.80` | 跨域坐标不兼容 |
| SLE 内 donor-held-out cell-type F1 | 1.000 | 诊断 | SLE 域内 biology 清晰 |
| Gene vs latent donor distance Pearson | 0.928–0.957 | 诊断 | donor 几何大体保留 |

SE 不是没有保留生物学，而是把 Parse 与 SLE 编码到高度可分的区域。仅归零或替换最后 10 个 dataset dimensions 不足以修复前 2048 维 biological latent 的域差异。

### 7.2 Latent PCA shift / PCA-CORAL

与 ST+HVG PCA 方法相同，但只作用于 2048 biological dimensions，最后 10 维使用 Parse target dataset code，且不进行表达值截断。

| Adapter | k | Profile r | Norm | Geometry | Strata | Domain AUC | Cell-type F1 | Gate |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Latent PCA shift | 16 | 0.918 | 0.904 | 1.000 | 100% | 0.967 | 0.966 | 未通过 |
| Latent PCA-CORAL | 16 | 0.920 | 0.916 | 0.966 | 83.3% | 0.968 | 0.966 | 未通过 |

这些结果证明低阶 latent profile 可对齐，但独立 donor 仍高度可区分，因此没有被接受为正式接口。

### 7.3 P0-a：Raw latent

```text
Z' = Z
```

用于模拟“只拿到别人训练好的模型、不了解训练域先验”时的直接外推。

### 7.4 P0-b：仅替换 dataset code

```text
Z'_bio = Z_bio
Z'_dataset = mean(Parse PBS dataset code)
```

该方法只诊断最后 10 维的作用，不改变 biological latent。

### 7.5 P1：Diagonal location-scale adapter

按 cell type 在 2048 biological dimensions 上估计：

```text
s_tj = clip(sigma_P,tj / max(sigma_S,tj, epsilon), s_min, s_max)
Z'_tj = Z_tj + lambda * [(mu_P,tj - mu_S,tj)
                         + (Z_tj - mu_S,tj)(s_tj - 1)]
```

当 `lambda=1` 时等价于逐维 location-scale matching；最后 10 维替换为 Parse target code。

### 7.6 P2：Near-identity residual MLP

先将 2048 biological latent 投影到 64 PCs：

```text
q = PCA64(Z_bio)
u = [standardize(q), onehot(cell_type)]
r(u) = tanh(tanh(uW1+b1)W2+b2) * score_scale
q' = q + lambda * r(u)
Z'_bio = Z_bio + (q' - q)V
```

训练损失由均值、标准差、协方差、identity penalty 和 cell-type centroid classification 组成：

```text
L = 2 L_mean + 0.5 L_std + 0.05 L_cov
    + 0.2 L_identity + 0.1 L_celltype
```

仍只使用 C2 healthy 与 Parse PBS，不使用 disease labels。

### 7.7 P0/P1/P2 独立 gate

| 验证集 | 方法 | Profile r | Norm | Geometry | Domain AUC bio/full | Cell-type F1 | Gate |
|---|---|---:|---:|---:|---:|---:|---|
| C2 | Raw | 0.064 | 0.678 | 1.000 | 0.981/1.000 | 0.000 | 否 |
| C2 | Dataset-only | 0.064 | 0.678 | 1.000 | 0.981/1.000 | 0.000 | 否 |
| C2 | Diagonal | 0.924 | 0.901 | 1.000 | 0.911/0.993 | 1.000 | 否 |
| C2 | Residual MLP | 0.751 | 0.686 | 0.999 | 0.994/1.000 | 1.000 | 否 |
| C4 | Raw | 0.009 | 0.698 | 1.000 | 1.000/1.000 | 0.000 | 否 |
| C4 | Dataset-only | 0.009 | 0.698 | 1.000 | 1.000/1.000 | 0.000 | 否 |
| C4 | Diagonal | 0.902 | 0.891 | 1.000 | 0.999/1.000 | 1.000 | 否 |
| C4 | Residual MLP | 0.698 | 0.692 | 1.000 | 1.000/1.000 | 0.966 | 否 |

P1 diagonal 是技术指标最好的方案，但 domain AUROC 仍远高于 0.70。均值和尺度对齐不等于域差异消失。

---

## 8. ST+SE：失败 gate 后仍执行的 C2/C4 prediction

为评估风险，P0 raw、P0 dataset-only、P1 diagonal、P2 residual 全部在 C2 和冻结 C4 上运行，但明确标记为 sensitivity analysis。

每个 cohort 使用：

```text
5 healthy donors × 6 cell types × (PBS + 12 cytokines)
= 390 context-condition groups
= 24,960 virtual input rows
```

### 8.1 Cytokine 结果

| Cohort | 方法 | Top 4 | Max cosine | Best gain | Median effect ratio | 严格候选 |
|---|---|---|---:|---:|---:|---:|
| C2 | Raw | IFN-beta, IFN-omega, IFN-alpha1, IFN-gamma | 0.133 | -1.047 | 2.474 | 0 |
| C2 | Dataset-only | IFN-beta, IFN-omega, IFN-gamma, IFN-alpha1 | 0.139 | -2.288 | 3.508 | 0 |
| C2 | Diagonal | IFN-beta, IFN-omega, IFN-gamma, IFN-alpha1 | 0.106 | -1.865 | 3.004 | 0 |
| C2 | Residual | IFN-beta, IFN-omega, IFN-gamma, IFN-alpha1 | 0.140 | -1.972 | 3.300 | 0 |
| C4 | Raw | IFN-beta, IFN-omega, IFN-alpha1, IFN-gamma | 0.133 | -1.450 | 3.173 | 0 |
| C4 | Dataset-only | IFN-beta, IFN-omega, IFN-alpha1, IFN-gamma | 0.120 | -3.338 | 4.973 | 0 |
| C4 | Diagonal | IFN-beta, IFN-omega, IFN-alpha1, IFN-gamma | 0.092 | -2.680 | 4.021 | 0 |
| C4 | Residual | IFN-beta, IFN-gamma, IFN-omega, IFN-alpha1 | 0.143 | -2.769 | 4.577 | 0 |

### 8.2 复现性与风险

| 方法 | C2/C4 rank Spearman |
|---|---:|
| Raw | 0.972 |
| Dataset-only | 0.993 |
| Diagonal | 0.979 |
| Residual | 0.986 |

ST+HVG raw 与 ST+SE raw 在 C2 的排名 Spearman 为 `0.790`。这说明 IFN 排名并非单一 adapter 的偶然结果，但仍可能共同继承 Parse 训练域中的 IFN 先验。

所有 best gain 为负，effect norm 为疾病 signature 的约 2–5 倍。故相对排序可重复不等于绝对状态可用。

### 8.3 Parse model stress

P1/P2 在 Parse held-out donor 上执行 adapter inverse-forward 和冻结模型预测：

| 指标 | P1/P2 结果 |
|---|---:|
| Biological latent round-trip median error | `5.3e-08–5.7e-08` |
| Dataset-code relative error | 0.561 |
| Predicted delta Pearson | 0.941 |
| Predicted delta cosine | 0.941 |
| Cytokine rank Spearman | 0.990 |

该结果支持实现数值稳定、模型主响应排序未被破坏；它不能替代 SLE 外部 gate。Dataset-code replacement 也不是严格可逆的轻微修改。

---

## 9. Delta-signature 分析：目的、公式与结果

Delta-signature 路线不把 SLE basal state 直接输入模型。它先在 Parse 域内得到真实或模型预测的 cytokine response，再与 SLE donor-level disease signature 比较，因此降低了绝对基线错位的影响。

### 9.1 SLE donor-level disease signature

对每个 `cohort × donor × cell type` 汇总 raw counts。设 observed gene pseudobulk library size 为 `L_d`：

```text
Y_dg = log2[(Count_dg + 0.5)/(L_d + 1) * 1e6]
```

按 cell type、cohort 拟合：

```text
Y_dg = beta_0g + beta_disease,g * I(managed)
       + identifiable age/sex/ancestry covariates + error
Delta_SLE,g = beta_disease,g
```

共得到 1,414 个 pseudobulk，覆盖 17,521/18,308 protein genes。C2 为发现，C4 排除与 C2 重叠的 26 名 managed donors后作为独立复现。

风险：这是 log2-CPM OLS，不是 edgeR/DESeq2 count likelihood；medication metadata 不可用；不同 cell type 的显著 DEG 数从几十到近一万，说明 FDR/DEG 数高度不稳定。因此主要使用 adjusted effect vector 与排名，不以 DEG 数宣称机制。

### 9.2 三方 cytokine delta

所有比较限制在 SLE 可观测的 1,840 common HVG：

```text
Delta_ParseReal(c,t) = mean(Parse cytokine c,t) - mean(Parse PBS,t)
Delta_State(c,t,d)   = mean(State predicted c,t,d) - matched Parse PBS(t,d)
Delta_Mean(c,t,d)    = perturbation-mean prediction - matched Parse PBS(t,d)
Delta_SLE(k,t)       = adjusted managed - healthy effect in cohort k
```

其中 `c` 为 cytokine，`t` 为 cell type，`d` 为 Parse held-out donor，`k` 为 C2/C4。

### 9.3 指标公式

方向余弦：

```text
cosine = <Delta_pred, Delta_SLE>
         / (||Delta_pred|| * ||Delta_SLE||)
```

距离改善：

```text
distance_gain = 1 - ||Delta_pred - Delta_SLE|| / ||Delta_SLE||
```

大于 0 才表示比“不响应”的 `Delta=0` 更接近疾病方向。

效应幅度：

```text
effect_norm_ratio = ||Delta_pred|| / ||Delta_SLE||
```

Signed recovery@K：以 `|Delta_SLE|` 选真实 top-K genes，同时要求预测进入相应集合且方向一致，除以 K。

Donor consistency：不同 donor 中 `cosine>0` 的比例。

### 9.4 Parse 域内 response recovery

| 指标 | State | Perturbation-mean baseline |
|---|---:|---:|
| Delta cosine，中位数 | **0.347** | 0.100 |
| Delta Spearman，均值 | **0.206** | 0.091 |
| Signed recovery@100，均值 | **0.337** | 0.208 |
| Signed recovery@500，均值 | **0.468** | 0.352 |
| 相对 Parse-real cytokine 排名 Spearman，中位数 | **0.776** | 0.413 |
| 置换 `p<0.05` 场景比例 | **10/12** | 5/12 |

这是本项目可靠程度最高的模型证据：State 在其训练数据域的 held-out donor 上确实优于简单 baseline，但恢复水平仍是中等，不是完整 response reconstruction。

[Parse held-out donor 中 State 与 baseline 的 cytokine response recovery](../../../docs/local_only_research_sources.md#source-1fe44462b0497962)

### 9.5 C2/C4 disease-direction 复现

| Source | C2/C4 cytokine rank Spearman 中位数 |
|---|---:|
| State prediction | **0.951** |
| Parse real | 0.906 |
| Perturbation mean | 0.916 |

State 排名高度复现，但绝对 disease cosine 很小：C2 中位数 `0.010`，C4 `-0.018`，最大值约 `0.157/0.124`。因此“排名稳定”不能改写成“cytokine 与 SLE disease state 强一致”。

[ST+HVG delta-signature 的 C2/C4 排名复现](../../../docs/local_only_research_sources.md#source-77acb5c1308c6cd4)

### 9.6 正向控制与 pathway

- IFN-alpha1、IFN-beta、IFN-omega 在 State 排名进入 top quartile 的比例，C2/C4 均只有 `0.167`。
- Reactome 保留 348 个与 HVG 有足够重叠的 pathway。
- State pathway-direction correlation：C2 Pearson/Spearman `0.114/0.078`，C4 `-0.153/-0.085`。
- 当前 pathway statistic 是 standardized mean normal-rank score，仅是 NES-like proxy，不是 permutation GSEA NES。

因此 pathway 层和预注册 IFN positive-control 没有形成强通过证据。

### 9.7 ST+SE raw embedding 与直接预测图

[ST+SE raw embedding 的跨域与域内生物结构审计](../../../docs/local_only_research_sources.md#source-c27899bb6c534538)

[ST+SE P0/P1/P2 在 C2/C4 的 cytokine 方向与距离诊断](../../../docs/local_only_research_sources.md#source-981c65b2a2224b0d)

### 9.8 冻结规则后的 90 种细胞因子全库筛选

#### 9.8.1 分析范围与冻结规则

- 筛选 Parse-PBMC checkpoint 支持的全部 90 种非 PBS 细胞因子扰动。
- C2 作为发现队列；C4 作为 ST+SE 的冻结规则独立复现队列。
- 每个供体-细胞类型组合内，把完全相同的健康基础态细胞复制到 PBS 和全部细胞因子条件，避免输入细胞抽样差异制造排名。
- 扩展到 90 种因子前已经冻结供体、细胞类型、模型参数、对齐器、评分公式和门控规则。
- 疾病标签只在预测完成后用于构建 managed-minus-healthy 疾病特征和排序，不参与对齐器拟合或选择。
- 先前所有跨域输入对齐器均未通过独立门控，因此本报告属于失败门控后的敏感性分析，不是已验证干预结论。

##### 9.8.1.1 分析规模

```text
ST+HVG C2: unanchored / PCA-shift / PCA-CORAL = 3 个面板
ST+SE C2: raw / dataset-only / diagonal / residual-MLP = 4 个面板
ST+SE C4: 冻结复现上述 4 个面板
总计 11 个面板 × 90 种细胞因子 = 990 条面板级排名
每个面板包含 5 donors × 6 cell types × 90 cytokines = 2700 条 context score
```

#### 9.8.2 指标和共识排名计算

- `方向余弦 cosine`：预测细胞因子 delta 与真实 SLE managed-minus-healthy disease delta 的方向相似度；越高越相似，但不代表因果。
- `距离增益 distance gain = d(PBS, disease) - d(prediction, disease)`；只有大于 0 才表示预测状态比 PBS 更接近疾病状态。
- `效应强度比 = ||predicted delta|| / ||disease delta||`；接近 1 较合理，大于 1 表示预测变化幅度过冲。
- 面板内排名百分位为 `1 - (rank - 1) / 89`，第一名为 1，最后一名为 0。
- ST+HVG C2、ST+SE C2、ST+SE C4 各自先在 adapter 间取中位排名百分位，再对三个模型-队列层面取中位数作为共识排名。
- 数值共识 gate 同时要求三个层面的 cosine 和 distance gain 为正，且各 adapter 的 donor-positive fraction 不低于 0.70。

#### 9.8.3 主要结论

- 数值共识 gate 命中：**0**。
- 结合输入域 gate 后的实验候选：**0**。
- 至少存在一个正 disease-distance gain 的面板：**0/11**。
- ST+SE 同一 adapter 在 C2/C4 的全库排名 Spearman 为 0.974–0.981，说明相对顺序可复现。
- ST+HVG 与 ST+SE 的跨模型排名 Spearman 仅约 0.36–0.48，说明排序仍依赖模型表示。
- 不进行多重检验后的因果声明；全部排序必须通过独立扰动实验验证。

##### 9.8.3.1 各面板的绝对指标

| 模型 | 队列 | 输入方案 | 因子数 | 方向余弦中位数 | 方向余弦最大值 | 距离增益中位数 | 距离增益最大值 | 效应强度比中位数 | 正距离增益因子数 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ST+HVG | C2 | PCA-CORAL | 90 | -0.036 | 0.151 | -1.973 | -1.061 | 2.734 | 0 |
| ST+HVG | C2 | PCA 平移 | 90 | -0.036 | 0.151 | -1.973 | -1.061 | 2.734 | 0 |
| ST+HVG | C2 | 不对齐 | 90 | -0.036 | 0.151 | -1.973 | -1.061 | 2.734 | 0 |
| ST+SE | C2 | 仅替换数据集标签 | 90 | -0.034 | 0.147 | -2.409 | -1.873 | 3.099 | 0 |
| ST+SE | C2 | 对角位置-尺度 | 90 | -0.044 | 0.103 | -2.073 | -1.518 | 2.717 | 0 |
| ST+SE | C2 | 原始 latent | 90 | -0.018 | 0.146 | -1.496 | -0.983 | 2.185 | 0 |
| ST+SE | C2 | 近恒等残差 MLP | 90 | -0.020 | 0.145 | -2.248 | -1.785 | 2.916 | 0 |
| ST+SE | C4 | 仅替换数据集标签 | 90 | -0.026 | 0.131 | -3.450 | -2.672 | 4.242 | 0 |
| ST+SE | C4 | 对角位置-尺度 | 90 | -0.031 | 0.104 | -3.066 | -2.330 | 3.681 | 0 |
| ST+SE | C4 | 原始 latent | 90 | -0.027 | 0.131 | -2.151 | -1.319 | 2.855 | 0 |
| ST+SE | C4 | 近恒等残差 MLP | 90 | -0.015 | 0.147 | -3.227 | -2.498 | 4.048 | 0 |

最好的绝对结果仍未达到成功标准：11/11 个面板的距离增益最大值都小于 0。ST+SE C2 raw 的最大值为 -0.983，仍表示预测后比 PBS 更远离真实疾病状态。

#### 9.8.4 全库 Top 20 数值共识排名

| 共识名次 | 细胞因子 | 共识排名百分位 | ST+HVG C2百分位 | ST+SE C2百分位 | ST+SE C4百分位 | ST+SE C4方向余弦 | ST+SE C4距离增益 | 原12因子 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | IFN-beta | 0.994 | 0.989 | 0.994 | 1.000 | 0.131 | -3.918 | 是 |
| 2 | IL-15 | 0.989 | 0.978 | 0.994 | 0.989 | 0.122 | -3.877 | 否 |
| 3 | IFN-omega | 0.972 | 1.000 | 0.972 | 0.966 | 0.107 | -3.821 | 是 |
| 4 | IL-1-alpha | 0.961 | 0.787 | 0.961 | 0.961 | 0.101 | -3.207 | 否 |
| 5 | IFN-gamma | 0.938 | 0.933 | 0.944 | 0.938 | 0.087 | -3.342 | 是 |
| 6 | IL-12 | 0.927 | 0.854 | 0.938 | 0.927 | 0.085 | -3.375 | 否 |
| 7 | IFN-alpha1 | 0.927 | 0.921 | 0.927 | 0.955 | 0.098 | -3.005 | 是 |
| 8 | IL-1-beta | 0.916 | 0.876 | 0.921 | 0.916 | 0.062 | -3.167 | 否 |
| 9 | IL-2 | 0.899 | 0.955 | 0.888 | 0.899 | 0.071 | -3.706 | 否 |
| 10 | IL-27 | 0.899 | 0.663 | 0.899 | 0.910 | 0.077 | -3.183 | 否 |
| 11 | IL-35 | 0.882 | 0.843 | 0.882 | 0.882 | 0.056 | -2.556 | 否 |
| 12 | IL-36-alpha | 0.882 | 0.022 | 0.882 | 0.888 | 0.064 | -2.603 | 否 |
| 13 | GM-CSF | 0.837 | 0.888 | 0.837 | 0.837 | 0.038 | -3.189 | 是 |
| 14 | M-CSF | 0.826 | 0.494 | 0.843 | 0.826 | 0.039 | -3.016 | 否 |
| 15 | IL-21 | 0.820 | 0.944 | 0.820 | 0.820 | 0.033 | -3.187 | 是 |
| 16 | BAFF | 0.803 | 0.584 | 0.831 | 0.803 | 0.026 | -3.353 | 是 |
| 17 | IL-7 | 0.787 | 0.966 | 0.742 | 0.787 | 0.021 | -4.208 | 否 |
| 18 | OX40L | 0.758 | 0.337 | 0.758 | 0.787 | 0.028 | -3.140 | 否 |
| 19 | ADSF | 0.758 | 0.236 | 0.764 | 0.758 | 0.016 | -2.584 | 否 |
| 20 | IL-17C | 0.753 | 0.753 | 0.713 | 0.787 | 0.026 | -3.520 | 否 |

IFN-beta、IFN-omega、IFN-gamma 和 IFN-alpha1 分别位于第 1、3、5、7 名。I 型 IFN 轴在全库中仍靠前，说明 pilot 的 IFN 信号不完全是 12 因子子集造成；但它也可能同时反映 SLE 已知 IFN signature 和 Parse 训练域中的 IFN 先验。

#### 9.8.5 原 12 因子在 90 因子全库中的位置

| 全库名次 | 细胞因子 | 共识排名百分位 | ST+HVG C2百分位 | ST+SE C2百分位 | ST+SE C4百分位 |
| --- | --- | --- | --- | --- | --- |
| 1 | IFN-beta | 0.994 | 0.989 | 0.994 | 1.000 |
| 3 | IFN-omega | 0.972 | 1.000 | 0.972 | 0.966 |
| 5 | IFN-gamma | 0.938 | 0.933 | 0.944 | 0.938 |
| 7 | IFN-alpha1 | 0.927 | 0.921 | 0.927 | 0.955 |
| 13 | GM-CSF | 0.837 | 0.888 | 0.837 | 0.837 |
| 15 | IL-21 | 0.820 | 0.944 | 0.820 | 0.820 |
| 16 | BAFF | 0.803 | 0.584 | 0.831 | 0.803 |
| 28 | APRIL | 0.697 | 0.202 | 0.697 | 0.708 |
| 44 | IL-6 | 0.534 | 0.674 | 0.500 | 0.534 |
| 49 | EGF | 0.489 | 0.079 | 0.489 | 0.539 |
| 64 | TNF-alpha | 0.292 | 0.506 | 0.180 | 0.292 |
| 89 | IL-10 | 0.017 | 0.326 | 0.017 | 0.017 |

原 12 因子跨度很大：IFN-beta 排第 1，而 IL-10 排第 89。这说明 12 因子 pilot 适合作为工程和机制覆盖面板，但不能代替全库筛选。

#### 9.8.6 跨面板排名稳定性

| 面板A | 面板B | 排名Spearman |
| --- | --- | --- |
| ST+HVG C2 pca_coral | ST+HVG C2 pca_shift | 1.000 |
| ST+HVG C2 pca_coral | ST+HVG C2 unanchored | 1.000 |
| ST+HVG C2 pca_shift | ST+HVG C2 unanchored | 1.000 |
| ST+SE C2 raw | ST+SE C4 raw | 0.981 |
| ST+SE C2 diagonal | ST+SE C4 diagonal | 0.979 |
| ST+SE C2 dataset_only | ST+SE C4 dataset_only | 0.978 |
| ST+SE C2 residual_mlp | ST+SE C4 residual_mlp | 0.974 |
| ST+SE C2 dataset_only | ST+SE C4 raw | 0.932 |
| ST+SE C2 dataset_only | ST+SE C2 raw | 0.931 |
| ST+SE C4 dataset_only | ST+SE C4 raw | 0.928 |
| ST+SE C2 raw | ST+SE C4 dataset_only | 0.919 |
| ST+SE C4 dataset_only | ST+SE C4 residual_mlp | 0.913 |
| ST+SE C2 diagonal | ST+SE C2 residual_mlp | 0.903 |
| ST+SE C2 dataset_only | ST+SE C4 residual_mlp | 0.899 |
| ST+SE C2 dataset_only | ST+SE C2 residual_mlp | 0.897 |

完整 55 组面板两两相关性见 `cross_panel_rank_stability.tsv`。ST+HVG 三种输入方案排序完全一致；输入矩阵核验为不同，因此反映当前 ST+HVG delta 排名对这些 adapter 不敏感，而不是 adapter 没有写入。

#### 9.8.7 解释边界和风险

1. cosine 较高只说明预测方向相对接近 disease signature，不建立 cytokine 与 SLE 的因果关系。
2. 高排名但 distance gain 为负，只能解释为‘在 90 个候选中相对最不矛盾’，不能解释为成功重建疾病状态。
3. ST+HVG 没有正式 C4 direct inference，因为冻结 adapter 未通过独立输入 gate；ST+SE C4 也只能作为敏感性复现。
4. 90 个假设使用同一 disease target，且当前没有真实 post-cytokine SLE 数据，不能从排名判断 agonist/antagonist 治疗方向。
5. 后续短名单必须经过独立 donor、通路证据、剂量/时间设计和同平台湿实验扰动验证。

#### 9.8.8 输出文件

- `all_panel_rankings.tsv`：全部模型、队列和 adapter 的 990 条排名。
- `cytokine_consensus_ranking.tsv`：每种细胞因子一行的全库共识排名。
- `cross_panel_rank_stability.tsv`：全部面板两两 Spearman 一致性。
- `top25_rank_percentile_heatmap.png`：前 25 名在 11 个面板中的排名热图。
- `stse_c2_c4_replication.png`：ST+SE C2/C4 独立队列复现图。

[90 种细胞因子前 25 名跨面板排名热图](../../../docs/local_only_research_sources.md#source-ec2d9f33b3fe2987)

[ST+SE 90 种细胞因子 C2/C4 冻结复现](../../../docs/local_only_research_sources.md#source-05acca2a2318682b)

---

## 10. 各结果的可靠程度

| 结果 | 可靠等级 | 支持什么 | 主要风险 |
|---|---|---|---|
| 数据规模、cohort、gene overlap 审计 | 高 | 数据合同与可分析范围 | 原始临床 metadata 仍有限 |
| C2 healthy donor 内一致性 | 高 | 排除个体差异是主要域偏移来源 | 只评价 basal mean profile |
| Parse held-out State vs baseline | 中高，训练域内 | 模型学到部分 cytokine response | 不能代表 SLE 外部有效性 |
| C2/C4 donor disease pseudobulk effect | 中 | disease direction 与独立复现框架 | OLS、组间不平衡、无 medication |
| ST+HVG delta-transfer 排名复现 | 中，探索性 | 缩小候选搜索空间 | 绝对 cosine 弱；训练域先验可能主导 |
| ST+HVG failed-gate direct prediction | 低 | 评估方法敏感性、提出假设 | 输入 OOD；不同坐标不可比 |
| ST+SE P0/P1/P2 C2/C4 排名 | 低到中，探索性 | 相对 IFN 排名可重复 | 所有输入 gate 失败、gain<0、effect 过冲 |
| 90-cytokine 冻结规则筛选 | 低到中，假设排序 | 排除 12 因子子集偏倚；检验跨 cohort 排名稳定性 | 11/11 面板无正 gain；模型家族间仅中度一致；不支持实验候选声明 |
| IFN 轴跨方法共识 | 中等假设价值 | 作为阳性对照和优先实验方向 | SLE 本身 IFN signature 强；模型也见过 IFN |
| 完整 SLE post-cytokine state | 不支持 | 无 | 缺乏同平台外部 perturbation truth |
| 患者个体化药效/安全性结论 | 不支持 | 无 | 数据与验证层级不足 |

建议使用以下证据等级术语：

```text
Level A: Parse 域内 benchmark / held-out donor evidence
Level B: C2/C4 donor-level replication of relative rankings
Level C: failed-gate sensitivity prediction
Level D: unsupported causal, therapeutic, or patient-level claim
```

---

## 11. 最终可用结论

### 11.1 可以保留的结论

1. **State 学到了一部分真实 cytokine response。** 在 Parse held-out donor 上，ST+HVG 明显优于 perturbation-mean baseline，尤其体现在 delta 方向、signed gene recovery 和候选排序。
2. **Science SLE 与 Parse-PBMC 存在强且稳定的跨研究域差异。** 该差异远大于 C2 healthy donor 间差异，不能通过普通归一化、简单平移、有限基因缩放、hurdle、quantile、PCA/CORAL 或当前 latent adapters 安全消除。
3. **粗粒度 cytokine 排名比完整基因 delta 更稳定。** IFN-beta、IFN-omega、IFN-alpha1、IFN-gamma 在 ST+HVG/ST+SE、多种处理和 C2/C4 中反复靠前。
4. **P1 diagonal 是目前最可解释的 ST+SE sensitivity branch。** 它能改善 profile/norm 并保留 cell type/donor geometry，但仍未消除 domain separability，因此不能升级为正式接口。
5. **严格候选为空。** 当前没有 cytokine 同时满足输入 gate、正 distance gain、合理 effect norm、donor consistency 和跨 cohort 稳定性。

### 11.2 不能声称的结论

- 不能声称 IFN 或其他 cytokine 已被模型证明会导致 SLE。
- 不能从“刺激方向接近疾病”直接推出阻断一定有效，也不能确定治疗的 agonist/antagonist 方向。
- 不能把高 rank correlation 当成高表达预测准确率。
- 不能把对齐后的高 Pearson 当作模型预测性能；很多高 Pearson 是映射公式主动构造的。
- 不能声称已恢复患者级 post-cytokine 单细胞分布、DEG 真值或临床药效。

### 11.3 当前最实际的实验用途

把 I 型 IFN 轴作为**模型假设和阳性参照**，而不是正式候选结论：

1. 在同平台 healthy/SLE PBMC 中对 IFN-beta、IFN-omega、IFN-alpha1、IFN-gamma做小规模刺激/阻断。
2. 加入 BAFF/IL-21、低排名 cytokine、无关 cytokine 和 PBS 对照。
3. 使用多个剂量和时间点，同时测量方向、效应幅度、donor 一致性和 cell-type specificity。
4. 新实验数据只做冻结验证，不再按 disease similarity 调 adapter。

---

## 12. 后续优先级

### P0：获取真正的外部桥接数据

- 同平台、同预处理的 healthy PBMC cytokine perturbation 小规模数据。
- 至少覆盖 IFN 阳性对照、BAFF/IL-21 和低先验负对照。
- 用于验证 response delta，而不是只校准 basal mean。

### P1：完善 donor-level disease statistics

- 使用 edgeR/limma-voom 或 DESeq2 替代当前 log2-CPM OLS。
- 明确 medication、ancestry、sex、age 和 pool/run covariates。
- C2 发现、冻结规则、C4 独立复现。

### P1：保留 delta/pathway transfer 主路线

- 在 Parse 内形成 cytokine delta，再与 SLE disease delta 比较。
- 使用正式 preranked GSEA、signed top genes 和 donor bootstrap CI。
- 报告 State、Parse real、perturbation-mean 三方结果，防止把训练域先验误认为模型独有能力。

### P2：外部 adapter 研究

- 只有在有外部 perturbation bridge 时，才考虑 response-aware few-shot adapter 或 fine-tuning。
- ST+SE 可研究 domain-invariant latent adapter，但必须同时约束 reconstruction、cell type、donor geometry 和 Parse response preservation。
- 不继续通过增强 gene-wise 映射强行追求控制 Pearson，因为可能删除真实 SLE biology。

---

## 13. 关键结果与复现路径

| 内容 | 路径 |
|---|---|
| 数据概览 | `/data/zyfeng/State/results/summary/sle_external_validation_20260831/PMID35389781_SLE_external_validation_plan_zh.md` |
| 数据统计 JSON | `/data/zyfeng/State/results/summary/sle_external_validation_20260831/sle_dataset_summary.json` |
| ST+HVG 表达对齐总状态 | `/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm/c2_managed_vs_healthy` |
| Failed-gate ST+HVG sensitivity | `.../c2_managed_vs_healthy/failed_gate_sensitivity` |
| P0 donor pseudobulk/delta/SE audit | `/data/zyfeng/State/results/sle_external_validation_20260831/p0_delta_se_audit_20260901` |
| P0 结果报告 | `/data/zyfeng/State/results/summary/sle_external_validation_20260831/p0_execution_report_20260901/SLE_P0_execution_results_report_20260901_zh.md` |
| Direct screen 总目录 | `/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_20260902` |
| ST+HVG C2 direct pilot | `.../direct_cytokine_screen_20260902/st_hvg/c2_pilot` |
| ST+SE C2 P0/P1/P2 | `.../direct_cytokine_screen_20260902/st_se/c2_pilot` |
| ST+SE C4 frozen sensitivity | `.../direct_cytokine_screen_20260902/st_se/c4_pilot` |
| ST+SE external gates | `.../direct_cytokine_screen_20260902/st_se/c4_external_gate` |
| ST+SE Parse model stress | `.../direct_cytokine_screen_20260902/st_se/parse_model_stress` |
| 执行清单 | `.../direct_cytokine_screen_20260902/execution_manifest.tsv` |
| 90-cytokine 总目录 | `/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_90_20260902` |
| 90-cytokine 独立报告 | `.../direct_cytokine_screen_90_20260902/summary/SLE_90_cytokine_screen_report_zh.md` |
| 90-cytokine 共识排名 | `.../direct_cytokine_screen_90_20260902/summary/cytokine_consensus_ranking.tsv` |
| 90-cytokine 执行合同 | `.../direct_cytokine_screen_90_20260902/execution_contract.json` |
| 单细胞批次整合工具调研 | `/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_single_cell_batch_integration_tools_review_20260903_zh.md` |

主要图：

- Parse in-domain recovery：`p0_execution_report_20260901/figures/01_st_hvg_parse_in_domain_recovery.png`
- C2/C4 delta-ranking replication：`p0_execution_report_20260901/figures/02_st_hvg_c2_c4_ranking_replication.png`
- ST+SE raw embedding audit：`p0_execution_report_20260901/figures/04_st_se_raw_embedding_audit.png`
- ST+SE C2/C4 direct diagnostics：`direct_cytokine_screen_20260902/st_se/ST_SE_P0_P1_P2_C2_C4_cytokine_diagnostics.png`
- 90-cytokine top-25 heatmap：`direct_cytokine_screen_90_20260902/summary/top25_rank_percentile_heatmap.png`
- 90-cytokine ST+SE C2/C4 replication：`direct_cytokine_screen_90_20260902/summary/stse_c2_c4_replication.png`

---

## 14. 一句话总结

> 当前 State-SLE 工作证明了模型可以在 Parse 训练域内恢复部分真实 cytokine response；冻结规则后的 90 因子筛选进一步得到可跨 C2/C4 复现的 IFN 轴探索性排序，但 11/11 面板均无正 distance gain，跨研究域输入也未通过严格 gate。因此现阶段只能把全库排名用于设计带阳性/阴性对照的实验，不能把它当作已验证靶点，也不能替代外部扰动实验或生成可信的患者级虚拟疾病状态。
