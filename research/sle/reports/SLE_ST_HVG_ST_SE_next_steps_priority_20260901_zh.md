# SLE 外部验证后续处理路线：ST+HVG 与 ST+SE

创建时间：2026-09-01  
适用范围：Science SLE PBMC 外部数据、Parse-PBMC cytokine atlas、现有冻结 State ST+HVG / ST+SE 模型。

## 1. 当前判断

附件评价与当前工程结果一致：现阶段的主要障碍不是普通的单一批次偏移，而是 Science SLE 与 Parse-PBMC 之间存在明显输入域不兼容。

关键证据包括：

| 证据 | 当前结果 | 含义 |
|---|---:|---|
| SLE healthy donor 间 Pearson 中位数 | 0.994 | SLE 健康人内部总体表达高度一致。 |
| SLE healthy 与 Parse PBS Pearson | 约 0.336 | 主要差异来自跨研究/平台域差异，不是健康人个体差异。 |
| SLE/Parse profile norm ratio | 约 2.09 | 两域表达尺度也明显不一致。 |
| Hurdle+quantile 对 Parse 真实 delta 的 Pearson | 0.904 | 映射可保留一部分真实数据中的干预方向。 |
| 同一映射下冻结 State predicted delta Pearson | 0.773 | 模型输出比真实数据 delta 更依赖输入坐标和尺度。 |
| 五种强制敏感性预测 | 无方法通过正式 gate | 只能用于风险审计，不能作为可靠患者级预测。 |

因此后续应把问题拆成两条独立路线：

```text
A. 在各自数据域内可靠估计 cytokine signature 与 SLE disease signature
B. 判断是否存在一种不会破坏生物学和 State transition function 的跨域输入方案
```

当前不应继续增加更强的逐基因非线性 Anchor，也不应把任何 failed-gate 结果解释为可信的患者全转录组模拟。

## 2. 本地实现核对

在制定 ST+SE 路线前，已核对本地模型和代码，而不是直接假设 `X_state` 的构成。

| 项目 | 本地确认结果 |
|---|---|
| SE 主状态维度 | 2048。 |
| Dataset-correction embedding | 10 维。 |
| 实际 `X_state` | 2058 维，即 `2048 + 10`。 |
| Dataset component 位置 | 官方本地实现将其拼接在最后 10 维；decoder 也显式读取最后 10 维。 |
| 现有 ST+SE 训练配置 | `embed_key: X_state`、`output_space: all`。 |
| ST+SE 输出 | `adata.X` 为 18,308 gene-space 输出；`obsm["X_state"]` 保存预测/真实 2058 维状态。 |

这意味着 dataset-component ablation 可以实施，但最后 10 维仍是 SE 学到的连续技术表示，不是简单的批次编号。将其归零或替换必须经过 Parse held-out stress test，不能默认安全。

## 3. 共同分析原则

### 3.1 分离疾病估计与模型适配

SLE disease signature 应从 SLE 数据内部估计；Parse cytokine signature 应从 Parse 内部估计。两者比较相对变化，不比较绝对表达值。

```text
Parse: cytokine - PBS
SLE: managed - healthy
State: predicted cytokine - matched Parse PBS
```

### 3.2 统计重复是 donor，而不是 cell

疾病 DE 必须采用 donor × cell type 的 raw-count pseudobulk。不能把数十万细胞当成独立重复，否则 p-value 和 FDR 会严重膨胀。

建议模型至少考虑：

```text
disease status
+ processing cohort
+ age
+ sex
+ ancestry
+ medication（信息完整时）
```

Cohort 2 和 Cohort 4 应分别估计 effect size，Cohort 2 用于发现，冻结规则后在 Cohort 4 复现，最后再做 meta-analysis。

### 3.3 禁止信息泄漏

- Adapter、Anchor、检索权重和阈值只能使用 SLE healthy 与 Parse PBS。
- Managed/flare 不能参与适配拟合、超参数选择或 early stopping。
- Cohort 4 不能参与 Cohort 2 阶段的阈值和候选 cytokine 选择。

### 3.4 外部结果的声明边界

在获得同平台真实 cytokine perturbation 数据前，最强可支持的结论是：

```text
cytokine / pathway prioritization
或 latent-level mechanism ranking
```

不能声明：

```text
患者级完整表达模拟
精确 gene-level 外部响应
single-cell distribution recovery
```

## 4. ST+HVG 后续路线

### 4.1 主路线：Delta-signature transfer

ST+HVG 不再继续以 SLE healthy 绝对表达作为冻结 State 的正式输入。主分析改为三套签名之间的闭环比较。

#### 签名 1：Parse 真实 cytokine response

对每个 donor、cell type 和 cytokine：

```text
Delta_real(Parse, donor, cell type, cytokine)
= pseudobulk(cytokine) - pseudobulk(PBS)
```

#### 签名 2：State 预测 cytokine response

只使用 Parse held-out donor 的 in-domain PBS control：

```text
Delta_pred(State, donor, cell type, cytokine)
= predicted cytokine - matched Parse PBS
```

#### 签名 3：SLE disease response

在 SLE 内部按 donor-level raw-count pseudobulk 建模：

```text
Delta_disease(SLE, cell type)
= managed - healthy
```

最终回答三个问题：

1. Parse 真实 cytokine 中，哪些最接近 SLE disease direction？
2. State 能否在 held-out donor 上恢复真实 Parse cytokine 排名？
3. State virtual ranking 能否在独立 SLE cohort 中复现？

### 4.2 ST+HVG 主要指标

| 层级 | 指标 | 作用 |
|---|---|---|
| 全局方向 | cosine delta | 判断 cytokine 与疾病变化方向是否一致。 |
| 基因排序 | Spearman delta | 判断大变化基因的相对次序是否一致。 |
| 关键基因 | signed recovery@100/@500 | 同时要求关键基因被找回且上下调方向一致。 |
| 机制层 | Hallmark/Reactome NES correlation | 判断通路活性方向是否一致。 |
| 排名层 | cytokine rank Spearman | 判断虚拟筛选是否能复现实验或疾病排序。 |
| 稳健性 | donor bootstrap CI、leave-one-donor-out | 避免个别 donor 主导结论。 |

`@100` 强调最核心基因，`@500` 更接近当前真实 DE 数目分布中位区域，两者应同时保留，不应只报告一个 K。

### 4.3 ST+HVG 必须加入的对照

| 对照 | 回答的问题 |
|---|---|
| Parse real cytokine ranking | 可达到的实验上限与疾病关联本身是否存在。 |
| State predicted ranking | AIVC 能恢复多少真实筛选次序。 |
| Perturbation-mean baseline | 不使用患者个体状态时，仅靠平均干预效应可达到什么水平。 |
| Identity/no-response baseline | 不施加任何干预是否已经与疾病方向相近。 |
| Label permutation | 排名是否显著优于随机。 |

### 4.4 ST+HVG 通过门槛

以下为项目内部工程门槛，不是公认统计标准：

| Gate | 建议要求 |
|---|---|
| State 对 Parse real cytokine 排名 | held-out donor rank Spearman >= 0.9，或至少显著优于 baseline。 |
| 方向恢复 | median delta cosine 明显高于 perturbation-mean/identity baseline。 |
| 正向控制 | IFN-alpha/beta 等已知 SLE 相关信号进入稳定前列，但不能只靠该结果判成功。 |
| Cohort 4 复现 | 候选 cytokine 方向一致，排名相关及通路方向有 bootstrap CI 支持。 |
| 稳健性 | leave-one-donor-out 后主结论不由单个 donor 决定。 |

### 4.5 ST+HVG 暂停项

- 不再把 gene-wise mean shift、hurdle 或 quantile mapping 作为主路线。
- 不再优化 SLE-vs-Parse 绝对均值 Pearson。
- failed-gate 预测仅保留为方法敏感性分析。
- 在没有真实 SLE cytokine response 前，不解释映射后绝对表达 DE。

## 5. ST+SE 后续路线

ST+SE 比 ST+HVG 更有机会支持跨域状态匹配，但必须按“先审计、再检索、后适配”的顺序推进。

### 5.1 第一步：冻结 SE 输入契约

对四类数据使用完全相同的 SE-600M checkpoint、基因映射、归一化和编码命令：

```text
Parse PBS
Parse cytokine
SLE healthy
SLE managed
```

必须记录：

- SE checkpoint 和配置 hash；
- 输入 gene list/hash、缺失基因数及缺失方式；
- `X_state` 维度和 dtype；
- 前 2048 维与后 10 维的定义；
- dataset name 如何传入 SE；
- read-depth/RDA 设置；
- donor、cell type、cohort、disease metadata。

### 5.2 第二步：Raw SE embedding audit

先不运行 State prediction，只判断 SE 是否真的缩小了域差异且保留生物学。

| 审计问题 | 计算方式 | 失败含义 |
|---|---|---|
| Parse/SLE 是否仍可分 | 每个 cell type 内 donor-grouped CV logistic regression AUROC | AUROC 高说明 SE 仍保留明显外部域信息。 |
| Cell type 是否保留 | kNN label transfer 或 cell-type classifier macro-F1 | 下降说明发生 overcorrection。 |
| Donor geometry 是否保留 | donor centroid pairwise-distance correlation | 下降说明个体结构被改写。 |
| SLE cohort signal 有多强 | cohort classifier / silhouette | 可区分内部 processing batch 与外部域差异。 |
| Disease signal 是否保留 | managed-healthy latent cosine、Spearman、分类性能 | 下降说明校正擦除了疾病 biology。 |

所有分类交叉验证必须按 donor 分组，避免同一 donor 的细胞同时进入训练和测试造成虚高。

### 5.3 第三步：2058 维组件消融

本地代码已经确认后 10 维是 dataset embedding，可测试：

| 方案 | 操作 |
|---|---|
| Full | 原始 2058 维。 |
| Dataset-neutralized | 后 10 维设为 0。 |
| Parse-replaced | 后 10 维替换为匹配 cell type 的 Parse PBS 均值。 |
| SLE-consensus | 后 10 维替换为 SLE healthy 的 cohort-neutral 均值。 |

注意：ST+SE 训练时看过完整 2058 维，因此任何消融都属于 OOD 操作。必须同时进行两个 stress test：

1. 在 Parse held-out donor 上是否保留真实 cytokine delta 和 cytokine 排名；
2. 在冻结 ST+SE 上 predicted latent/gene delta 是否稳定。

如果组件替换没有降低 domain AUROC，或者造成 State predicted delta 明显下降，应立即停止该分支。

### 5.4 第四步：优先采用 Parse reference retrieval

这是目前风险最低的 ST+SE 应用方式：

```text
SLE healthy donor-celltype state
-> SE embedding
-> 检索最近的 Parse PBS donor-celltype prototypes
-> 将 Parse in-domain control 输入 ST+SE
-> 获得 predicted cytokine latent signature
-> 与 SLE disease latent/gene/pathway signature比较
```

推荐使用 donor × cell type centroid 建立 reference，而不是让细胞数多的 donor 占据更多近邻。每个 SLE donor 可检索 top-k prototypes，并报告：

- top-k 邻居组成；
- 距离和权重；
- leave-one-Parse-donor-out 稳定性；
- 更换 k 后 cytokine 排名稳定性；
- 与简单 cell-type mean prototype 的增益。

这一结果只能解释为“根据最相似的 Parse 健康免疫状态进行虚拟干预排序”，不能解释为直接模拟每位 SLE 患者。

### 5.5 第五步：必要时才做 latent adapter

只有 raw/组件消融/retrieval 仍无法满足任务需求时，才进入域适配。

推荐顺序：

```text
SLE technical-replicate nuisance removal
-> PCA 50-100 + shrinkage CORAL
-> 小型 residual MMD adapter
-> scArches-style query mapping
```

#### A. Technical-replicate nuisance removal

使用同 donor、同 cell type、不同 processing batch 的重复样本估计纯技术 difference vectors，经 SVD/PCA 得到 nuisance subspace，只从 SLE embedding 中移除这些方向。

#### B. Regularized CORAL

- 先将前 2048 维 frozen PCA 到 50-100 维；
- 使用 shrinkage covariance；
- 一个全局 transform，加 cell-type-specific centering；
- 后 10 维 dataset component 单独处理，不与主体 embedding 混合估计协方差。

#### C. Residual adapter

使用小型残差网络 `A(z)=z+f(z)`，损失同时限制：

```text
domain MMD
+ cell-type preservation
+ donor geometry preservation
+ identity penalty
```

不得 fine-tune 整个 SE，也不得使用 managed/flare 选择参数。

### 5.6 ST+SE 评价顺序

第一阶段只评价 latent space：

```text
predicted cytokine X_state - control X_state
vs
SLE managed X_state - healthy X_state
```

主要报告 latent cosine、latent Spearman、norm ratio、cytokine ranking 和 donor bootstrap CI。

只有 latent gate 通过后，才评价 18,308 gene decoder 输出；gene-level 结果仍须单独通过 decoder calibration、missing-gene 和 Parse held-out stress test。

### 5.7 ST+SE 通过门槛

| Gate | 建议要求 |
|---|---|
| Domain separability | 对齐后 AUROC 明显下降，但不能以牺牲 biology 换取。 |
| Cell-type preservation | macro-F1 至少保留 raw SE 的 95%。 |
| Donor geometry | pairwise-distance correlation >= 0.9。 |
| Disease direction | managed-healthy latent cosine/correlation >= 0.9。 |
| Parse real perturbation stress | cytokine rank Spearman >= 0.9。 |
| State stability | median predicted-delta cosine 相对原始下降 <= 0.1。 |
| External replication | Cohort 4 同方向复现。 |
| Leakage | adapter 完全未使用 managed/flare 与 Cohort 4。 |

以上数值是内部安全线。若 domain AUROC 下降但 cell type、donor 或 disease gate 失败，应判定为 overcorrection，而不是成功。

## 6. 总体优先级

### P0：立即执行，决定项目主要结论

| 顺序 | 工作 | 模型 | 原因 | 预期产物 |
|---:|---|---|---|---|
| 1 | C2/C4 donor-level raw-count pseudobulk disease signature | 共用 | 后续所有疾病关联的统计基础。 | 每个 cell type 的 logFC、SE、FDR、covariate/QC。 |
| 2 | Parse real / State pred / SLE disease 三方 delta transfer | ST+HVG | 风险最低，能直接回答虚拟筛选是否减少实验搜索空间。 | cytokine 排名、bootstrap CI、signed recovery、pathway NES。 |
| 3 | 冻结 C2 规则并在 C4 复现 | ST+HVG | 防止在已知 IFN 信号上反复调参。 | discovery-replication 报告。 |
| 4 | 固定 SE 编码契约并编码平衡审计集 | ST+SE | 先确认输入到底是什么，避免错误适配。 | manifest、hash、2058 维审计 AnnData。 |
| 5 | Raw SE embedding audit | ST+SE | 决定是否需要任何 adapter。 | domain/cell type/donor/cohort/disease 五类审计结果。 |

### P1：P0 结果合格后执行

| 顺序 | 工作 | 模型 | 进入条件 |
|---:|---|---|---|
| 6 | Dataset-component 四方案消融 | ST+SE | Raw SE 仍有明显 domain signal。 |
| 7 | Parse PBS prototype retrieval | ST+SE | Cell type 与 donor geometry 在 raw/消融 embedding 中可靠。 |
| 8 | Latent cytokine ranking 与 C4 复现 | ST+SE | Retrieval 在 Parse held-out stress 中稳定。 |
| 9 | ST+HVG 与 ST+SE 排名增益比较 | 两者 | 两条路线使用同一 SLE disease signature 和同一候选 cytokine 集。 |

### P2：仅在检索不足且 gate 可定义时执行

| 顺序 | 工作 | 风险 |
|---:|---|---|
| 10 | Technical-replicate nuisance subspace | 依赖重复样本 metadata 是否足以定义纯技术对。 |
| 11 | PCA100 + shrinkage CORAL | 可能保持二阶统计但破坏疾病/干预方向。 |
| 12 | Residual MMD adapter | 参数选择容易隐式使用疾病信号。 |
| 13 | scArches-style mapping | 工程量大，且 latent 不能直接替代 State `X_state`。 |

### P3：真正提升外部可信度的数据工作

最有价值的补充不是更多 observational SLE cells，而是同平台小规模校准实验：

```text
healthy/SLE PBMC
x PBS
x IFN-alpha
x IFN-beta
x BAFF
x 1-2 negative cytokines
x multiple donors
```

该数据可直接验证外部 cytokine delta、校准 adapter，并区分平台偏移与疾病生物学。没有这类数据时，患者级 gene/distribution simulation 应保持为探索目标。

## 7. 决策树与停止规则

```text
先完成 SLE donor-level disease signature
|
+-- ST+HVG delta transfer 是否在 C4 复现？
|   +-- 是：形成 cytokine/pathway prioritization 主结果
|   +-- 否：结论限制为 C2 探索性关联，不再强化 gene-space Anchor
|
+-- Raw SE audit 是否同时保留 cell type、donor、disease？
    +-- 否：停止直接 ST+SE 外部输入，只保留 Parse reference retrieval
    +-- 是：进入 dataset-component ablation
          |
          +-- 消融是否通过 Parse/State stress？
              +-- 是：比较 full 与 component-adjusted retrieval/ranking
              +-- 否：回到 full SE reference retrieval
                    |
                    +-- retrieval 是否稳定？
                        +-- 是：做 latent cytokine ranking 和 C4 replication
                        +-- 否：仅此时考虑 CORAL/residual adapter
```

任何方法只要出现以下情况之一，应停止进入正式预测：

- 使用 managed/flare 后才获得较好参数；
- domain mixing 改善但 cell-type/donor/disease preservation 失败；
- Parse 真实 delta 保留但冻结 State predicted delta 明显改变；
- 结论只在 C2 或单一 donor 成立；
- 不同坐标系下的 cosine 被混入同一模型排行榜。

## 8. 建议的近期执行顺序

### 第一周

1. 锁定 C2/C4 donor 与 covariate 表，检查 disease、cohort、age、sex、ancestry、medication 的共线性和缺失。
2. 按 cell type 生成 raw-count pseudobulk，并分别拟合 C2、C4 disease effect。
3. 整理 Parse real 与 State predicted held-out donor cytokine delta。
4. 完成 ST+HVG 三方 delta、pathway 和 cytokine ranking。

### 第二周

1. 冻结 C2 的 gene universe、K 值、pathway library 和 ranking 规则，在 C4 复现。
2. 使用同一 SE checkpoint 编码平衡抽样审计集，先控制每个 donor × cell type 的细胞权重。
3. 完成 raw 2058、前 2048 和后 10 维分别的 domain/cell-type/donor/cohort audit。
4. 根据 gate 决定是否进入组件消融与 reference retrieval。

### 后续

只有 reference retrieval 无法满足需求且 raw SE biology gate 合格时，才依次尝试 nuisance removal、CORAL 和 residual adapter。所有方法统一使用 Parse held-out stress 与 Cohort 4 replication，不再以“映射后均值 Pearson 很高”作为成功标准。

## 9. 推荐最终项目表述

当前可形成的稳健结论是：

> Science SLE 与 Parse-PBMC 存在强输入域差异，ST+HVG 的患者绝对表达直接预测未通过外部兼容性验证。后续主路线应转为 donor-level disease signature 与 Parse/State cytokine delta 的跨数据集机制转移；ST+SE 则先用于细胞状态匹配、参考检索和 latent-level cytokine ranking。只有在独立 cohort 和真实外部 perturbation 数据中通过验证后，才升级为患者级全转录组虚拟响应。

## 10. 相关本地记录

- 当前数据处理与分析总览：`/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_State_data_processing_analysis_status_report_20260901_zh.md`
- Delta-signature 后续记录：`/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm/DELTA_SIGNATURE_TRANSFER_FUTURE_ANALYSIS_20260901_zh.md`
- Failed-gate 敏感性审计：`/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm/c2_managed_vs_healthy/failed_gate_sensitivity/ST_HVG_c2_failed_gate_sensitivity_audit_20260901_zh.md`
- ST+SE 训练配置：`/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k/config.yaml`
- SE 模型配置：`/data/zyfeng/State/models/SE-600M/config.yaml`

