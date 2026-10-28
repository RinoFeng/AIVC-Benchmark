# SLE 跨域 Mapping 与 State 预测测试综合报告

**资料截止：2026-10-09；本轮新增正式模型SLE90结果，见第18节。** 本报告整理已有实验，不重新训练模型或重新拟合 UMAP。重点是 scVI/scANVI/scArches、联合 reference 及真实扰动验证；早期 adapter 简述。原始图直接复用，另补 scANVI-State 90 因子评分分布图。

**阅读顺序：** 先读第1节结论；mapping重点读第7–11节；预测是否有效读第12–14节；最新正式全类型合同读第15节、完成后的结果读第18节。来源编号对应文末原始报告，文件与图的 SHA-256 见 `evidence_manifest.tsv`。

## 1. 核心结论

1. **Science SLE 与 Parse-PBMC 的差异不是简单的整体强度缩放。** 缺失基因、平台/样本处理、检测率、cohort和生物状态共同影响输入。增大抽样、增加基因及去除困难 donor 都未单独解决问题；现有资料不能把每一种来源做因果分解。
2. **早期表达/SE adapter 可以改变均值或局部结构，但未建立可靠的冻结 State 输入接口。** 高 Pearson、UMAP靠近、cell-type识别良好，都不等于扰动响应可迁移。
3. **scANVI 已取得真实但有限的进步。** 初版 scArches 因 encoder 没有可训练的 batch 通道，latent完全不动；donor-aware分支修复了这一点。joint reference进一步将C4跨域近邻从约0.00009提高到0.18492、标签转移F1从0.730提高到0.934，但高维域AUROC仍约1。
4. **不能把“AUROC未通过”理解为模型一定完全无用，也不能把“放宽AUROC门槛”当成验证成功。** 本项目已从单纯输入gate，推进到 Parse扰动保留和Kang实测响应验证；后者更直接检验预测用途。
5. **Kang上已有部分效应迁移，但 State 的额外价值有限且依赖细胞类型。** 新 scANVI 空间中，3000步小模型解码后cosine约0.618，而同decoder真实latent效应搬用已达0.616。延长到100k预算后选出的模型没有提升外部响应表现。
6. **SLE 90因子排名是疾病方向匹配，不是90因子预测准确率。** 旧gene-space结果偏IFN轴；六类scANVI pilot偏C3a/Leptin等，最新全类型分支又以IFN轴靠前（第18节），说明候选高度依赖表示。C2/C4排名相关很高，但多数预测distance gain仍为负，不能将名次解释为致病因果或阻断疗效。
7. **最新全类型reference、原规模150k State、Parse评估及SLE90预测均已完成。** 新模型Parse cosine=0.4456、gain=−0.0256，低于真实训练效应搬用基线；SLE结果仍为探索性，具体见第18节。旧六类Kang结果不可代替该新模型的外部验证。

### 1.1 当前能使用到什么程度

| 证据 | 当前判断 | 合理用途 |
|---|---|---|
| 数据/基因/身份审计 | 已完成多轮核查，部分临床身份仍不确定 | 固定可复现输入合同 |
| Parse内部扰动保留 | 多个scANVI分支通过其预设相对门槛 | 支持latent保留部分扰动结构 |
| Parse→SLE mapping | 局部改善，高维域差异仍大 | 方法比较与适用性诊断 |
| Kang实测IFN-β响应 | 部分方向与效应恢复；不全面超过基线 | 单干预、有限类型的外部迁移证据 |
| Science SLE 90因子排名 | 探索性，尚无逐因子干预真值 | 形成候选与对照假设，不发布药效结论 |
| 全类型原规模训练与SLE90预测 | 已完成，Parse未超强基线 | SLE候选探索；新模型外部干预验证未完成 |

## 2. 数据与分析对象

### 2.1 Science SLE 数据

Perez等，Science 2022，*Single-cell RNA-seq reveals cell type-specific molecular and genetic associations to lupus*，PMID35389781，DOI `10.1126/science.abf1970`。以下规模来自本地文件审计，而非将论文摘要数字直接当作当前输入。来源：[R01]。

| 项目 | 本地实际规模 |
|---|---:|
| 细胞 | 1,263,676 |
| 基因/Ensembl记录 | 30,172；唯一symbol 30,162 |
| 唯一donor / sample | 261 / 274 |
| Healthy | 486,418 cells，99 donors |
| Managed | 696,626 cells，146 donors |
| Flare | 55,120 cells，19 donors |
| Treated | 25,512 cells，10 donors |

不同状态可能重复出现同一患者，不能把状态行的donor相加作为唯一患者总数。Managed是临床受管理状态，不是健康；Flare是活动/发作状态；Treated是治疗后记录，不自动构成随机、配对的治疗对照。

原始文件 `X` 含缩放后的负数；需要counts的scVI/scANVI使用 `raw/X` 原始计数。旧State表达输入从counts重做指定归一化，不把已缩放X直接当作原始表达。

### 2.2 Cohort 不等于互相独立的病人群

| Processing cohort | Cells | 实验/组成特点 | 本项目主要用途 |
|---|---:|---|---|
| C1 | 175,273 | 未抗体染色；Healthy，47个donor出现记录 | Healthy域诊断/部分reference拟合 |
| C2 | 558,108 | 未抗体染色；Healthy22、Managed120 | Managed−Healthy发现 |
| C3 | 155,034 | Mux-AbSeq/CITE-seq、16抗体；Healthy18、Managed4、Flare19、Treated10 | Flare方向、低功效状态比较 |
| C4 | 375,261 | Mux-AbSeq/CITE-seq、99抗体；Healthy44、Managed52 | 冻结规则后的留出评估与敏感性 |

**上述人数是cohort内出现记录，不可直接相加。** 抗体面板差异是已记录的处理差异，不等于已经证明它独立造成RNA差异。C2与C4有26位Managed donor重叠；早期C2/C4相关性不能称独立患者复现。C4虽然常未进入拟合，但已被历史分析多次查看，也不能继续称“从未接触的外部盲测集”。临床ID跨表别名尚未全面验证。[R01][R24]

### 2.3 三代实验覆盖范围必须分开

| 阶段 | 细胞与类型范围 | 基因/latent | 不能混淆的地方 |
|---|---|---|---|
| 旧HVG/SE adapter | 主要六类；早期每donor×类型64/256上限，具体按manifest | HVG2000中SLE观测1840；SE生物2048+dataset10 | 小样本adapter不是全体99人全量拟合 |
| scVI/scANVI六类试验 | Parse291,600；SLE504,233；B Naive、CD4 Naive/Memory、CD14/16 Mono、NK | 2000HVG维度消融；后续1840/6000/17521；latent30–256 | 即使编码六类全部细胞，也不是全SLE/全Parse |
| 新正式全类型 | Parse9,697,974、18类；SLE1,263,676全部保留编码 | 严格无歧义交集17,517；latent128 | 独立新reference与原规模State，已完成；最新结果见第18节 |

旧17,521与新17,517来自不同基因审计合同，不能仅因都称“full overlap”就直接复用列索引或latent缓存。新方案保守注释对应990,014个SLE细胞，273,662保留Unknown；“全部编码”不代表全部类型已能安全送入State。[R25][R26]

## 3. 整个项目实际上在检验哪些问题

```text
输入是否正确
  -> 对照细胞能否映射到可用共同表示
  -> 细胞类型/供体结构/真实扰动是否保留
  -> 冻结或重训State是否改善未见患者的实测响应
  -> 是否可对Science SLE提出有依据的候选排序
```

这五步不是同一个任务。

- **Delta-signature transfer**：从Parse真实或Parse上的State预测得到cytokine效应，再与SLE疾病向量比较。没有把SLE Healthy送入State，不能称SLE直接预测。
- **旧State＋adapter**：将SLE Healthy变换后送入原冻结模型；该变换必须兼容旧模型和decoder。
- **新scANVI＋重训State**：重新学习reference表示，再在这个新空间训练State；不是给原SE模型直接换一个128维输入。
- **Harmony/BBKNN后验排名**：变的是既有预测后的比较坐标或图，不是新的State推理。
- **Kang实测验证**：有control和真实IFN-β响应，可直接检验效应预测；Science病例对照数据本身不提供这样的90因子真值。

### 3.1 统一解释指标，但不强行混合数值

设疾病向量 `d = mean(Managed或Flare) − mean(Healthy)`，预测效应 `p = f(Healthy,cytokine) − f(Healthy,PBS)`：

```text
cosine(p,d) = dot(p,d) / [norm(p) * norm(d)]
distance_gain = 1 - norm(d-p) / norm(d)
effect_norm_ratio = norm(p) / norm(d)
reversal_gain = 1 - norm(d+p) / norm(d)
```

正cosine只代表同方向，只有正distance gain才意味着在该坐标度量下误差小于不变化；负cosine也不自动意味着reverse gain为正。Disease delta是观察性病例对照差，不等于某种单因子刺激的真实效应。

**预测效应差分与绝对状态要分开：** `predicted IFNB − predicted PBS`可抵消基底偏差；`predicted IFNB − actual control`更直接暴露绝对状态失配。两者不能混报。

不同基因集合、归一化分母、latent scaler、decoder及donor聚合都会改变数值；本报告将Kang的1779HVG和5631观测基因分成两张表，不用latent cosine与gene-space cosine比“谁高谁好”。Top100/signed top100在这些迁移实验里是均值效应排名，不是FDR显著DEG precision。[R18][R20]

## 4. 旧表达与SE Adapter：方法和已有结果简述

### 4.1 ST+HVG 表达空间

| 方法 | 思路/简式 | 主要结果 | 风险及判定 |
|---|---|---|---|
| Unanchored | 合同归一化后直接输入 | Healthy/PBS profile r约0.335，norm ratio约2.08 | 原始域差异很大 |
| Mean-shift/位置尺度 | `x'=clip[x+α(μP−μS)]`；部分分支另逐基因缩放 | full shift r=0.998、norm=1.001，但最大截断9.48%，0/6通过 | 相近均值由拟合目标直接促成，不证明分布正确 |
| Detection-aware scaling | 仅对检测率/正值分布允许的基因缩放 | r=0.319，安全缩放15.35%基因，0截断 | 保守但改进有限，0/6通过 |
| Conservative hurdle | 只将部分非零值thinning成0；不补正值 | r约0.414、norm1.175、donor geometry0.945 | 删除信息不可逆，0/6通过 |
| Hurdle＋正值quantile | thinning后仅对正值单调分位映射 | r=0.459，norm0.826，geometry0.840 | 约23.48%基因映射，尾部/供体结构受影响 |
| PCA shift | Parse控制拟合低维PCA，仅平移其均值，保留正交残差 | r约0.917，domain AUROC1.0，最大截断19.6% | 低维均值相近不等于高维输入兼容 |
| PCA-CORAL | 低维协方差白化/着色并平移 | r约0.921，geometry0.811，截断22.4% | 可能改变协方差及真实生物变化 |

这些是各自历史合同的结果，不是统一重跑的排行榜。截断比例是落出合法表达范围后需截断的**细胞×基因条目比例**，不是“这么多细胞被删除”。[R01][R02]

PCA-CORAL可写为 `z'=(z−μS) CS^(-1/2) CP^(1/2)+μP`，实际实现有协方差收缩、低维限制及强度α。将结果逆变换回SLE尺度，不会自动恢复thinning、clip或非线性重排损失的信息。

### 4.2 ST+SE latent 空间

| 方法 | 思路 | 已有观察 |
|---|---|---|
| Raw SE | 使用冻结SE编码得到2058维 | 域内类型清楚，但Parse/SLE来源几乎完全可分 |
| Dataset-only | 只替换末尾10维dataset code | 不能解决前2048维生物latent的域差异 |
| Latent PCA shift/CORAL | 在latent低维子空间平移/协方差校正 | 类型F1可高，但domain AUROC仍约0.967–0.968 |
| Diagonal | 逐类型位置尺度，保守缩放范围 | C2 profile改善；C4仍高度可分，不是通用可靠分支 |
| Near-identity residual MLP | `T(z)=z+αg(z)`，限制偏离恒等变换 | 可以改善类型可读性，但未通过完整外部gate |
| 全量SE、多cohort diagonal | 全Healthy编码，donor等权拟合受约束统计量 | 扩大数据后均值距离变近，但并未建立可靠域兼容 |

新版多cohort diagonal的具体形式：

```text
s = clip(sd_Parse / sd_SLE, 0.5, 2)
T(z) = z + 0.25 * [(mu_Parse-mu_SLE) + (z-mu_SLE)*(s-1)]
```

只变前2048维，latent允许负值；0.25预先固定，不按疾病相似性选择。SE的负latent并不是表达负值，不应照搬表达clip规则。[R06]

![旧SE方法来源UMAP](figures/01_old_se_umap.png)

**图4-1怎么读：** 旧小样本诊断，每来源4 donors×6类×64=1536 cells。每种方法单独拟合UMAP，只能看各panel内部相对分离；不能比较不同panel轴的位置。图形靠近不能替代高维QC与功能测试。[R02]

### 4.3 扩大细胞数后的复查

全Healthy SE编码：SLE486,418×2058、Parse PBS629,701×2058。拟合仍限六类已核对类型，但使用符合划分的全部细胞：C2-only26,846、multi-cohort145,886、Parse校准313,883。Multi-cohort实际44–45位donor/类型；C4及留出身份全局排除。不是仅把旧64-cell adapter拿来画更多点。[R06]

![多cohort SE留出UMAP](figures/05_multicohort_se_umap.png)

**图4-2怎么读：** 留出展示共42,529 cells；其中包含验证身份在C1/C3的样本，不只C2/C4。UMAP展示仍抽样，拟合统计量不是展示上限。仍可见类型内来源差异。

真正调用旧ST+SE forward＋decoder的90因子stress：Parse输入变换前后delta cosine中位约0.93；SLE约0.73–0.79，幅度提高约1.31–1.34倍。部分类型/因子尾部cosine为负。C2/C4各3位Healthy donor的小型敏感性测试中，3分支×2cohort×90因子的540个汇总正向gain和反向gain均无正值。**拟合扩量、推理扩量和绘图扩量是三件事。**[R07][R28]

## 5. Harmony、BBKNN、Symphony：做了什么，没做什么

| 方法 | 实际输出 | 本项目已做 | 不能当成什么 |
|---|---|---|---|
| Harmony | 修正低维表示中的来源关联 | 控制组联合整合；既有预测的后验排序 | 不自动生成兼容原SE输入/decoder的映射 |
| BBKNN | 各batch平衡邻居图 | 控制组图整合、后验graph affinity排序 | 不输出可直接代替State表达输入的校正矩阵 |
| Symphony | 冻结reference后query低维映射 | Parse PBS reference，C2/C4 Healthy query QC | 尚未完成Symphony-State预测排序 |

### 5.1 全donor控制组诊断

Parse12 donor、SLE99唯一Healthy donor；每原始donor×类型上限500/100，取151,447 cells（81,724/69,723），共同1840HVG。所有类型进入图谱，但共同注释是粗标签；Unmatched不视为可信一一映射。Harmony/BBKNN用同批细胞，各自UMAP；这个联合图谱含全部展示donor，是描述性整合，不是独立query验证。[R04]

| 方法 | 不加权跨域邻居比例 | connectivity加权跨域比例 | 粗类型邻域纯度 |
|---|---:|---:|---:|
| 未校正 | 0.0143% | 0.0147% | 89.28% |
| Harmony | 0.1995% | 0.1965% | 89.23% |
| BBKNN | 52.63% | 0.0409% | 64.77% |

BBKNN的52.63%很大程度由每来源固定邻居数决定，并不是52.63%的细胞成功对齐；跨域边权很低。以上不是统一方法排行榜。

![全donor Harmony](figures/02_all_donor_harmony.png)

![全donor BBKNN](figures/03_all_donor_bbknn.png)

**图5-1/5-2怎么读：** 检查每张内部来源、类型及cohort分离；坐标不跨图比较。BBKNN有跨域连边，并不强制使UMAP中来源完全重叠，也不证明响应保留。

### 5.2 Symphony和后验排名

Symphony：Parse reference2688 cells、每query cohort1920 cells，64/层。C4 cross-domain KNN从0.043升至0.146、类型纯度0.858，但domain AUROC仍1.0，类型transfer F1仅0.573；C2同样未通过。这里只做mapping QC，没有新State预测。[R03]

![Symphony C4 mapping](figures/04_symphony_c4.png)

Harmony/BBKNN后验排序确实执行过，但没有重跑State。Harmony把真实Managed centroid也纳入联合校正，存在目标几何泄漏；BBKNN是图亲和分数且覆盖不全。与原排序Spearman：Harmony为0.645/0.687/0.899，BBKNN为0.205/0.053/0.795（HVG C2、SE C2、SE C4）。只用于敏感性，不能提升主结论的可信等级。[R03]

### 5.3 Gate 是否过严

旧AUROC≤0.70、profile r≥0.80、clip≤1%是本项目经验规则，不是scIB通用标准。Parse内部本身可分：同口径例子AUROC约0.739；另一个旧流程为HVG0.767、SE0.792。不同抽样和分类器口径不应混设门槛。[R05][R23]

scIB风格补充诊断：Harmony batch ASW约0.488，高于未校正0.386；BBKNN无校正embedding，不填其embedding ASW。建议同时检查数值/身份硬错误、局部与全局整合、生物信号及功能迁移。**不要求域AUROC必须降到0.5，也不事后调门槛让某个结果通过。** 后续各版本的0.98/0.85阈值是不同冻结合同，不能混成同一排行榜。

## 6. 旧90因子、Delta Transfer与患者异质性

### 6.1 Parse–State–SLE三方delta transfer

三方分析已完成。State在Parse中恢复cytokine效应及其对SLE方向的排序：相对Parse真实排序的Spearman中位0.776，高于perturbation-mean的0.413；C2/C4排序中位相关0.951。但**输入并不是SLE Healthy**，这不能证明State读懂患者状态，是reference signature检索证据。[R22]

### 6.2 SLE直接输入后的90因子

旧11个面板（HVG C2三方法、SE C2四方法、SE C4四方法）均为failed-gate sensitivity。每面板5 donors×6类型×90因子。输入路径错误导致旧HVG PCA分支误用unanchored的结果已废弃；本报告引用修复后结果。[R02][R23]

![旧90因子绝对评分分布](figures/06_old90_scores.png)

主要数值：各面板cosine中位约−0.044至−0.015，最大cosine约0.103–0.207；**990个面板×因子汇总中没有正distance gain**。共同靠前有IFN-beta、IL-15、IFN-omega、IL-1-alpha、IFN-alpha1、IFN-gamma等，但不是成功模拟病例状态。

![旧90因子排名稳定性](figures/07_old90_stability.png)

同adapter的SE C2/C4相关0.974–0.981；不同模型表示约0.36–0.71。排名可重复不等于准确。最初12因子是Parse库中的SLE相关机制、IFN参照和比较因子，并非Science论文逐个验证过的12种因子；后续扩展到库内90种。[R01][R02]

### 6.3 C3 Flare与跨cohort稳定性

C3 Healthy18、Flare19，使用donor级Flare−Healthy，另做年龄/性别/ancestry调整。6类中CD14 Mono有611个FDR显著基因；这不是把55,120个Flare细胞当作独立患者。C3 adapter仅看Healthy/PBS，但仍未通过完整gate。IFN轴再次靠前，各分支最佳疾病gain及reverse gain仍负。Managed4人的比较和Flare→Treated探索已做，统计功效不足，不升级为治疗证据。[R23]

### 6.4 Managed患者排名、聚类与临床meta

保留群体共识为主，新增患者级排名。IFN-beta在C2/C4患者中的中位名次为2.5/9.5，进入Top10比例为70.8%/50.0%，显示总体方向不能代表每位患者。[R02]

[Managed探索性分组](../../../../docs/local_only_research_sources.md#source-09ee728a6a0fd5bc)

C2真实疾病signature聚类得到S1/S2/S3（23/34/57人），这是无临床命名的探索性分组。silhouette仅0.179；C4对应16/28/4人，S3很小。不能把“S1/S2/S3”写成已验证SLE亚型。

临床TSV精确覆盖146位Managed。C2 120人发现：SLEDAI、anti-dsDNA、肾脏受累分别9/10/6个FDR≤0.05的因子；排除C2重叠后的C4 26人中，按预设同方向＋nominal p<0.05规则，**支持性复现为0项**。含重叠者的C4有5项支持但不独立。用药缺失和对照组极少，不能解释药效。[R24]

[临床独立复现](../../../../docs/local_only_research_sources.md#source-4170d878b6cda902)

## 7. scVI/scANVI/scArches：表示替换与mapping机制

scVI以原始counts建立负二项等计数生成模型，学习latent `z`，batch通常进入条件重建模型；scANVI加入已知细胞类型的半监督约束。scArches在本项目中是冻结reference后扩展query batch、受限更新参数的策略，不是“另一个encoder名称”。

```text
Parse reference counts -> shared encoder -> z_reference
SLE Healthy counts -> query adaptation -> z_healthy
冻结参数后 -> 编码Managed/Flare/Treated
在同一新latent上：Parse训练State -> SLE control -> cytokine/PBS预测差分
```

核心要求：基因身份/顺序及counts一致；Disease不拟合adapter；训练State不能直接复用原SE输入权重。只有decoder变了而encoder输出不变时，query重建loss降低并不意味着State看到的latent已对齐。

### 7.1 初始维度与扰动保留

六类Parse、2000HVG，比较scVI/scANVI的30/64/128/256维。内部指标不是State预测，而是**真实扰动编码后**，held-out donor delta能否检索训练donor的90种cytokine原型；同时评估gene-space扰动几何与强度排序的保留。[R08]

| 表示 | Test Top1 | Test Top5 | Geometry ρ | Effect norm ρ | 类型F1 |
|---|---:|---:|---:|---:|---:|
| gene space | 0.1711 | 0.3515 | 不适用 | 不适用 | 不适用 |
| scVI-64 | 0.1495 | 0.3286 | 0.7939 | 0.8793 | 0.9352 |
| scANVI-30 | 0.1099 | 0.2613 | 0.8266 | 0.8886 | 0.9467 |
| scANVI-128 | 0.1223 | 0.2637 | 0.8295 | 0.8875 | 0.9448 |
| scANVI-256 | 0.1229 | 0.2594 | 0.8274 | 0.8875 | 0.9446 |

scVI-64被用作后续主映射分支，scANVI-30/128作监督敏感性。30维在scANVI族内的validation选择并不代表所有模型中整体最优；增加维数也没有自动提升cytokine检索。scANVI较好保留类型，而某些类型内部变化可能被监督压缩，需要独立检验。

### 7.2 初版Healthy-only scArches：latent不动

三分支映射前后latent逐元素完全相同（最大变化=0）。当时reference只有`Parse`一个batch，默认encoder未编码batch covariate；冻结query surgery没有可训练的encoder通道，仅query decoder侧可变。此为**该实现合同的失败**，不是scArches理论上无法mapping。[R09]

| 分支 | 每域QC细胞 | Domain AUROC | 跨域KNN | Label F1 | Before→after |
|---|---:|---:|---:|---:|---|
| scVI-64 | 18,224 | 1.0 | 0.0045 | 0.1899 | 完全相同 |
| scANVI-30 | 18,224 | 1.0 | 0.0003 | 0.3064 | 完全相同 |
| scANVI-128 | 18,224 | 1.0 | 0.0002 | 0.6598 | 完全相同 |

![初版scANVI128 mapping](figures/08_initial_scanvi_umap.png)

**图7-1怎么读：** 同一branch固定UMAP基底，Healthy用于拟合，疾病仅transform；前后位置相同首先由latent本身未变化解释，不应美化为“已保持生物结构且完成对齐”。当时没有继续State预测。

## 8. Donor-aware Reference、Query优化与Nested CV

### 8.1 Parse内部pseudo-query

改为`batch_key=donor`，encoder显式读取donor covariate；每个留出donor只用PBS适配，cytokine细胞不参与。8训练donor、Donor1 validation、Donor3/4/6 test；参考训练147,389 cells，每个query适配1536 PBS。scVI-64与scANVI-128均实际移动latent，中位L2约1.04与0.71–0.92。[R10]

| scANVI-128 donor | Domain AUROC | Cross-KNN | 类型F1 | 原合同结果 |
|---|---:|---:|---:|---|
| Donor1 | 0.9854 | 0.2477 | 0.9590 | 不通过 |
| Donor3 | 0.9928 | 0.1060 | 0.9642 | 不通过 |
| Donor4 | 0.9867 | 0.2362 | 0.9609 | 通过其确认合同 |
| Donor6 | 0.9723 | 0.3150 | 0.9583 | 通过 |

表中各donor门槛含validation相对规则，不能以单一0.98反推所有行的判定。整体按全部留出donor要求仍NO-GO。类型和扰动几何保留较好，不等于donor/domain方向已消失。

![donor-aware内部mapping](figures/09_donoraware_mapping.png)

### 8.2 仅Donor1优化query合同

11个epochs/lr/BN配置，冻结5epochs、lr1e-4、encoder BN允许更新。Donor1相比no-adapt AUROC只改善约0.00004，latent中位移动0.0191，不能称强对齐。冻结后Donor3 AUROC0.9921、Cross-KNN0.0779仍失败，Donor4/6通过。重复观察过的测试donor只称冻结确认，不称全新盲测。[R11]

### 8.3 Donor-adversarial与nested CV

4fold，每fold8train+1validation+3outer；比较普通与donor-adversarial objective及query合同。3个未阻断fold选择adversarial但优势很小，普通模型也通过相同内层门槛。实际读取9个outer donor，8通过、Donor3失败；fold2内层失败导致Donor2/6/10未读。**这是8/9已评估通过，不是11/12或12/12通过。**[R12]

![nested donor CV](figures/10_nested_cv.png)

### 8.4 排除Donor3的敏感性

在单独探索分支排除Donor3，不能回写改变主分析NO-GO。SLE全部Healthy的F1从0.575升至0.660，但AUROC仍1.0，Cross-KNN约0.000047；同类域中心距离约7.78，而donor或cohort离散度约0.56–0.64。该几何比值不是可加和方差分解，但不支持“主要只是一个困难Parse donor”的解释。[R13]

![排除Donor3后的UMAP](figures/11_donor3_excluded_umap.png)

**图8-2怎么读：** adapter有约1.04的latent移动，但位移朝向Parse中心的cosine仅约0.036；只有34.2%的donor×类型中心更近。UMAP前后相似不再是参数未变，而是变化并未沿所需跨域方向发生。补测未读的donor也出现Donor2相对geometry门槛失败，因此排除Donor3并未让整个协议自动通过。

## 9. 从Observed-HVG扩展到全部Overlap基因

### 9.1 合同与Parse内部保留

三分支使用相同六类细胞：Parse 291,600 cells、SLE 504,233 cells，latent均128维，scVI训练100 epochs、scANVI训练30 epochs。6,000 balanced genes仅由Parse训练PBS和C1–C3 Healthy选取，不使用Disease或C4。分别使用1840 observed-HVG、6000 balanced genes及17,521 full-overlap genes。[R14]

| Gene space | Parse Top-5检索 | MRR | 扰动几何相关 | 效应norm相关 | 类型F1 | 内部gate |
|---|---:|---:|---:|---:|---:|---|
| 1840 observed-HVG | 0.274 | 0.208 | 0.826 | 0.890 | 0.946 | 通过 |
| 6000 balanced | 0.327 | 0.246 | 0.792 | 0.883 | 0.947 | 通过 |
| 17,521 overlap | 0.381 | 0.287 | 0.778 | 0.863 | 0.947 | 通过 |

这里“norm相关”不是预测/真实norm比值。内部gate参考历史2000-HVG scANVI-128的保留水平，不能解释为已证明临床泛化。增加基因改善扰动身份检索，但几何保留并非每项单调提高。

### 9.2 SLE映射：确实发生变化，但跨域仍明显

C1–C3 Healthy用于query适配，15 epochs、lr=1e-4，限制更新范围；随后冻结编码C4与Disease。应读取` sle_mapping_shared_encoder/ `对应结果；旧` sle_mapping/ `中曾出现latent完全不变的no-op，不能把旧目录当成功适配。

| Gene space | C4 latent中位移动 | AUROC前→后 | Cross-KNN前→后 | 类型F1前→后 | 同类型域中心距离前→后 |
|---|---:|---|---|---|---|
| 1840 | 1.214 | 1.000→1.000 | 0.00042→0.00027 | 0.649→0.649 | 8.084→8.459 |
| 6000 | 2.147 | 1.000→1.000 | 0.00051→0.00009 | 0.613→0.730 | 7.390→8.277 |
| 17,521 | 2.534 | 1.000→1.000 | 0.00028→0.00016 | 0.258→0.647 | 8.641→9.407 |

**结论：不是2000 HVG太少这一个原因。** 大基因空间改善部分类型识别，但未改善域混合及中心距离。三个分支均未通过当时冻结的C4合同；失败不只来自AUROC门槛，也包括混合、类型识别或距离等项。

![三种基因空间mapping的domain UMAP](figures/12_gene_space_umap_domain.png)

![三种基因空间mapping的cell-type UMAP](figures/13_gene_space_umap_celltype.png)

**图9怎么读：** 每种gene space内部使用相同的before/after细胞，Parse/C4每类每域最多1000 cells，同一行联合拟合UMAP。同行可比较位移；不同行单独拟合，不可比较坐标轴绝对位置。图示六类细胞，不能外推到全部类型。

## 10. Joint Reference：让SLE Healthy参与建立新空间

不再只将SLE塞入旧Parse latent，而是重新训练同时覆盖两域的新encoder。6000 genes、128维，C4和Disease不参与；SLE仅C1–C3 Healthy。[R15]

| Reference设计 | Parse拟合细胞 | SLE Healthy拟合细胞 | 范围 |
|---|---:|---:|---|
| Control-only joint | 12,080 PBS | 36,240 | 58 Healthy donors，六类细胞 |
| All-perturbation joint | 147,389 | 116,372 | 保留Parse训练扰动、58 Healthy donors |

两者都是**新reference重训**，不是在原SE上增加一个无需重新训练State的adapter。

| 分支 | Parse Top-5 | MRR | 几何相关 | norm相关 | 类型F1 |
|---|---:|---:|---:|---:|---:|
| Parse-only 6k | 0.3267 | 0.2461 | 0.7924 | 0.8827 | 0.9473 |
| Control-only joint | 0.2458 | 0.1858 | 0.8120 | 0.8897 | 0.9457 |
| All-perturbation joint | 0.3311 | 0.2531 | 0.7726 | 0.8761 | 0.9455 |

Control-only虽然通过当时内部最低门槛，但检索能力明显低于保留扰动的reference；不能只因其UMAP好看而优先。

| C4评估 | Donor-CV domain AUROC | Cross-KNN | 类型F1 | 类型纯度 |
|---|---:|---:|---:|---:|
| Parse-only + query mapping | 1.00000 | 0.00009 | 0.7304 | 0.9193 |
| Control-only joint | 0.99979 | 0.09702 | 0.9383 | 0.9360 |
| All-perturbation joint | 0.99998 | 0.18492 | 0.9337 | 0.9317 |

**真正的改善：** 同类细胞能在局部邻域更好接近，类型身份保留明显改善。**仍未解决：** 高维域分类器仍近乎完全区分Parse/SLE。类型对齐和彻底消除域差异是两件事；AUROC不通过也不能单独证明所有功能预测都无效，需要真实扰动测试。

![joint reference的UMAP](figures/14_joint_reference_umap.png)

**图10怎么读：** 两个reference分别拟合UMAP；各行的domain/type着色对应相同坐标。不比较跨行轴位置。此图仍是六类pilot，并非后文全类型正式训练的新结果。

## 11. 针对残余域差异的条件对抗Objective

为避免直接消除cell-type信号，域分类器同时读取latent和类型。固定六类，每类每域9000细胞，即Parse/SLE各54,000；SLE为58 Healthy donors，不使用C4/Disease；从all-perturbation joint初始化再训练30 epochs。[R16]

训练思路简写为：

```text
域分类器：识别 D(stop_gradient(z), cell_type) 属于 Parse 还是 SLE
encoder：保留 scANVI 重建/类型目标，同时使同类型内的域识别更困难
L_encoder = L_scANVI + lambda * CE(D(z, cell_type), flipped_domain)
```

代码使用显式的自定义对抗training plan，并检查非零adversarial loss；不能仅因为传入一个`adversarial_classifier=True`就认为对抗项已执行。比较lambda=1和5，仅用Parse validation与C1–C3选择lambda=1，再冻结确认C4。

| C4 | AUROC | Cross-KNN | 类型F1 | 类型纯度 |
|---|---:|---:|---:|---:|
| 原all-pert joint | 0.99998 | 0.18492 | 0.93369 | 0.93165 |
| 条件对抗lambda=1 | 0.99990 | 0.20206 | 0.92738 | 0.92270 |

Parse Top-5=0.3502、MRR=0.2651，内部五项保留指标通过。局部混合略增，但类型指标略降；各类型内C4 AUROC仍0.99867–0.99986，故残差不能只用两域类型比例不同解释。

![条件对抗后的高维domain诊断](figures/15_conditional_domain.png)

**判断：** 该分支没有达到可靠跨域消除的证据标准，也没有因为拟合更复杂就获得更强临床可信度。后续State探索主要使用另行明确的joint-reference合同，不把这里的NO-GO改写成通过。

## 12. Kang IFN-beta：用真实扰动响应检验迁移

### 12.1 为什么增加这个测试

SLE观察性Healthy/Disease数据没有“给同一个患者施加某个cytokine”的真值。Kang提供8名lupus患者PBMC的未刺激和IFN-beta刺激数据，因此可以直接测试预测方向与幅度，而非只看是否更像疾病。[R20]

最初与Parse标签兼容的三类为CD14 Mono、CD16 Mono、NK，共8977 cells：4440 control、4537 stimulated。24个患者×类型组合，主分析23个；NK某donor control仅19 cells，单独标记。**Control是患者未刺激细胞，不是健康人。**

旧State测试：输入按原模型合同处理，主评分在1779个可观测HVG上；SE先输出protein空间再限制同一评分基因。每个control细胞参与，集合最多256 cells不是每个donor只取256。比较不变化、Parse真实同类IFNB效应、读取患者control的State预测。Parse效应参考取Donor3/4/6，故不是“只用训练donor的效应库”。

### 12.2 原State及adapter结果

先对donor内部类型平均，再对8 donor宏平均：

| 方法 | Delta cosine | Distance gain | 效应norm比 | Signed top100 |
|---|---:|---:|---:|---:|
| Parse真实效应直接搬用 | 0.3711 | 0.0682 | 0.3420 | 0.2687 |
| 原ST+HVG | 0.1802 | -0.0850 | 0.6219 | 0.2875 |
| 原ST+SE | 0.4360 | 0.0511 | 0.7121 | 0.2996 |
| Parse效应搬用，非负约束版本 | 0.4199 | 0.0831 | 0.3020 | 0.3210 |

![Kang旧模型迁移结果](figures/16_kang_old_models.png)

ST+SE方向优于直接搬用，但distance gain未超过该基线；不同类型并不一致，CD14表现较好，NK的SE gain为负。患者中心化后的cosine约ST+HVG -0.007、ST+SE 0.0246，尚不能证明捕捉了个体特异响应。绝对预测状态相对真实control的distance gain也为负，提示预测PBS误差不能忽视。

随后按8-fold leave-one-donor-out，仅用其他7人的control拟合adapter，参考端使用Parse PBS；不使用刺激真值拟合。该探索发生在看过前轮结果之后，不称全新盲测。[R21]

| Adapter敏感性 | Cosine | Distance gain | 主要风险 |
|---|---:|---:|---|
| HVG PCA-CORAL，alpha=1 | 0.5228 | 0.0602 | 输入负值截断平均约33–34%，最高37.4% |
| SE diagonal，alpha=1 | 0.1948 | -0.0091 | 强校正反而削弱响应 |
| SE弱CORAL | 0.4346 | 0.0553 | 相比unanchored提升很小 |

![Kang adapter结果](figures/17_kang_adapters.png)

HVG方向提高不等于得到安全adapter：其幅度指标仍未超越强搬用基线，且截断严重。数据对齐方法在SLE上的排名稳定，不能代替Kang的真实响应验证。Kang donor字符串与Science元数据存在部分相同ID，但不能据字符串认定同一个人；预训练是否包含Kang也未得到完整排除，需保留来源风险。

## 13. 换成scANVI Latent后重新训练State

### 13.1 两轮紧凑模型到底测试了什么

冻结6000 balanced-gene、128维all-perturbation joint reference，**重新训练State**；不是把新latent输入原SE权重。Reference内部gate通过，但C4域gate未通过，因此这是显式标注的迁移探索。[R17][R18][R19]

| 项目 | 3k pilot | 100k预算测试 |
|---|---|---|
| Reference / gene space | 相同冻结joint 6k / latent128 | 同左 |
| Parse范围 | 六类型291,600 cells，训练147,389 | 同左 |
| State结构 | 4层、hidden256、batch8、set32 | 同左 |
| 训练预算 | 3000 steps | 100,000 steps |
| 选定checkpoint | step2750 | step7000 |
| Validation覆盖 | 128 groups | 全546 groups |

两轮validation覆盖也不同，**不是仅改变步数的严格消融**。100k训练预算不代表用最终100000步权重预测。潜变量有正负，输出激活使用Identity；标准化器只用Parse训练latent拟合。六类、小模型和集合32是pilot限制，不应表述成充分利用了全部Parse。

### 13.2 Kang：必须使用同decoder的强基线

新分支评分在5631个可观测基因上，输入6000基因中369缺失按合同补零。不能将本表数值与上一节1779-HVG分数直接比较。共同decoder使用SLE batch与固定library size，比较如下：

| 方法（相同5631评分基因） | Cosine | Distance gain | Signed top100 |
|---|---:|---:|---:|
| Parse真实表达delta直接搬用 | 0.5193 | -0.0285 | 0.3433 |
| Parse真实latent delta搬用 + 同decoder | 0.6164 | 0.1894 | 0.3992 |
| State 3k所选checkpoint | 0.6177 | 0.1986 | 0.4008 |
| State 100k预算所选checkpoint | 0.5653 | 0.1371 | 0.3700 |

![scANVI-State的Kang测试](figures/18_kang_scanvi.png)

3k相对同decoder基线，cosine仅+0.0013，donor bootstrap CI约[-0.0052, 0.0077]；distance gain +0.0092，CI约[0.0026, 0.0152]。只有8 donors、探索性比较且未作完整多重校正，应称**小幅增益而非明显超过基线**。表达空间的优势部分来自共同decoder，而非全部来自State。

latent空间中，基线gain=0.1024，3k State=0.0892，100k预算State=0.0561。绝对表达状态预测gain仍明显为负（约-1.0677、-1.1368），说明“预测IFNB减预测PBS”可能抵消共同偏差，但不证明绝对状态可靠。

![100k预算训练与结果](figures/20_scanvi_state_100k.png)

**结论：** 新空间使部分表达delta指标可用，但尚无强证据表明State比同空间的真实效应搬用更具个体化优势。增加训练预算没有在已选checkpoint上带来更好Kang表现；不能因此推断原规模模型一定无效，也不能把小模型探索当正式充分训练。

## 14. 新空间下90 Cytokine的SLE排名

### 14.1 排名目标与分数空间

新scANVI-State将Healthy预测扰动delta与Managed−Healthy disease delta比较，评分在**固定训练标准化后的128维latent**。这与旧ST+HVG/SE的基因空间cosine不是同一种几何，数值大小不可直接横比。

正cosine代表与疾病方向相似；正distance gain还要求该预测幅度能让Healthy更接近Disease。它筛选的是“疾病模拟候选”，不是自动认定阻断该因子能治疗疾病。负方向也不能直接称有效逆转药物，因为模型并未获得疾病细胞真实给药后的验证。

| 结果 | C2 top3 | C4 top3 | C2/C4 rank Spearman | 正gain因子数 C2 / C4 |
|---|---|---|---:|---:|
| 3k pilot | C3a、Leptin、IL-16 | C3a、Leptin、IFN-lambda3 | 0.9922 | 9 / 6 |
| 100k预算所选checkpoint | C3a、Leptin、IL-34 | C3a、Leptin、IL-34 | 0.9854 | 4 / 3 |

100k相对3k的90因子排序相关，C2约0.9199、C4约0.9182；与旧基因空间排名相关仅约0.36–0.46。旧结果IFN轴靠前，新latent空间C3a/Leptin靠前，说明候选对reference、评分空间和训练合同存在实质敏感性。

![新scANVI-State的90因子分数分布与跨cohort稳定性](figures/23_scanvi_state_score_distributions.png)

**图14怎么读：** 上排分别展示cosine与distance gain的90因子分布；下排每点一个因子，横纵轴为C2/C4 cosine。分布点不是90个独立患者重复，不能据此做患者层面的显著性检验。跨cohort一致也可能反映共同疾病轴或模型共享响应，不能单独证明个体化预测准确。

原pilot汇总图保留供溯源：

![3k pilot原始汇总](figures/19_scanvi_state_pilot.png)

**临床解读边界：** 不用新排名推翻已知IFN生物学，也不据新latent的第一名宣布新靶点。当前可报告的是“多个分析合同生成了待验证候选，候选排序对方法敏感”；尚不能给出经过功能验证的SLE靶点优先级。

## 15. 最新全类型、原规模正式实验合同与历史进度

**更新：以下15.2保留上午历史快照；正式训练及SLE预测现已完成，请以第18节为准。**

### 15.1 与此前pilot的区别

此轮不是把六类pilot改名，而是重新准备reference和State输入。[R25][R26]

| 项目 | 正式合同 |
|---|---|
| 基因 | 17,517个无歧义共同基因；与旧17,521合同略有不同，不能混用缓存 |
| Parse审计总量 | 9,697,974 cells、18 types |
| Parse训练部分 | 8 donors、6,182,854 cells |
| SLE审计总量 | 1,263,676 cells |
| Reference拟合SLE | C1–C3 Healthy 316,021 cells、55 donors；排除C4身份重叠及歧义 |
| Reference总拟合池 | 6,498,875 cells；自然细胞比例约95%来自Parse |
| Reference配置 | scVI/scANVI latent128、hidden256、2 layers、NB；100/30 epochs |
| 抽样 | 不设置每stratum固定cap；不使用默认的label下采样 |
| SLE类型合同 | 990,014 cells可按当前规则映射；273,662标记unknown，不强行归类 |
| State计划 | 8 layers、hidden768、12 heads、MLP ratio4、set512、有效batch32、150k steps |
| 数据读取 | 排序后latent读取，训练覆盖全部合格Parse条件；非旧六类小模型 |

5%的reference验证集是在domain/donor/type/condition内分层留细胞，不等于独立donor泛化验证。SLE标签对应是当前映射合同，不等于每个细胞都获得了人工确认的真实标签。

### 15.2 截至2026-10-09 09:42日志快照

- scVI reference已完成。
- scANVI首次训练在epoch9、step105700附近出现NaN；恢复自有限值checkpoint epoch2、step36168。
- 修复包括lr从1e-3降到1e-4、gradient clipping=10、FP32和输入/loss/梯度有限性检查；独立保存恢复checkpoint。[R27]
- 最新日志仍推进至`reference epoch=8 step=91500`，尚未到原失败步数，不能宣称故障已经长期消除。
- 新scANVI完成、全量编码、QC、原规模State训练以及后续预测尚无本报告可用的完成证据。**不存在可替代本报告旧图的正式全类型新UMAP或90因子排名。**

当前日志：

```text
/data/zyfeng/State/Script/scanvi_state_alltypes/logs/formal_alltypes_nan_recovery.20261009_083035.nohup.log
```

运行记录见本目录`runtime_snapshot.json`。流水线`STAGE=all`后续衔接reference→encode→QC→State→Parse evaluation；SLE排名需独立的SLE阶段。工程QC通过不等于跨域科学gate通过。未来Kang测试也应按17,517基因新合同重新编码，不能直接引用6k缓存作为正式验证。

## 16. 所有方法的证据归档与最终判断

### 16.1 方法覆盖索引

| 路线 | 已开展内容 | 本报告位置 | 当前证据等级 |
|---|---|---|---|
| ST+HVG表达adapter | Unanchored、mean-shift/shrinkage、detection-aware、保守hurdle、正值quantile、PCA-shift/CORAL | 4、12 | 输入或响应存在明显风险，敏感性分析 |
| 原ST+SE latent adapter | Unanchored、diagonal、PCA类、残差MLP等；多cohort/扩大细胞后的重编码与stress | 4、5 | 局部改善但未建立可靠跨域接口 |
| 单细胞整合 | Harmony、BBKNN；扩大donor抽样；预测后post-hoc空间比较 | 5 | 诊断/敏感性，不等价于State输入模型 |
| Reference mapping | Symphony reference/query QC | 5 | QC结果；无对应有效State预测链 |
| 非直接输入迁移 | Parse real / State predicted / SLE disease三方delta；C3 Flare分析 | 6 | 生物方向参照，不是读取SLE后的预测验证 |
| 临床异质性 | Managed患者级排名、亚型聚类、临床关联 | 6 | 探索性关联；群体共识仍为主结果 |
| 新latent初筛 | scVI/scANVI维度消融；初版scArches no-op审计 | 7 | 内部保留证据，修正过工程合同 |
| Donor泛化 | donor-aware、Donor1 query优化、nested CV、排除Donor3敏感性 | 8 | 多数内部donor可用，整体仍存在失败 |
| 基因空间扩展 | 1840 / 6000 / 17,521，shared-encoder mapping | 9 | 内部通过，SLE域gate未通过 |
| 联合reference | control-only与all-perturbation joint | 10 | 局部混合/类型身份明显改善 |
| 新reference objective | 类型条件域对抗，lambda1/5 | 11 | 小幅混合提升，残余域差异仍强 |
| 真实外部响应 | Kang原State、LODO adapters、新scANVI-State | 12、13 | 部分响应可恢复，额外价值有限 |
| 新空间SLE预测 | 3k、100k预算紧凑State，90因子排序 | 13、14 | 探索性；空间依赖与幅度问题未解决 |
| 正式扩展 | 全类型、全量可用细胞、原规模State | 15、18 | 已完成；Parse不及强基线，SLE排名为探索性 |

### 16.2 哪些结论可靠，哪些不能下

**相对可靠的工程/分析结论：**

1. 表达均值对齐、局部邻域混合、类型保留、扰动效应恢复是不同目标，任何单个指标都不能代替其他层。
2. 原scArches no-op确实需要修正batch/encoder合同；后续参数更新及latent位移不能再用“没训练进去”一概解释。
3. 将SLE Healthy纳入joint reference对局部整合有效，但不是已经完全去除了批次效应；残差还可能含真实生物与处理差异。
4. 新scANVI-State可以恢复部分Kang IFNB平均响应，但强基线已解释大部分收益，个体化优势仍缺乏足够证据。
5. 同一SLE数据在不同评分空间得到不同优先因子；排序稳定性应同时考虑跨donor、跨cohort、跨模型、跨表示，而不是只报告一次C2/C4相关性。

**目前不能声称：** 已证明90种因子在SLE患者中真实响应准确；某因子致病或阻断有效；高UMAP混合就是安全迁移；C4经过多轮观察后仍是全新独立盲测；仅凭正式原规模实验完成就证明已有排名可靠。

### 16.3 后续执行顺序

1. 正式reference、编码及训练已完成；保留数值恢复和覆盖审计，先解释新模型在Parse不及强基线的原因。
2. 使用冻结规则评估Parse内部扰动保留与留出donor，不用SLE疾病相似度挑reference或训练checkpoint。
3. 在Kang同一新基因空间比较不变化、真实表达效应搬用、真实latent效应搬用+相同decoder、State；同时报告绝对状态、配对delta及患者中心化结果。
4. SLE90已作为明确标注的探索分支执行；在外部功能验证完成前，不升级为可靠药效或靶点结论。
5. 若正式模型仍不优于强基线，应报告“目标域读取未显示额外收益”，而不是继续通过换空间或按疾病分数选adapter制造更好排序。新增独立公开扰动验证比继续追求UMAP完全混合更有信息价值。

## 17. 报告复现、图表与原始资料

第1–17节主体汇总历史输出；第18节补充本次实际执行的冻结正式模型SLE90预测及审计。没有重新拟合UMAP、adapter或State。现共27张图：1–22为原有结果，23为旧评分重绘，24–25为本轮正式模型训练/Parse及SLE90结果，26–27补充正式reference已有QC的可视化。不同图使用不同历史抽样合同，图间“看起来混得更多”不能取代同合同数值比较。

- `scripts/assemble_evidence.py`：收集来源、复制图、生成90因子分数图。
- `scripts/render_report.py`：生成可浏览/打印的HTML，检查图片、链接与图表来源。
- `tables/scanvi_state_90_scores.csv`：图23对应的360行已完成预测结果。
- `evidence_manifest.tsv`：原报告与复制图的来源、校验值。
- `sources.json`：R01–R29路径索引。
- `runtime_snapshot.json`：正式任务日志快照，不代表实时状态。

以下原始报告保留具体参数、细胞合同、完整表格与历史执行记录；本报告不替换它们。

<!-- FORMAL_SLE90_UPDATE -->
## 18. 正式全类型模型完成后的SLE90更新

详见[本轮完整结果报告](../../../../docs/local_only_research_sources.md#source-331b7f7b59fb4f20)。[R29]

### 18.1 执行与范围

Reference、全量编码、150k State和Parse评估已完成；冻结step135000后完成395,601个Healthy细胞、99个donor标签（含ICC_control）、14类、1801个context的90因子预测。未知类型不强配。SLE输入编码覆盖全体不等于全部细胞类型可安全预测；本轮属于正式模型上的探索性推理，不因规模增大而自动通过迁移gate。

### 18.2 Parse内部结果

| method | cosine | distance_gain |
| --- | --- | --- |
| No_change | NA | 0.0000 |
| Parse_train_transfer | 0.4846 | 0.1227 |
| State_scANVI | 0.4456 | -0.0256 |

![正式训练与Parse评估](figures/24_formal_training_parse.png)

State在Donor3/4/6的cosine与gain均低于真实效应搬用；平均gain为负，限制后续临床解读。未对新模型完成Kang验证，不能沿用旧模型的外部验证分数。

### 18.3 SLE分数与排名

| cohort | target | n_types | n_healthy_donors | n_cytokines | positive_cosine | positive_gain | positive_reversal_gain | median_cosine | median_gain | top3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | Managed | 14 | 22 | 90 | 51 | 0 | 0 | 0.0247 | -0.8721 | IFN-alpha1, IFN-omega, IFN-beta |
| 3 | Flare | 14 | 18 | 90 | 52 | 0 | 0 | 0.0187 | -0.4136 | IFN-alpha1, IFN-omega, IFN-beta |
| 3 | Managed | 14 | 18 | 90 | 54 | 0 | 0 | 0.0218 | -0.2511 | Noggin, BAFF, TL1A |
| 4 | Managed | 14 | 44 | 90 | 51 | 0 | 0 | 0.0194 | -1.3320 | IFN-alpha1, IL-35, IFN-lambda3 |

![正式SLE90分数与稳定性](figures/25_formal_sle90_summary.png)

### 18.4 共同类型、旧模型与C4目标去重敏感性

| comparison | n_cytokines | spearman |
| --- | --- | --- |
| C2_C4_all_supported | 90 | 0.8835 |
| C2_C4_common_types | 90 | 0.8835 |
| C2_C4_common_six | 90 | 0.9152 |
| C2_common6_vs_scanvi_state_pilot_20261008 | 90 | 0.2625 |
| C4_common6_vs_scanvi_state_pilot_20261008 | 90 | 0.3517 |
| C2_common6_vs_scanvi_state_100k_20261008 | 90 | 0.1777 |
| C4_common6_vs_scanvi_state_100k_20261008 | 90 | 0.2433 |
| C4_all_vs_nonoverlap_Managed_signature | 90 | 0.9416 |

**特殊身份敏感性：** ICC_control涉及1276细胞、14个context，不应视作独立健康受试者。两端排除后保留98个donor标签、394325细胞；C4排名相关0.9981，但前三变为IFN-alpha1、IFN-lambda3、IL-12。

| cohort | target | spearman | top3 | positive_gain |
| --- | --- | --- | --- | --- |
| 2 | Managed | 1.0000 | IFN-alpha1, IFN-omega, IFN-beta | 0 |
| 3 | Flare | 1.0000 | IFN-alpha1, IFN-omega, IFN-beta | 0 |
| 3 | Managed | 1.0000 | Noggin, BAFF, TL1A | 0 |
| 4 | Managed | 0.9981 | IFN-alpha1, IFN-lambda3, IL-12 | 0 |

共同六类型只控制部分覆盖差异，旧新reference仍不同，秩相关不是预测准确率。C4 target去重按精确ID，不能保证别名全部解析。

### 18.5 可靠性结论

**方向参照与准确预测必须分开：** C2 Managed和C3 Flare均以IFN-alpha1/omega/beta居前；C4也以IFN-alpha1第一，但其他前列名次对ICC和低细胞数处理敏感。四组目标合计360个因子汇总均无正distance gain或反向gain，不能称已模拟或逆转疾病。C2/C4 IFN-alpha1的cosine约0.229/0.196，norm比约1.50/1.92，方向及幅度误差并存。新旧六类型排名相关仅约0.18–0.35，显示结果仍强依赖表示与训练合同。

全部预测缓存为有限值，逐context细胞覆盖及主排名重算核对通过。216个context不足20 control cells，另有低支持敏感性表；未删除或偷偷改变全量主结果。正/反向gain均是几何指标，不是治疗效应。本轮结果应用于候选假设和模型诊断，不能据第一名推断因果或阻断疗效。

### 18.6 正式Reference可视化与定量QC补充

复用正式QC已保存的10万细胞UMAP坐标，不重新拟合。Parse训练/测试PBS与SLE Healthy进入展示；所有panel使用同一坐标。每donor×类型上限256后全局随机抽样至10万，非训练范围缩减。C4未参与reference训练，但参与了联合UMAP拟合，因此是描述性展示，不是冻结UMAP外部映射验证。

![正式reference UMAP](figures/26_formal_reference_umap.png)

![正式reference定量QC](figures/27_formal_reference_qc.png)

类型迁移balanced accuracy：Parse测试0.904，SLE C1–C4为0.787/0.772/0.793/0.721；14个可评估类型的留出域AUROC约1。工程上同一latent可用，但身份对齐只部分成立，来源残差强。结合Parse弱于效应搬用和SLE无正汇总gain，不可宣称已经准确模拟疾病。此图不包含Managed/Flare或预测细胞，不能用它说明干预使Healthy靠近Disease。抽样明细与逐图解释见本轮独立报告第8–9节。[R29]

<!-- SOURCE_INDEX -->

### 原始报告索引

| 编号 | 报告 |
|---|---|
| R01 | [Science SLE 数据应用于 State 的最终综合分析报告](../SLE_State_final_comprehensive_report_20260902_zh.md) |
| R02 | [Science SLE × State：数据对齐方法、单细胞整合与 90 cytokine 排名稳定性报告](../../../../docs/local_only_research_sources.md#source-8d12e23284ff34a8) |
| R03 | [SLE 外部验证：Harmony/BBKNN 后验因子排序与 Symphony 映射 QC](../../../../docs/local_only_research_sources.md#source-51836587ea51869b) |
| R04 | [全 donor 控制组 UMAP 与历史 adapter 抽样审计](../../../../docs/local_only_research_sources.md#source-8298298cba29d65c) |
| R05 | [scIB 指标借鉴、State 输入 gate 审查与第一阶段验证](../../../../docs/local_only_research_sources.md#source-8888d702c532ae86) |
| R06 | [SLE 全 donor SE 重编码与多 cohort 适配完成报告](../../../../docs/local_only_research_sources.md#source-fd9688baad09bab7) |
| R07 | [冻结 State 输出 stress 与 SLE 疾病方向排序](../../../../docs/local_only_research_sources.md#source-5e981eff47560617) |
| R08 | [Parse-PBMC scVI/scANVI维度消融与扰动保留报告](../../../../docs/local_only_research_sources.md#source-e6aa0bbd01f3fa87) |
| R09 | [SLE scVI/scANVI Healthy-only query mapping 结果](../../../../docs/local_only_research_sources.md#source-42b82842bd4bd88b) |
| R10 | [Parse donor-aware scVI/scANVI P0 内部验证报告](../../../../docs/local_only_research_sources.md#source-95851236b6061205) |
| R11 | [Parse scANVI query 合同：Donor1 优化与 Donor3/4/6 冻结确认](../../../../docs/local_only_research_sources.md#source-14542f8e9632149f) |
| R12 | [Parse scANVI donor-robust objective 与 nested donor CV](../../../../docs/local_only_research_sources.md#source-59584200bd297c34) |
| R13 | [排除 Donor3 后的 SLE scANVI mapping 敏感性分析](../../../../docs/local_only_research_sources.md#source-2b5c730ac58ccbfd) |
| R14 | [scANVI gene-space 消融与 SLE 冻结验证报告](../../../../docs/local_only_research_sources.md#source-9e33506ac4b52282) |
| R15 | [SLE joint-reference 改进：6k 基因双分支试验](../../../../docs/local_only_research_sources.md#source-25ac165c4c3c21bd) |
| R16 | [SLE joint-reference objective 改进：条件域对抗试验](../../../../docs/local_only_research_sources.md#source-52f3a3b6624cefb1) |
| R17 | [冻结 scANVI 联合空间内重训 State：SLE90因子探索性试验](../../../../docs/local_only_research_sources.md#source-c34a00c7f00f6de8) |
| R18 | [Kang IFN-beta实际响应验证与100k训练启动审查](../../../../docs/local_only_research_sources.md#source-8983afeaa0ff682e) |
| R19 | [State-scANVI 100k训练与预测报告](../../../../docs/local_only_research_sources.md#source-97dbf26498ca5ac4) |
| R20 | [Kang 狼疮患者 IFN-beta：冻结 State 跨数据集预测实验](../../../../docs/local_only_research_sources.md#source-52bf6ffa22865305) |
| R21 | [Kang IFN-beta：既有域适配方法的外部响应测试](../../../../docs/local_only_research_sources.md#source-26b3cc001639f4ef) |
| R22 | [SLE 外部验证 P0 执行与结果报告](../../../../docs/local_only_research_sources.md#source-d31a87128ac5dcbc) |
| R23 | [Parse 内部基准与 C3 Flare 90 因子筛选阶段报告](../../../../docs/local_only_research_sources.md#source-bd0b02bcb1c57849) |
| R24 | [Managed 患者临床变量与 90-cytokine 排名关联](../../../../docs/local_only_research_sources.md#source-cc0816fb7483546b) |
| R25 | [全类型正式实验：数据审计](../../../../docs/local_only_research_sources.md#source-760dd9ac700665bd) |
| R26 | [全类型联合 reference 与原规模 State 正式流程](../../Script/scanvi_state_alltypes/README_zh.md) |
| R27 | [scANVI reference 数值异常与恢复记录](../../../../docs/local_only_research_sources.md#source-5a05bf3a2013dc5c) |
| R28 | [新 SE adapter 生物信号保留与 Parse latent stress 验证](../../../../docs/local_only_research_sources.md#source-c3ad885aa3800dae) |
| R29 | [从共同表示到SLE细胞因子筛选：scANVI–State完整研究报告](../../../../docs/local_only_research_sources.md#source-331b7f7b59fb4f20) |

[R01]: ../SLE_State_final_comprehensive_report_20260902_zh.md
[R02]: ../../../../docs/local_only_research_sources.md#source-8d12e23284ff34a8
[R03]: ../../../../docs/local_only_research_sources.md#source-51836587ea51869b
[R04]: ../../../../docs/local_only_research_sources.md#source-8298298cba29d65c
[R05]: ../../../../docs/local_only_research_sources.md#source-8888d702c532ae86
[R06]: ../../../../docs/local_only_research_sources.md#source-fd9688baad09bab7
[R07]: ../../../../docs/local_only_research_sources.md#source-5e981eff47560617
[R08]: ../../../../docs/local_only_research_sources.md#source-e6aa0bbd01f3fa87
[R09]: ../../../../docs/local_only_research_sources.md#source-42b82842bd4bd88b
[R10]: ../../../../docs/local_only_research_sources.md#source-95851236b6061205
[R11]: ../../../../docs/local_only_research_sources.md#source-14542f8e9632149f
[R12]: ../../../../docs/local_only_research_sources.md#source-59584200bd297c34
[R13]: ../../../../docs/local_only_research_sources.md#source-2b5c730ac58ccbfd
[R14]: ../../../../docs/local_only_research_sources.md#source-9e33506ac4b52282
[R15]: ../../../../docs/local_only_research_sources.md#source-25ac165c4c3c21bd
[R16]: ../../../../docs/local_only_research_sources.md#source-52f3a3b6624cefb1
[R17]: ../../../../docs/local_only_research_sources.md#source-c34a00c7f00f6de8
[R18]: ../../../../docs/local_only_research_sources.md#source-8983afeaa0ff682e
[R19]: ../../../../docs/local_only_research_sources.md#source-97dbf26498ca5ac4
[R20]: ../../../../docs/local_only_research_sources.md#source-52bf6ffa22865305
[R21]: ../../../../docs/local_only_research_sources.md#source-26b3cc001639f4ef
[R22]: ../../../../docs/local_only_research_sources.md#source-d31a87128ac5dcbc
[R23]: ../../../../docs/local_only_research_sources.md#source-bd0b02bcb1c57849
[R24]: ../../../../docs/local_only_research_sources.md#source-cc0816fb7483546b
[R25]: ../../../../docs/local_only_research_sources.md#source-760dd9ac700665bd
[R26]: ../../Script/scanvi_state_alltypes/README_zh.md
[R27]: ../../../../docs/local_only_research_sources.md#source-5a05bf3a2013dc5c
[R28]: ../../../../docs/local_only_research_sources.md#source-c3ad885aa3800dae
[R29]: ../../../../docs/local_only_research_sources.md#source-331b7f7b59fb4f20