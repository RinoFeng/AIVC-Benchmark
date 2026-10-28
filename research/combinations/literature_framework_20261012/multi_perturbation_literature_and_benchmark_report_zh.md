# 多扰动组合预测：文献与研究框架综合报告

2026-10-12。覆盖20个工具/方法；文献证据、评测设计及下载状态分别列示。

## 多扰动组合预测模型：文献精读与适用性总结

日期：2026-10-12。对象：此前下载的19个工具，另纳入已有CellFlow；两份reproducibility仓库不计为独立模型。

### 1. 先说结论

**我们已经有条件开展组合预测研究，但应该问“模型是否学到了多加一个因子的增量和非加和部分”，而不仅是“组合后的表达像不像”。**

优先路线：PBMC用CellFlow＋CPA检验直接免疫应用；Norman用GEARS＋SAMS-VAE＋scDFM检验组合泛化；ComboSciPlex及新增sciPlex4用于双药表达验证。PerturbedVAE/scBIG补充背景分离和模块先验路线。PHAROS是通过正向模型进行目标导向搜索的后续层，不是另一种可直接替换的基础生成模型。

五个不能混淆的概念：

1. 单药×细胞类型、年龄×疾病状态等“条件组合”，不一定是同时给予两种干预。
2. 预测AB后的总体表达，不等于恢复非加和交互。
3. latent相加再非线性解码，不等于表达空间加和；但也不自动证明交互学习正确。
4. 转录组非加和，不等于存活率协同，更不等于治疗获益。
5. 模型代码下载、工程导入、论文验证、我们的正式复现是四种不同状态。

### 2. 阅读范围与证据边界

本轮重点核对了正文Methods、组合实验、split、模型输入输出和可得的补充说明，并与本地官方源码核对。全文、抽取文本与SHA256见 `papers/`、[文献存档清单](tables/paper_archive_inventory.csv)；首次访问失败也保留在 `tables/literature_access.json`，该历史文件不代表后续补取失败。

CPA、GEARS、biolord、scDisInFact、AttentionPert、CODEX采用公开全文XML；scDFM、scBIG、PerturbedVAE、SAMS-VAE、chemCPA、TxPert、PopPert采用公开arXiv正文；Squidiff及PDGrapher取得出版社正文。**TxPert读的是可公开取得的预印本方法，正式版发布信息单独核实，不声称两版完全相同。chemCPA存档为早期公开版本，正式NeurIPS引用与源码另外核对。** PHAROS完整网页抓取403，以公开可检索正文和官方复现说明为依据，不声称逐页审阅了不可取得的全部补充材料。CellFlow结合已有实际运行流程、原论文与官方实现；不是同名的细胞图像生成CellFlow。

以下公式是方便比较的结构示意，不是逐字复写论文代码。论文“优于某基线”的数值不跨论文拼成总排行榜；不同Norman处理版本、留出合同和评价基因数不可直接混排。

### 3. 组合生成模型

#### 3.1 CPA：最直接的组合表示基线

**原理**：将细胞状态分成basal表示、干预表示和实验条件表示，用对抗训练减少basal中的干预信息。组合近似为

`z_AB = z_basal + s_A(d_A)e_A + s_B(d_B)e_B + e_context`，`Xhat_AB = Decoder(z_AB)`。

**论文证据**：不仅有单药剂量/条件泛化，还生成A549双药数据并验证留出组合；也有Norman遗传组合。文中部分训练允许其他组合，不应统称“仅单因子训练”。一个未见AB可以由已训练A、B字典组成，但全新因子身份没有可学习字典，不能自动zero-shot。

**对我们**：把cytokine编码为独立成分可适配PBMC，不应把“IFNb+IL6”编码成不可拆分的新类别。无剂量梯度时1+1只表示存在，不是药理等效剂量。关注adversarial去除是否损失细胞类型特异响应，并加入表达加和/强单因子对照。环境应隔离，不直接升级state_env。[论文](https://www.embopress.org/doi/full/10.15252/msb.202211517)、[官方实现](https://github.com/theislab/cpa)。

#### 3.2 chemCPA：化学结构外推，而非蛋白因子的现成编码器

**原理**：CPA的离散药物字典改为由分子特征映射得到的embedding，并结合dose scaler；可用L1000预训练后迁移到单细胞读出。

**证据与条件**：核心问题是未见小分子/剂量/细胞背景；CPA扩展实验还检验了Panobinostat相关组合，以及是否保留该单药训练信息。失去单药信息会明显增加难度，不可与“两个单药都见过”的组合任务混排。

**对我们**：用于ComboSciPlex/sciPlex4的化学分支；显式区分有无外部L1000和分子先验。cytokine是蛋白，不能把它的名字或对应基因随便换成SMILES输入。需要蛋白特征的版本属于新适配，不是原版chemCPA。[公开论文版本](https://arxiv.org/abs/2204.13545)、[官方实现及正式引用](https://github.com/theislab/chemCPA)。

#### 3.3 SAMS-VAE：稀疏机制移位，适合组合数据量曲线

**原理**：`z = z_basal + Σ a_k(m_k ⊙ e_k)`，用稀疏mask限制各扰动影响的latent维度，再经生成模型得到细胞表达。

**证据**：Norman实验明确比较训练可见组合数量和组合细胞量，包含无组合训练的条件；用平均处理效应和预测似然等指标评价。它不是靠为每个AB单独训练标签才能组合。

**对我们**：很适合作为“有0%、部分组合数据时能否学习”的基准，也适合PBMC因子开关适配。稀疏mask是模型解释，不等于已实验证实通路；latent可加不等于表达必须可加。已有环境导入成功不代表正式训练完成。[全文](https://arxiv.org/html/2311.02794)、[官方实现](https://github.com/insitro/sams-vae)。

#### 3.4 GEARS：遗传组合与生物图先验

**原理**：利用基因共表达图、GO相关扰动图及非线性模块，从control与扰动基因集合预测表达变化。

**证据**：Norman双基因评测区分两个、一个、零个组分已见；论文交互分析还有leave-one-combination-out实验，不能等同“训练从未见任何组合”。论文展示了非加和/交互类型及独立fitness关联，主结果多采用top20 DE基因，和我们全基因/Top100/500评价不同。

**对我们**：Norman/Wessels的重要遗传基准。图可传递到未见基因，但共表达图须仅训练数据建立；GO版本和预训练暴露需冻结。CRISPRa、CRISPRi和外源cytokine不是同一操作，不能把IFNB1基因敲动当IFNβ加药。[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11180609/)、[官方实现](https://github.com/snap-stanford/GEARS)。

#### 3.5 biolord：本研究应列为学习型加和基线

**原理**：分离已知属性和未知属性，通过组合表示重建/预测状态。

**关键细节**：原论文双基因任务使用单基因和control的平均表达训练，双组合差值由两个预测单基因差值相加。因此其双组合实验成功**不是非加和交互学习的证据**。

**对我们**：保留为有GO等先验的学习型加和对照，对seen0/1任务有价值；不能在分布榜上把均值复制成许多细胞冒充生成分布。药物任务的counterfactual生成能力与此双基因实现也要分开。[Methods全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11554562/)、[实现](https://github.com/nitzanlab/biolord)。

#### 3.6 scDisInFact：条件解耦，不是交互专用模型

**原理**：VAE中分离共享生物因子、各条件专属因子及batch；结合重建、MMD、分类与稀疏约束，再切换条件产生表达。

**证据**：多batch、多条件留出预测是主要验证。论文明确讨论条件独立、batch与条件效应关系等假设；强相关条件建议合成一个标签，但合并后未见AB不再自然有可组合表示。

**对我们**：可测试cytokine二值开关，但稀疏设计可能无法识别两因素，更不保证交互保留。只做探索性适配；和CPA/SAMS同合同评测，不因既能整合又能预测就默认更合理。此前256细胞合成测试仅验证工程接口。[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10827746/)、[实现](https://github.com/PeterZZQ/scDisInFact)。

#### 3.7 CODEX：干预特异分支与共享解码

**原理**：共享背景编码`e(x)`后经过各干预分支`f_k`，聚合激活分支再共享解码：`yhat = d(Σ a_k f_k(e(x)))`。

**证据**：化学、遗传组合及功能分数任务均有实验；未见干预通过相关已见干预构建proxy，不是无信息地学到新分支。

**对我们**：这是不同于单纯embedding相加的组合基线，值得PBMC/ComboSciPlex第二阶段比较。应单独标明proxy信息来源；组合数据上的counterfactual措辞不意味着能从不配对scRNA恢复真实同一细胞命运。不同读出使用不同训练任务，不能直接共享评价结论。[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11211812/)、[官方实现](https://github.com/sschrod/CODEX)。

#### 3.8 CellFlow：已有直接运行证据，但组合特异收益尚不足

**原理**：条件flow matching学习control到目标群体的连续映射；用可组合的条件表示描述干预，关注群体而非真实单细胞前后配对。
**论文组合合同**：iNeuron实验将成分one-hot乘剂量作为条件，训练包含single及部分组合，留出完整AP×DV组合（含各剂量）；训练PCA为30维且仅用训练细胞。论文还比较Union与Wasserstein barycenter分布基线，这比只报control基线更有解释力。

**我们已有证据**：PBMC三个组合分别留出，三折100k、seed42已运行。相对同模型IFNβ-only，IL6、IFNγ、TNFα组合的表达RMSE分别增加2.68%、4.44%、59.31%；第二因子增量总体未稳定优于零增量。部分交互残差指标较好，不能抵消组合总体不优于强单因子的事实。

**下一步**：冻结旧结果为探索集，增加seed和CPA对照；有其他donor训练响应的组合留出与组合×donor双留出分别报告。不能用三个共享IFNβ的组合推出90 cytokine任意组合能力。[原论文](https://doi.org/10.1101/2025.04.11.648220)、[本地正式组合诊断](../../../docs/local_only_research_sources.md#source-cefc419c415043b4)。

#### 3.9 Squidiff：semantic向量移位＋扩散解码

**原理**：编码semantic state，计算单扰动相对control的latent差；组合用`z_C + Δz_A + Δz_B`作为扩散生成条件。另有药物结构adapter。

**重要核对**：双基因有scRNA示例；**双药实验使用4i蛋白/形态成像，而不是转录组**，训练control与单药、留出组合。本地notebook的输出维度78也是成像特征，变量名gene_size不能改变其生物读出。

**对我们**：PBMC可作为latent组合路线，必须重训并验证转录组交互，不能把论文双药成功直接解释成双药RNA能力。semantic差值只能从允许的单因子训练数据计算；新donor不能使用其真实treated来估计方向。当前源码依赖/许可文本仍需整理。[出版社全文](https://www.nature.com/articles/s41592-025-02877-y)、[组合复现](https://github.com/siyuh/Squidiff_reproducibility)。

#### 3.10 scDFM：表达分布流与MMD约束

**原理**：multi-hot扰动条件＋control；flow matching目标附加多核MMD；基因相关图mask与differential attention用于表达建模。

**证据**：Norman和ComboSciPlex；“additive setting”描述组分可见，不保证无组合参与训练。论文不同段落的简写需落实为精确split索引。附录的100k、hidden512等配置与本地run.sh示例不完全一致，复现时保存实际参数，不能照示例跑完就标为论文规模。

**对我们**：优先新增分布模型，先Norman。MMD训练和MMD评价不能成为唯一有效性证据，应配energy、delta、交互和强单因子基线。表达非配对，不照搬逐细胞MSE当同一细胞误差。[全文及附录](https://arxiv.org/html/2602.07103v1)、[实现](https://github.com/AI4Science-WestlakeU/scDFM)。

#### 3.11 scBIG：模块归纳偏置＋latent flow

**原理**：借助基因/通路先验形成模块表示，经module-aware编码器预训练，再用条件flow和生物一致性目标预测。

**证据**：Norman的组合/未见基因设置；模块先验有潜力缓解独立基因建模的限制，但论文结果不是PBMC刺激或疾病迁移验证。

**对我们**：适合检验模块能否提高交互和通路恢复。需要额外先验资源、独立JAX环境；所有预训练表达、模块学习和相关图是否见过测试组合须审查。先跑不带大先验的可运行基线，不能把工程缺资源解释为模型表现差。[全文](https://arxiv.org/html/2602.04901v1)、[会议版](https://proceedings.mlr.press/v306/ruan26b.html)、[代码](https://github.com/ttruan2426-dot/scBIG)。

#### 3.12 PerturbedVAE：专门保留弱扰动信号

**原理**：分离背景不变变量`z_i`和响应变量`z_r`，以control对比约束减少背景淹没；用条件机制生成响应变量后解码。

**证据**：论文明确描述single-only训练后输入two-hot做双基因OOD，评价112个双组合，和本地Norman131个双组合并非完全同一个支持集。全表达R²很高不能单独证明交互准确；论文细胞级比较也需核对非配对问题。

**对我们**：与“背景强、第二因子弱”的现象契合，应比较增量/交互而不只比较重建。公开导出评测入口存在stub，正式训练前必须接真实预测与统一指标，不能把程序完成等同评测完成。[全文](https://arxiv.org/html/2605.19343v1)、[会议版](https://proceedings.mlr.press/v306/jiang26ad.html)、[代码](https://github.com/week3ndzZ/PerturbedVAE)。

#### 3.13 AttentionPert：全局权重与局部遗传扰动

**原理**：PertWeight建模全局作用，PertLocal建模局部受扰动状态，GO图/Gene2Vec提供先验；输出shift叠加control。

**证据**：按完整干预条件留出，区分seen0/1/2，展示非加和实例。少数基因示例图不是全组合稳定交互的充分证据。

**对我们**：Norman/Wessels可作为GEARS的结构改进对照。需要冻结GO/Gene2Vec信息、核实许可；cytokine必须重新定义干预表示，不能直接套基因模型。[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11211811/)、[源码](https://github.com/BaiDing1234/AttentionPert)。

#### 3.14 TxPert：多知识图谱和背景建模

**原理**：多个图先验学习perturbation embedding，与basal表征结合预测delta/表达；具有不同图组合和encoder变体。

**证据**：公开方法版Norman双扰动使用GEARS划分，跨cell context任务可允许目标context的control训练，不能标成完全未见context。先验和control可用性是能力的一部分。

**对我们**：适合遗传组合及不同先验消融；不是细胞因子直接模型。**本地源码为非商业EULA，药企应用先确认授权，暂不部署。** [公开方法版](https://arxiv.org/html/2505.14919)、[正式论文](https://doi.org/10.1038/s41587-026-03113-4)、[代码许可](https://github.com/valence-labs/TxPert)。

#### 3.15 PopPert：值得关注的群体建模，但不是已就绪组合基线

**原理**：预测每基因边缘分布参数，用低秩Gaussian copula建模基因依赖并采样群体；输入主要是群体摘要与干预信息。

**证据边界**：正文重点为遗传/化学单扰动的群体预测，不能因数据名出现Norman就认定双组合被评测。本地遗传预处理将标签映射为单gene index，A+B可能被过滤；还存在全矩阵dense和control汇集接口需审查。

**对我们**：先做群体分布方法参考，不放入组合主榜。若添加multi-hot/集合编码属于新实现，需要独立消融和完整测试。[论文](https://arxiv.org/html/2609.01357)、[源码](https://github.com/whd1125/PopPert)。

### 4. 目标导向搜索不是同一类模型

#### 4.1 PDGrapher

利用proxy因果图，联合response prediction与perturbagen discovery；从疾病/目标状态中寻找目标基因集合。论文用LINCS遗传/化学数据及网络评价，**一个多靶点药物对应一组靶基因，不必然等于真实同时给了多种药物**。PPI也是proxy，不是已知真实因果图。

适合单独做靶标集合检索，不与单细胞AB表达直接同榜。需要疾病—处理签名和药物靶点映射；当前SLE observational数据不构成真实治疗组合验证。官方处理包约20.2/34.7GiB，主要是已处理tensor而非新的组合scRNA真值，本轮只记录，不批量下载或反序列化。[全文](https://www.nature.com/articles/s41551-025-01481-x)、[遗传包](https://zenodo.org/records/15375990)、[化学包](https://zenodo.org/records/15390483)。

#### 4.2 PHAROS

复用冻结State逐药预测，用`F_B(F_A(X))`近似组合状态，再向目标状态搜索；加入源/目标支持域检查。它不重训基础模型，代码层是搜索与可靠性控制。

论文/公开复现包括ComboSciPlex和sciPlex4；临床肿瘤应用被标为域外探索。作者复现说明中部分sciPlex4实验合并剂量；我们新增数据应先保留剂量，再决定能否构成同剂量四臂。

适合后续“疾病相关组合筛选”，但AB/BA顺序敏感性、串联累计误差和目标泄漏必须报告。用真实AB作为目标的检索是已知响应归因；用疾病状态定义目标是另一应用，两者不可混称治疗验证。当前完整全文抓取受限，结论仅覆盖可核实公开内容与复现代码。[预印本](https://www.biorxiv.org/content/10.64898/2026.09.08.749477v1.full)、[代码](https://github.com/jbezney61/PHAROS)、[复现](https://github.com/jbezney61/PHAROS_reproduce)。

### 5. 功能协同模型单列

| 工具 | 输入和机制 | 输出／验证 | 对当前任务的用途与限制 |
|---|---|---|---|
| DeepSynergy | 两药化学描述符＋细胞系基础表达；MLP；交换药物顺序增强 | O’Neil药物协同分数 | 强功能对照，非RNA生成；未见药/细胞系明显更难 |
| MatchMaker | 药物化学信息与细胞系表达，学习药物—背景表示再联合 | DrugComb协同回归 | 去掉数据库重复、分别留出药对和cell line；不与DE recovery比较 |
| MARSY | 两药LINCS签名＋细胞系表达，多任务表示 | 协同＋两个单药响应标签 | **Ri1/Ri2是训练目标，不是默认推理输入**；LINCS签名是额外信息，须与化学结构-only分支分开 |

来源：[DeepSynergy全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5925774/)、[MatchMaker作者论文](https://yoksis.bilkent.edu.tr/pdf/files/15293.pdf)、[MARSY全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10359108/)。MatchMaker本轮方法范围以作者公开论文及官方实现为准；没有重跑这些模型。DrugComb、DrugCombDB、O’Neil共享记录严重，不能互称独立外部验证。

### 6. 本轮发现的数据及决定

| 数据 | 是否新独立来源 | 取得/记录情况 | 用途 |
|---|---|---|---|
| **sciPlex4，GSE225775/GSM7056151** | 相对已有ComboSciPlex是另一实验 | 本轮下载官方6份文件及GEO说明，见数据补充报告 | 三脑肿瘤细胞系，Trametinib配伍；剂量/重复/细胞系组合留出 |
| iNeuron，CellFlow组合形态发生因子 | 新实验、不同生物场景 | 官方6.74GiB文件已定位；本轮因磁盘余量保护未下载 | 剂量/组合驱动的新细胞命运与群体分布 |
| 4i，CellOT/Squidiff使用 | 新模态，非RNA | 官方ETH入口受403/429限制，已记录待下载，不假称完成 | 单细胞蛋白/形态组合泛化辅助 |
| PDGrapher processed LINCS | 不是新的同时多药scRNA | 查到约20.2/34.7GiB包；记录链接，暂不重复大包 | 目标基因检索分支 |
| PHAROS processed A549 | GSE206741衍生，不独立 | 记录Zenodo，不需要为同一真值重复下载 | 复现实验接口，不能新增独立样本量 |
| GEARS引用的fitness配对验证 | 功能读出，与Norman可能重叠 | 记录为后续源数据定位项，不宣布本轮完成下载 | 转录交互与fitness的独立读出关联 |
| sci-Plex3、L1000、Replogle等 | 多数是单扰动 | 保留论文来源；不因出现在组合论文就全量下载 | 预训练／外部先验，非新组合真值 |

本轮不把Squidiff的4i数据误认成PHAROS的sciPlex4：两者名称相近但来源、模态、实验设计不同。

### 7. 最值得借鉴的结论

- **最有价值的实验不是堆模型，而是信息合同清楚的对照。** 比较时要同时冻结single可用性、是否训练过其他组合、是否有目标donor control、外部图/预训练等。
- **不同模型适合不同问题。** PBMC优先通用组合表示；遗传模型验证seen0/1/2；化学结构模型才适合未见小分子；搜索模型放在通过正向验证之后。
- **需要证明组合特异增益。** 相对不变化好还不够；应超过强单因子、真实单因子加和（当可用）、模型自身单因子加和。
- **失败也有信息。** 若真实interaction本身不可重复，应给出“不足以评价”的结论，而不是强行对复杂模型排出协同能力名次。
- **SLE仍是后续假设生成，不是主评测真值。** 应先在真实四臂数据证明组合增量，才能讨论候选排序的参考价值。

可执行的任务定义、基线公式、指标和资源策略见[研究框架](02_benchmark_research_framework_zh.md)。新增数据状态见[数据补充](03_new_data_audit_zh.md)。


---

## 多扰动组合评测：研究问题、冻结合同与执行路线

日期：2026-10-12。本文件是**待冻结的研究方案**，不是已完成的新模型实验。沿用既有cell-eval/eval+，另补组合增量与交互层；不覆盖既有结果。

### 1. 研究目标与可检验假设

主问题：**给定control及允许的单干预/部分组合数据，模型能否预测从未测量过的组合，并比只选一个强因子或简单相加更准确？**

| 问题 | 假设／检验 | 允许结论 |
|---|---|---|
| Q1 整体表达可预测吗 | 相对不变化和实验条件均值，delta/DE/分布误差下降 | 恢复联合处理的部分表型 |
| Q2 真的利用了第二因子吗 | 模型AB对模型A/B有增益；第二因子增量方向/强度可恢复 | 学到第二因子的条件作用 |
| Q3 学到非加和了吗 | 优于同信息加和；预测interaction优于零交互 | 在指定尺度/数据内有非加和预测证据 |
| Q4 能跨个体/细胞背景吗 | 组合与donor/cell line双留出 | 背景外推能力，不只是组合插值 |
| Q5 能改善候选筛选吗 | 冻结目标后，留出组合的top-k效用/排序优于基线 | 有限候选库内筛选价值 |

不能由Q1直接推到Q3/Q5；RNA接近健康不等于安全、有效；不能用我们没有的SLE组合真值来计算“真实治疗协同”。

### 2. 数据任务矩阵

规模来自前期本地审计，不采用文献中另一个处理版本的细胞数。详见[旧数据审计](../biological_audit_20261012/biological_audit_report_zh.md)和[本轮新增数据](03_new_data_audit_zh.md)。

| 轨道 | 数据 | 当前可用内容 | 主任务／限制 |
|---|---|---|---|
| A 免疫双因子 | PBMC 103,518×21,819；3 donor、2时间、7类型、3组合 | 已有CellFlow/真实四臂分析 | 组合留出；63个四臂≥20层作稳定性主集，全部126层保留标记 |
| B 遗传组合 | Norman 111,255×19,018；105single、131dual | 有counts、全部全局四臂 | seen2/1/0；8 GEM不是8donor；interaction稳定性弱，不能只看平均表达 |
| C 双药RNA | ComboSciPlex 63,378×27,518；6single、25dual | 可构建表达任务，7组具备完整实测四臂 | 25组预测与7组interaction分表；旧随机test非组合OOD |
| C2 双药×剂量×细胞系 | 新sciPlex4；A172/T98G/U87MG | 官方原始/处理文件本轮取得，demultiplex与QC未完成 | 剂量对应四臂、组合留出、cell line留出；不预先合并剂量 |
| B2 外部遗传 | Wessels THP1 30,707注释细胞、158双靶标 | 原始包/元数据；需整理训练对象 | Cas13 KD，不与Norman CRISPRa直接迁移权重；guide重复敏感性 |
| D 成像辅助 | 4i | 官方下载受限，尚未取得 | Squidiff辅助；不使用DEG/PCA gene指标 |
| E 功能辅助 | DrugComb/DB、O’Neil、NCI、MARSY | 功能标签，跨库重复多 | 独立synergy榜；分药对/新药/细胞系/来源留出 |
| 机制辅助 | GSE171170、GSE24767 | bulk cytokine组合 | 通路方向，不训练单细胞分布生成 |
| 探索暂缓 | GSE221321、三药表 | 压缩混合/多guide；三药无完整八臂 | 不作为标准双组合或三阶交互主证据 |

**PBMC的≥20不是生物显著性门槛**，只是本次稳定性标签；所有低覆盖可计算层仍输出。完整四臂是interaction的必要条件，不是组合表达评测的必要条件。要统一time、dose、cell type、donor、批次及测序尺度。

### 3. 输入信息与划分必须成为实验名称的一部分

#### 3.1 五类划分

| ID | 训练信息 | 测试对象 | 说明 |
|---|---|---|---|
| T1 singles-only | C与所有允许的single；不含任何AB | 未见AB，组分已见 | 纯组合泛化；不能用测试AB选超参数或encoder |
| T2 combo-holdout | C/single及部分AB | 其他AB整组留出 | 比T1信息更多，独立表；组合覆盖曲线建议0/25/50/75% |
| T3 component-holdout | 某成分及所有含该成分条件都不训练 | seen1/seen0组合 | 完全新成分必须有先验或声明不可预测；不能只删single但保留含它的AB |
| T4 combo×context-holdout | 同时留出组合和一个donor/细胞系的treated | 留出背景中的留出组合 | 区分测试control仅推理可用，还是也参加训练/适配 |
| T5 few-shot | T4基础上仅给指定support数量/重复 | disjoint query细胞与实验重复 | 单列few-shot，不与zero-shot混排 |

PBMC只有三个组合，不适合强行制造大量“独立fold”。T1可共同训练所有single后预测三组合；T2沿用三次leave-one-combination-out。T4可设3组合×3donor=9折，成本较高，等T2有可信收益再做。

Norman先冻结一个组合留出工程折，再至少3个固定split×3训练seed；split变化和训练seed变化分开记录。原论文split作复现附表，不与统一split主表混淆。

#### 3.2 防泄漏要求

- 无序组合规范化为排序后的成分集合；AB/BA、同组合不同剂量/技术重复不能随机漏到不同组。若研究dose interpolation，须另设任务。
- 同一原始细胞不能同时进入train/val/test；相同生物实验被多数据库收录时按来源去重。
- HVG、scaler、encoder、PCA、MMD gamma、co-expression graph只由允许的训练/reference集拟合；公共先验与预训练可能暴露测试数据需登记。
- 目标domain control若参与拟合，标注transductive-control，不称完全inductive。允许control不代表允许真实test-treated。
- 调参不看测试AB的DEG、通路、交互或疾病相似度。测试真实DE用于评价是允许的，但不能反过来选模型/adapter。
- 原数据的train/test标签要审核；ComboSciPlex同条件随机test只能测新细胞，不测新组合。
- 从处理数据学习的FR-Perturb/denoised响应不能跨全数据先拟合再做“未见组合验证”。

### 4. 四臂与组合指标的数学合同

在一个固定背景s＝donor/cell line×cell type×time×dose/batch层内，令`μ_C, μ_A, μ_B, μ_AB`为真实均值。统一转换`x=log1p(counts/library×10000)`之后求均值是默认描述性尺度；不把它称logFC。计数模型训练仍读counts，评价转换必须一致。

#### 4.1 三种不同目标

```text
整体效应： delta_AB = μ_AB - μ_C
第二因子增量： increment_B|A = μ_AB - μ_A
非加和交互： I_AB = μ_AB - μ_A - μ_B + μ_C
```

加和基线`μ_add = μ_A + μ_B - μ_C`。以上是在预先选定表达尺度上的非加和，不是Bliss/Loewe/ZIP药效协同。在线性归一化表达上另报敏感性结果；不要选择最有利尺度作为主结果。

预测同模型A、B、C、AB，定义：

```text
Ihat_model = μhat_AB - μhat_A - μhat_B + μhat_C
increment_hat = μhat_AB - μhat_A
G_interaction = 1 - mean((Ihat_model-I_AB)^2) / mean(I_AB^2)
G_vs_baseline = 1 - MSE(μhat_AB, μ_AB) / MSE(μ_baseline, μ_AB)
```

分母太小输出NA和weak_signal标记，不用epsilon制造巨大优势。`G_interaction>0`才表示优于零交互；cosine高但强度错误也可能负gain。另报`μhat_AB-μ_A-μ_B+μ_C`是**给定真实single后的剩余预测**，不是模型内部学到的交互，必须用不同列名。

#### 4.2 防止共享估计量造成虚假交互一致

真实和预测残差共用同一C/A/B均值会共享噪声；不能仅凭相关性称交互恢复。评测同时采用同模型四臂残差和实测残差，并将真实C/A/B/AB按独立重复优先、细胞分半次之交叉估计；报告bootstrap误差。分半仅是技术稳定性，不是增加donor数。

支持组不足时保留总体delta与覆盖率，interaction标记不可评。观察测试真值后的稳定性子集只作描述性分层；正式主榜不根据模型好坏筛组合。

### 5. 不能缺少的基线

| 基线 | 定义／允许信息 | 目的 |
|---|---|---|
| B0 不变化 | `μhat_AB=μ_C`，分布直接control | 是否超过原始细胞状态 |
| B1 实验条件/平均干预效应 | 仅训练数据估计，不能含测试AB | 是否只是回归总体平均 |
| B2 单因子A、单因子B | 预先指定，两个都展示 | 避免IFNβ主导被当作组合成功 |
| B3 真实single加和 | `μ_A+μ_B-μ_C`，仅当这些single属于允许训练信息 | 传统组合基线；新donor无single时不能偷用其真实single |
| B4 模型single加和 | `μhat_A+μhat_B-μhat_C` | 检验组合模块比自己的单因子有无增益 |
| B5 训练选择强单因子 | 在训练/内部验证按规则选择A或B | 可部署的强单因子策略 |
| B6 regularized/low-rank linear | 输入同样成分和背景，训练折调参 | 防止只和过弱的裸加和比较 |

“真实AB上误差更小的A/B”是oracle参照，不是可部署基线，单列且不用于模型选择。对于缺single的seen0任务，B3不可用；给全信息B3只能标oracle，不进入同信息公平排名。

均值基线不能复制许多相同细胞后获得虚假的分布/DE优势。若需分布版本，可明确构建“control细胞＋固定shift”的移位基线，并另报边界截断比例；它不是与均值基线完全同一个假设。禁止按生成细胞数量扩大统计显著性。

### 6. 五层评价与主表选择

| 层次 | 主指标 | 辅助／相关指标 | 解释和限制 |
|---|---|---|---|
| 1 干预身份 | PDS cosine | PDS L1/L2、top-k检索 | 同背景、同候选响应库；候选数不足NA；Pearson/cosine相关时不堆满主表 |
| 2 整体效应 | delta cosine＋relative MSE gain | Pearson/Spearman delta、slope、norm ratio | 方向与强度都要看，不能只报全表达R² |
| 3 关键基因 | signed recovery@100；@500补充 | overlap、precision/recall、DE-Spearman、PR-AUC | 固定基因空间/排序/FDR；真实DE数量分布并报；500不是普适最优 |
| 4 分布 | energy distance gain | frozen PCA MMD、sliced Wasserstein、covariance | 所有模型共用同一fold evaluation PCA；高维距离样本数平衡 |
| 5 组合特异性 | second-factor increment gain＋interaction gain | interaction cosine/norm、通路交互、AB/BA差异 | 本研究核心；必须超过零增量/零交互和强single |

PDS采用冻结候选库的rank分数，例如`1-(rank-1)/(N-1)`，平局中秩并记录实现版本。N=1不可算；只有少数组合时保留离散排名，不过度解读0.1差异。

零预测效应的cosine/Pearson未定义应NA，不为让雷达图好看强设0；雷达缺项标注，不按缺项补0算总分。不同fold PCA若单独训练，只在同fold比较模型；不要把坐标直接拼接。

DE保留cell-eval原生结果作可追溯兼容表。严格比较用同背景C/P平衡抽样和重复seed作为敏感性，优先效应排序；缺独立实验重复时不能把生成细胞或训练seed当生物重复计算强结论。交互基因检验优先在有生物重复的pseudobulk factorial设计中估计`A×B`项；只有单批/极少donor时以描述性效应和稳定性为主。

主结果必须同时有common-space和native-space：主榜按同dataset同fold训练定义的共同基因列表；native补充体现完整配置，不跨gene空间强排名。这里不是复用Parse的2000HVG去限制所有数据集，**每个数据任务独立定义评价基因合同**。

### 7. 统计、汇总和图形

先每背景×组合评分，再donor/实验重复等权、组合等权。原始细胞、celltype层和训练seed不是独立生物重复。PBMC仅3donor，显示全部点、差值和区间，不做夸张的普遍性显著结论。

主图建议：

1. 数据/任务图：哪种组合、哪些背景、哪些single可见。
2. 四臂真值图：delta、增量和interaction的强度与可重复性。
3. 五层能力图：每指标标刻度的雷达＋原始donor点柱状图；基线阴影。
4. 组合特异gain热图：行组合、列类型/时间，低覆盖打斜线；不将缺失画0。
5. 误差vs效应强度/训练支持细胞数：解释可预测性，而非宣称因果。
6. dose×cell line和外部guide验证；相同模型AB/BA顺序敏感性。

模型比较采用同支持集配对差值；同时保留全覆盖表，避免模型漏掉困难条件后均值变好。多组合探索性检验注明多重比较，不用排名差异冒充治疗价值。

### 8. 服务器上的执行阶段

#### 阶段0：冻结合同，先做工程和真值检查

已有raw保持只读，metadata与结果新建版本。统一obs：`dataset_id, source_experiment, donor, cell_type, cell_line, time, component_set, dose_map, replicate, batch, split, obs_id`。缺失字段明确NA，不伪造donor。

每份manifest保存原始文件SHA256、gene order hash、source commit、预处理与环境版本。按组合/实验单位划分，再做训练预处理。先跑本目录合同检查器，之后生成每模型adapter。

#### 阶段1：最小但正式的免疫问题

复用现有PBMC三组合与旧CellFlow作为历史探索结果；CPA先一折工程检查，再三折×3seed；CellFlow补seed并对齐训练预算。T1与T2分开。代码稳定后才跑T4。第一判断不是谁雷达更大，而是是否有稳定强single与B4加和之外的收益。

#### 阶段2：遗传方法学

Norman先GEARS、SAMS-VAE、scDFM，另有B0–B6；biolord作为学习型加和参考。冻结至少3组split和3seed，预算不足时先报告单split工程结果，不能称充分正式基准。之后加入PerturbedVAE和scBIG；许可未清楚的AttentionPert/TxPert暂不进入运行队列。

#### 阶段3：药物、剂量和外部验证

ComboSciPlex四臂子集先跑CPA/scDFM，再新sciPlex4整理与三细胞系验证。Wessels完成guide/QC后作为第二遗传实验，而不是拿Norman模型直接把CRISPRa改名成KD。4i只做成像辅助。发现大量剂量/单臂缺失时降级成联合状态预测，不声称交互真值。

#### 阶段4：候选搜索

只有正向组合验证支持时才接PHAROS/自有搜索层。先在盲留出真实AB上测组合检索与增量，再考虑SLE；SLE结果仅候选假设，并同时给支持域、模型一致性和单因子替代解释。不能把新模型加入自动当作修复跨域可靠性。

### 9. 资源策略与停止条件

本轮检查`/data`空闲约251GiB，新sciPlex4约1.4GiB。后续以实际`df`为准。保留至少150GiB空闲，避免复制整套full-space pred/real。数据一次性规范化成CSR counts＋metadata，log表示按需缓存，不重复存每模型real。

优先每模型独立环境、一次一个正式训练job，GPU与内存额度在启动前核实；不能沿用旧聊天的“GPU都空闲”。CPU矩阵按行块，训练batch按GPU显存选择；不默认几十万细胞全dense。评价energy/MMD每组500平衡抽样、64投影可作固定快速合同，后续1000/128敏感性，所有模型同参数。

以PBMC21,819基因为例，单预测矩阵float32理论裸大小是`N_pred×21819×4/2^30 GiB`：若生成10万细胞约8.13GiB，含metadata/层/压缩后大小依实际而变。先写一折真实体积与墙钟，再估算全任务；不凭论文硬件承诺小时数。保留group mean、必要500细胞分布样本和manifest；DE需要的预测文件按任务策略保留或可再生，不擅自删原件。

停止／降级条件：缺四臂则停interaction而非全任务；不可重复interaction不做强协同排名；显著基因全满先查细胞数/尺度/零插补；模型无组合接口先工程改造；许可不明暂停部署；主模型不超过强基线如实报告，不反复调测试集。

### 10. 本轮交付与下一步入口

本次完成的是文献审查、官方新数据下载记录、研究方案、模型任务矩阵和通用合同检查器；**没有新启动GPU训练，也没有把框架当成已经实现的所有模型训练wrapper。**

```bash
ROOT=/data/zyfeng/CellFlow/combination_resources_20261012/literature_framework_20261012
cd "$ROOT"
mkdir -p logs
python scripts/check_condition_manifest.py --self-test \
  2>&1 | tee "logs/contract_selftest.$(date +%Y%m%d_%H%M%S).log"
## 正式输入需从对应数据的obs生成，见configs/README_zh.md；此命令只检查，不训练。
python scripts/check_condition_manifest.py --input configs/example_condition_manifest.csv \
  --output logs/example_contract_check.json \
  2>&1 | tee "logs/contract_example.$(date +%Y%m%d_%H%M%S).log"
```

下一步最优先的是**PBMC：CPA与现有CellFlow同合同复现＋Norman：scDFM/GEARS/SAMS同信息强基线**，而不是一次跑完19个工具。研究配置草案见`configs/benchmark_protocol.json`；任务状态矩阵见`tables/model_task_matrix.csv`。

#### 补充轨道：iNeuron命运组合

精读CellFlow后新增官方iNeuron资源，详见数据补充第6节。适合作为非肿瘤、非免疫的组合泛化支线。由于组合可能生成新cell state，应加入Union（两single群体混合）和Wasserstein barycenter基线；它们与表达加和回答不同问题。优先用同一个冻结PCA、分布距离和冻结reference label transfer测群体组成，不能每个模型单独聚类后比较编号。数据完成审计后进入阶段3，不能用其神经分化成功外推SLE治疗效应。


---

## 本轮文献追溯发现的数据与下载记录

日期：2026-10-12。新增实验数据以原始来源去重，而不是按论文引用次数计数。

### 1. 已下载：sciPlex4

**来源**：[GSE225775](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225775)，样本[GSM7056151](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7056151)，[原论文](https://www.cell.com/cell-genomics/fulltext/S2666-979X(23)00339-7)。本轮由PHAROS官方复现流程追溯到原始GEO，不是从PHAROS预测结果取“真值”。

本地目录：

```text
/data/zyfeng/CellFlow/combination_resources_20261012/data/SciPlex4_GSE225775/
```

下载官方6份压缩文件，合计约1.37GiB；另保存GEO SOFT说明。全部HTTP下载成功、gzip全流读取校验通过，逐文件记录字节和SHA256：[下载收据](../../../docs/local_only_research_sources.md#source-bc09feb08bbf85c0)。SHA256为本地取得文件的指纹，并非声称GEO提供了同值外部checksum。

| 文件 | 内容 | 本轮检查 |
|---|---|---|
| `*_UMI.count.matrix.gz` | 无MatrixMarket头的三列稀疏坐标表 | 全部192,432,512条记录扫描；整数/有限/非负检查通过 |
| `*_cell.annotations.txt.gz` | barcode和文库标签 | 266,662条，复合细胞键无重复 |
| `*_gene.annotations.txt.gz` | Ensembl和symbol | 58,347条原始基因注释，不等于protein-coding基因数 |
| `*_hashTable.out.txt.gz` | 各barcode的hash UMI | 已下载/压缩完整；尚未做可信hash分配 |
| `*_hash_sample_sheet.txt.gz` | hash到药物/剂量/重复的设计 | 384行、372唯一设计标签 |
| `*_preprocessed_cds.list.rds.gz` | 作者处理后的R对象列表 | gzip完整；尚未反序列化，不能称已确认QC后细胞数 |

**原始矩阵维度**：58,347 genes × 266,662 barcodes。坐标从1开始，最大值与注释一致；计数范围1–4,765；全局重复坐标尚未去重检查。原始barcode数不是最终高质量单细胞数，不能与其他已QC的h5ad直接比较。

**生物设计**：A172、T98G、U87MG三个人胶质母细胞瘤细胞系；多种小分子有/无Trametinib共同暴露；GEO记载sciPlex4收获于处理后72小时。hash设计包含22种partner＋vehicle，partner与Trametinib剂量标签均含0/0.01/0.1/1/10、rep1/rep2。这些只是设计标签，尚不能直接宣布完整5×5剂量矩阵或者22组均满足四臂。

**重要异常/工作点**：GEO文字与hash名有简写/拼写差异，例如KU-5933与KU55933、BM3-345541与BMS345541；需要以作者处理metadata、化合物标识和原论文核准，不自动按字符串近似合并。设计里vehicle也带数值标签，不应把所有非零标签当成真实药物。细胞系须由RT barcode/作者metadata映射，原始cell annotation第二列只是文库名，不是细胞系。

### 2. 为什么它值得加入

相较单背景A549的ComboSciPlex，sciPlex4提供另一个实验体系，可研究：

1. 同细胞系、同剂量下的未见药物组合。
2. 同组合在三种细胞系中的背景依赖。
3. 如果严格四臂覆盖足够，检验剂量依赖的interaction。
4. PHAROS串联预测与真正同时给药真值的差距。

PHAROS公开流程曾将0.1/1/10µM合并，说明有些条件细胞少；本研究不默认这样做。若分剂量不足，给低覆盖标记，另开pooled-dose描述分支，不把合并后的交互当作同剂量药理交互。

### 3. 使用前仍需完成

优先在单独R环境读取`cds.list.rds`，确认对象类、原始counts、cell-line、dose、replicate和QC；不能只因为复现文档写Seurat就断言该R对象一定为Seurat。与原始barcode精确连接，保留来源；再转AnnData。

随后输出每`cell line×partner×dose_A×dose_Trametinib×replicate`的C/A/B/AB覆盖、细胞数、QC、响应强度和分半/跨重复一致性。观察设计重复是否真为独立培养重复，不把hash标签自动当donor。

本轮未运行R环境安装、细胞demultiplex、h5ad转换或模型训练，**因此状态是“已下载且原始完整性通过，尚非训练就绪”**。[审计JSON](tables/sciplex4_raw_integrity.json)、[剂量设计表](tables/sciplex4_hash_design.csv)、[日志](../../../docs/local_only_research_sources.md#source-8dd13da6f8ce8d65)。

### 4. 其他新发现：没有假称完成下载

| 资源 | 官方入口 | 本轮决定 |
|---|---|---|
| 4i成像，Squidiff双药验证 | [CellOT发布](https://www.research-collection.ethz.ch/handle/20.500.11850/609681) | 网页403/429，记录待下载；不以其他同名4i替代。属于蛋白/形态特征，不是RNA |
| PDGrapher遗传processed | [Zenodo15375990](https://zenodo.org/records/15375990) | split约6.6MiB、genetic约20.2GiB；主包超过本轮12GiB单文件上限，仅登记 |
| PDGrapher化学processed | [Zenodo15390483](https://zenodo.org/records/15390483) | 约34.7GiB，主要LINCS任务，非新的多药单细胞数据，暂不下载 |
| PHAROS A549派生文件 | [Zenodo21925263](https://zenodo.org/records/21925263) | 约50.5MiB SE600M文件源自已有GSE206741；不当新独立数据，也不重复下载8GiB以上Tahoe参考包 |
| 其他论文中的sci-Plex3/L1000/Replogle | 各模型Data availability | 单扰动预训练/先验，登记而不无差别下载大库 |

来源失败是下载限制，不表示数据不存在。上述暂不取得的大包若后续确需复现，再单独申请预算和权重/数据反序列化安全检查。

### 5. 复查命令

```bash
ROOT=/data/zyfeng/CellFlow/combination_resources_20261012/literature_framework_20261012
PY=/home/ziyao_feng/miniforge3/envs/cellflow/bin/python
cd "$ROOT"
## 取得/登记官方文件；已有文件不重新下载。完整gzip复查见下方命令。
"$PY" -u scripts/download_sciplex4.py \
  > "logs/download_sciplex4.$(date +%Y%m%d_%H%M%S).log" 2>&1
## 检查所有现有压缩文件，不修改它们。
for f in ../data/SciPlex4_GSE225775/*.gz; do gzip -t "$f" || exit 1; done
## 低内存扫描稀疏坐标；不加载成全量dense。
"$PY" -u scripts/audit_sciplex4.py \
  > "logs/audit_sciplex4.$(date +%Y%m%d_%H%M%S).log" 2>&1
```

### 6. 新增：iNeuron组合形态发生因子筛选

由CellFlow论文Methods 3.8和官方dataset loader追溯。原研究为Lin/Janssens等的 *Human neuron subtype programming through combinatorial patterning with scRNA-seq readouts*；通过NGN2诱导后加入AP/DV调控因子组合、剂量变化，观察神经元命运和区域身份。

官方处理数据：[theislab/cellflow-datasets](https://huggingface.co/datasets/theislab/cellflow-datasets)，`ineurons.h5ad`，7,235,766,706字节（约6.74GiB）。来源入口由官方[`datasets.py`](https://github.com/theislab/CellFlow/blob/main/src/cellflow/datasets.py)确认，副本已存 `papers/cellflow_dataset_loader.py`。与Parse PBMC、sciPlex4均为不同实验。

**用途**：检验组合是否产生不同于两个single混合/中间态的新群体，重点看细胞状态比例、分布、通路，而不是套用SLE病人表型。原CellFlow论文训练包含所有single和部分组合，且覆盖所有剂量的组合整组留出，属于T2而非T1。其训练PCA仅拟合训练细胞；使用Union及Wasserstein barycenter两种分布基线，值得补到我们的分布评价。

本轮已启动官方版本固定commit的下载程序，实际状态以 `../data/iNeurons_CellFlow/download_manifest.json` 为准：只有 `downloaded_verified` 才表示大小、HDF头和远端LFS SHA256校验完成。**下载启动不等于已完成，更不等于已生物学审计。** 进度：`logs/download_ineurons.log`。该文件是作者预处理版，训练前仍需检查counts层、既有HVG选择范围、组合/剂量/实验重复字段，不能默认可用于无泄漏raw-count重训。

**本轮最终快照**：下载程序已退出，原因是`download budget/free-space floor`。约15:35复查`/data`仅余133GiB，低于150GiB保护线；iNeuron大文件未写入。本轮实际新增为sciPlex4约1.37GiB＋文献/脚本约32MiB，未清理或移动他人数据。iNeuron状态为“官方元数据/commit/checksum已记录，待释放空间后下载”，不是后台仍在下载。释放足够空间后可执行：

```bash
ROOT=/data/zyfeng/CellFlow/combination_resources_20261012/literature_framework_20261012
cd "$ROOT"
nohup /home/ziyao_feng/miniforge3/envs/cellflow/bin/python -u scripts/download_ineurons.py \
  > "logs/download_ineurons.$(date +%Y%m%d_%H%M%S).log" 2>&1 &
```


---

