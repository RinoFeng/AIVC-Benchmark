# 多扰动组合预测模型：文献精读与适用性总结

日期：2026-10-12。对象：此前下载的19个工具，另纳入已有CellFlow；两份reproducibility仓库不计为独立模型。

## 1. 先说结论

**我们已经有条件开展组合预测研究，但应该问“模型是否学到了多加一个因子的增量和非加和部分”，而不仅是“组合后的表达像不像”。**

优先路线：PBMC用CellFlow＋CPA检验直接免疫应用；Norman用GEARS＋SAMS-VAE＋scDFM检验组合泛化；ComboSciPlex及新增sciPlex4用于双药表达验证。PerturbedVAE/scBIG补充背景分离和模块先验路线。PHAROS是通过正向模型进行目标导向搜索的后续层，不是另一种可直接替换的基础生成模型。

五个不能混淆的概念：

1. 单药×细胞类型、年龄×疾病状态等“条件组合”，不一定是同时给予两种干预。
2. 预测AB后的总体表达，不等于恢复非加和交互。
3. latent相加再非线性解码，不等于表达空间加和；但也不自动证明交互学习正确。
4. 转录组非加和，不等于存活率协同，更不等于治疗获益。
5. 模型代码下载、工程导入、论文验证、我们的正式复现是四种不同状态。

## 2. 阅读范围与证据边界

本轮重点核对了正文Methods、组合实验、split、模型输入输出和可得的补充说明，并与本地官方源码核对。全文、抽取文本与SHA256见 `papers/`、[文献存档清单](tables/paper_archive_inventory.csv)；首次访问失败也保留在 `tables/literature_access.json`，该历史文件不代表后续补取失败。

CPA、GEARS、biolord、scDisInFact、AttentionPert、CODEX采用公开全文XML；scDFM、scBIG、PerturbedVAE、SAMS-VAE、chemCPA、TxPert、PopPert采用公开arXiv正文；Squidiff及PDGrapher取得出版社正文。**TxPert读的是可公开取得的预印本方法，正式版发布信息单独核实，不声称两版完全相同。chemCPA存档为早期公开版本，正式NeurIPS引用与源码另外核对。** PHAROS完整网页抓取403，以公开可检索正文和官方复现说明为依据，不声称逐页审阅了不可取得的全部补充材料。CellFlow结合已有实际运行流程、原论文与官方实现；不是同名的细胞图像生成CellFlow。

以下公式是方便比较的结构示意，不是逐字复写论文代码。论文“优于某基线”的数值不跨论文拼成总排行榜；不同Norman处理版本、留出合同和评价基因数不可直接混排。

## 3. 组合生成模型

### 3.1 CPA：最直接的组合表示基线

**原理**：将细胞状态分成basal表示、干预表示和实验条件表示，用对抗训练减少basal中的干预信息。组合近似为

`z_AB = z_basal + s_A(d_A)e_A + s_B(d_B)e_B + e_context`，`Xhat_AB = Decoder(z_AB)`。

**论文证据**：不仅有单药剂量/条件泛化，还生成A549双药数据并验证留出组合；也有Norman遗传组合。文中部分训练允许其他组合，不应统称“仅单因子训练”。一个未见AB可以由已训练A、B字典组成，但全新因子身份没有可学习字典，不能自动zero-shot。

**对我们**：把cytokine编码为独立成分可适配PBMC，不应把“IFNb+IL6”编码成不可拆分的新类别。无剂量梯度时1+1只表示存在，不是药理等效剂量。关注adversarial去除是否损失细胞类型特异响应，并加入表达加和/强单因子对照。环境应隔离，不直接升级state_env。[论文](https://www.embopress.org/doi/full/10.15252/msb.202211517)、[官方实现](https://github.com/theislab/cpa)。

### 3.2 chemCPA：化学结构外推，而非蛋白因子的现成编码器

**原理**：CPA的离散药物字典改为由分子特征映射得到的embedding，并结合dose scaler；可用L1000预训练后迁移到单细胞读出。

**证据与条件**：核心问题是未见小分子/剂量/细胞背景；CPA扩展实验还检验了Panobinostat相关组合，以及是否保留该单药训练信息。失去单药信息会明显增加难度，不可与“两个单药都见过”的组合任务混排。

**对我们**：用于ComboSciPlex/sciPlex4的化学分支；显式区分有无外部L1000和分子先验。cytokine是蛋白，不能把它的名字或对应基因随便换成SMILES输入。需要蛋白特征的版本属于新适配，不是原版chemCPA。[公开论文版本](https://arxiv.org/abs/2204.13545)、[官方实现及正式引用](https://github.com/theislab/chemCPA)。

### 3.3 SAMS-VAE：稀疏机制移位，适合组合数据量曲线

**原理**：`z = z_basal + Σ a_k(m_k ⊙ e_k)`，用稀疏mask限制各扰动影响的latent维度，再经生成模型得到细胞表达。

**证据**：Norman实验明确比较训练可见组合数量和组合细胞量，包含无组合训练的条件；用平均处理效应和预测似然等指标评价。它不是靠为每个AB单独训练标签才能组合。

**对我们**：很适合作为“有0%、部分组合数据时能否学习”的基准，也适合PBMC因子开关适配。稀疏mask是模型解释，不等于已实验证实通路；latent可加不等于表达必须可加。已有环境导入成功不代表正式训练完成。[全文](https://arxiv.org/html/2311.02794)、[官方实现](https://github.com/insitro/sams-vae)。

### 3.4 GEARS：遗传组合与生物图先验

**原理**：利用基因共表达图、GO相关扰动图及非线性模块，从control与扰动基因集合预测表达变化。

**证据**：Norman双基因评测区分两个、一个、零个组分已见；论文交互分析还有leave-one-combination-out实验，不能等同“训练从未见任何组合”。论文展示了非加和/交互类型及独立fitness关联，主结果多采用top20 DE基因，和我们全基因/Top100/500评价不同。

**对我们**：Norman/Wessels的重要遗传基准。图可传递到未见基因，但共表达图须仅训练数据建立；GO版本和预训练暴露需冻结。CRISPRa、CRISPRi和外源cytokine不是同一操作，不能把IFNB1基因敲动当IFNβ加药。[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11180609/)、[官方实现](https://github.com/snap-stanford/GEARS)。

### 3.5 biolord：本研究应列为学习型加和基线

**原理**：分离已知属性和未知属性，通过组合表示重建/预测状态。

**关键细节**：原论文双基因任务使用单基因和control的平均表达训练，双组合差值由两个预测单基因差值相加。因此其双组合实验成功**不是非加和交互学习的证据**。

**对我们**：保留为有GO等先验的学习型加和对照，对seen0/1任务有价值；不能在分布榜上把均值复制成许多细胞冒充生成分布。药物任务的counterfactual生成能力与此双基因实现也要分开。[Methods全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11554562/)、[实现](https://github.com/nitzanlab/biolord)。

### 3.6 scDisInFact：条件解耦，不是交互专用模型

**原理**：VAE中分离共享生物因子、各条件专属因子及batch；结合重建、MMD、分类与稀疏约束，再切换条件产生表达。

**证据**：多batch、多条件留出预测是主要验证。论文明确讨论条件独立、batch与条件效应关系等假设；强相关条件建议合成一个标签，但合并后未见AB不再自然有可组合表示。

**对我们**：可测试cytokine二值开关，但稀疏设计可能无法识别两因素，更不保证交互保留。只做探索性适配；和CPA/SAMS同合同评测，不因既能整合又能预测就默认更合理。此前256细胞合成测试仅验证工程接口。[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10827746/)、[实现](https://github.com/PeterZZQ/scDisInFact)。

### 3.7 CODEX：干预特异分支与共享解码

**原理**：共享背景编码`e(x)`后经过各干预分支`f_k`，聚合激活分支再共享解码：`yhat = d(Σ a_k f_k(e(x)))`。

**证据**：化学、遗传组合及功能分数任务均有实验；未见干预通过相关已见干预构建proxy，不是无信息地学到新分支。

**对我们**：这是不同于单纯embedding相加的组合基线，值得PBMC/ComboSciPlex第二阶段比较。应单独标明proxy信息来源；组合数据上的counterfactual措辞不意味着能从不配对scRNA恢复真实同一细胞命运。不同读出使用不同训练任务，不能直接共享评价结论。[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11211812/)、[官方实现](https://github.com/sschrod/CODEX)。

### 3.8 CellFlow：已有直接运行证据，但组合特异收益尚不足

**原理**：条件flow matching学习control到目标群体的连续映射；用可组合的条件表示描述干预，关注群体而非真实单细胞前后配对。
**论文组合合同**：iNeuron实验将成分one-hot乘剂量作为条件，训练包含single及部分组合，留出完整AP×DV组合（含各剂量）；训练PCA为30维且仅用训练细胞。论文还比较Union与Wasserstein barycenter分布基线，这比只报control基线更有解释力。

**我们已有证据**：PBMC三个组合分别留出，三折100k、seed42已运行。相对同模型IFNβ-only，IL6、IFNγ、TNFα组合的表达RMSE分别增加2.68%、4.44%、59.31%；第二因子增量总体未稳定优于零增量。部分交互残差指标较好，不能抵消组合总体不优于强单因子的事实。

**下一步**：冻结旧结果为探索集，增加seed和CPA对照；有其他donor训练响应的组合留出与组合×donor双留出分别报告。不能用三个共享IFNβ的组合推出90 cytokine任意组合能力。[原论文](https://doi.org/10.1101/2025.04.11.648220)、[本地正式组合诊断](../../../docs/local_only_research_sources.md#source-cefc419c415043b4)。

### 3.9 Squidiff：semantic向量移位＋扩散解码

**原理**：编码semantic state，计算单扰动相对control的latent差；组合用`z_C + Δz_A + Δz_B`作为扩散生成条件。另有药物结构adapter。

**重要核对**：双基因有scRNA示例；**双药实验使用4i蛋白/形态成像，而不是转录组**，训练control与单药、留出组合。本地notebook的输出维度78也是成像特征，变量名gene_size不能改变其生物读出。

**对我们**：PBMC可作为latent组合路线，必须重训并验证转录组交互，不能把论文双药成功直接解释成双药RNA能力。semantic差值只能从允许的单因子训练数据计算；新donor不能使用其真实treated来估计方向。当前源码依赖/许可文本仍需整理。[出版社全文](https://www.nature.com/articles/s41592-025-02877-y)、[组合复现](https://github.com/siyuh/Squidiff_reproducibility)。

### 3.10 scDFM：表达分布流与MMD约束

**原理**：multi-hot扰动条件＋control；flow matching目标附加多核MMD；基因相关图mask与differential attention用于表达建模。

**证据**：Norman和ComboSciPlex；“additive setting”描述组分可见，不保证无组合参与训练。论文不同段落的简写需落实为精确split索引。附录的100k、hidden512等配置与本地run.sh示例不完全一致，复现时保存实际参数，不能照示例跑完就标为论文规模。

**对我们**：优先新增分布模型，先Norman。MMD训练和MMD评价不能成为唯一有效性证据，应配energy、delta、交互和强单因子基线。表达非配对，不照搬逐细胞MSE当同一细胞误差。[全文及附录](https://arxiv.org/html/2602.07103v1)、[实现](https://github.com/AI4Science-WestlakeU/scDFM)。

### 3.11 scBIG：模块归纳偏置＋latent flow

**原理**：借助基因/通路先验形成模块表示，经module-aware编码器预训练，再用条件flow和生物一致性目标预测。

**证据**：Norman的组合/未见基因设置；模块先验有潜力缓解独立基因建模的限制，但论文结果不是PBMC刺激或疾病迁移验证。

**对我们**：适合检验模块能否提高交互和通路恢复。需要额外先验资源、独立JAX环境；所有预训练表达、模块学习和相关图是否见过测试组合须审查。先跑不带大先验的可运行基线，不能把工程缺资源解释为模型表现差。[全文](https://arxiv.org/html/2602.04901v1)、[会议版](https://proceedings.mlr.press/v306/ruan26b.html)、[代码](https://github.com/ttruan2426-dot/scBIG)。

### 3.12 PerturbedVAE：专门保留弱扰动信号

**原理**：分离背景不变变量`z_i`和响应变量`z_r`，以control对比约束减少背景淹没；用条件机制生成响应变量后解码。

**证据**：论文明确描述single-only训练后输入two-hot做双基因OOD，评价112个双组合，和本地Norman131个双组合并非完全同一个支持集。全表达R²很高不能单独证明交互准确；论文细胞级比较也需核对非配对问题。

**对我们**：与“背景强、第二因子弱”的现象契合，应比较增量/交互而不只比较重建。公开导出评测入口存在stub，正式训练前必须接真实预测与统一指标，不能把程序完成等同评测完成。[全文](https://arxiv.org/html/2605.19343v1)、[会议版](https://proceedings.mlr.press/v306/jiang26ad.html)、[代码](https://github.com/week3ndzZ/PerturbedVAE)。

### 3.13 AttentionPert：全局权重与局部遗传扰动

**原理**：PertWeight建模全局作用，PertLocal建模局部受扰动状态，GO图/Gene2Vec提供先验；输出shift叠加control。

**证据**：按完整干预条件留出，区分seen0/1/2，展示非加和实例。少数基因示例图不是全组合稳定交互的充分证据。

**对我们**：Norman/Wessels可作为GEARS的结构改进对照。需要冻结GO/Gene2Vec信息、核实许可；cytokine必须重新定义干预表示，不能直接套基因模型。[全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11211811/)、[源码](https://github.com/BaiDing1234/AttentionPert)。

### 3.14 TxPert：多知识图谱和背景建模

**原理**：多个图先验学习perturbation embedding，与basal表征结合预测delta/表达；具有不同图组合和encoder变体。

**证据**：公开方法版Norman双扰动使用GEARS划分，跨cell context任务可允许目标context的control训练，不能标成完全未见context。先验和control可用性是能力的一部分。

**对我们**：适合遗传组合及不同先验消融；不是细胞因子直接模型。**本地源码为非商业EULA，药企应用先确认授权，暂不部署。** [公开方法版](https://arxiv.org/html/2505.14919)、[正式论文](https://doi.org/10.1038/s41587-026-03113-4)、[代码许可](https://github.com/valence-labs/TxPert)。

### 3.15 PopPert：值得关注的群体建模，但不是已就绪组合基线

**原理**：预测每基因边缘分布参数，用低秩Gaussian copula建模基因依赖并采样群体；输入主要是群体摘要与干预信息。

**证据边界**：正文重点为遗传/化学单扰动的群体预测，不能因数据名出现Norman就认定双组合被评测。本地遗传预处理将标签映射为单gene index，A+B可能被过滤；还存在全矩阵dense和control汇集接口需审查。

**对我们**：先做群体分布方法参考，不放入组合主榜。若添加multi-hot/集合编码属于新实现，需要独立消融和完整测试。[论文](https://arxiv.org/html/2609.01357)、[源码](https://github.com/whd1125/PopPert)。

## 4. 目标导向搜索不是同一类模型

### 4.1 PDGrapher

利用proxy因果图，联合response prediction与perturbagen discovery；从疾病/目标状态中寻找目标基因集合。论文用LINCS遗传/化学数据及网络评价，**一个多靶点药物对应一组靶基因，不必然等于真实同时给了多种药物**。PPI也是proxy，不是已知真实因果图。

适合单独做靶标集合检索，不与单细胞AB表达直接同榜。需要疾病—处理签名和药物靶点映射；当前SLE observational数据不构成真实治疗组合验证。官方处理包约20.2/34.7GiB，主要是已处理tensor而非新的组合scRNA真值，本轮只记录，不批量下载或反序列化。[全文](https://www.nature.com/articles/s41551-025-01481-x)、[遗传包](https://zenodo.org/records/15375990)、[化学包](https://zenodo.org/records/15390483)。

### 4.2 PHAROS

复用冻结State逐药预测，用`F_B(F_A(X))`近似组合状态，再向目标状态搜索；加入源/目标支持域检查。它不重训基础模型，代码层是搜索与可靠性控制。

论文/公开复现包括ComboSciPlex和sciPlex4；临床肿瘤应用被标为域外探索。作者复现说明中部分sciPlex4实验合并剂量；我们新增数据应先保留剂量，再决定能否构成同剂量四臂。

适合后续“疾病相关组合筛选”，但AB/BA顺序敏感性、串联累计误差和目标泄漏必须报告。用真实AB作为目标的检索是已知响应归因；用疾病状态定义目标是另一应用，两者不可混称治疗验证。当前完整全文抓取受限，结论仅覆盖可核实公开内容与复现代码。[预印本](https://www.biorxiv.org/content/10.64898/2026.09.08.749477v1.full)、[代码](https://github.com/jbezney61/PHAROS)、[复现](https://github.com/jbezney61/PHAROS_reproduce)。

## 5. 功能协同模型单列

| 工具 | 输入和机制 | 输出／验证 | 对当前任务的用途与限制 |
|---|---|---|---|
| DeepSynergy | 两药化学描述符＋细胞系基础表达；MLP；交换药物顺序增强 | O’Neil药物协同分数 | 强功能对照，非RNA生成；未见药/细胞系明显更难 |
| MatchMaker | 药物化学信息与细胞系表达，学习药物—背景表示再联合 | DrugComb协同回归 | 去掉数据库重复、分别留出药对和cell line；不与DE recovery比较 |
| MARSY | 两药LINCS签名＋细胞系表达，多任务表示 | 协同＋两个单药响应标签 | **Ri1/Ri2是训练目标，不是默认推理输入**；LINCS签名是额外信息，须与化学结构-only分支分开 |

来源：[DeepSynergy全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5925774/)、[MatchMaker作者论文](https://yoksis.bilkent.edu.tr/pdf/files/15293.pdf)、[MARSY全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10359108/)。MatchMaker本轮方法范围以作者公开论文及官方实现为准；没有重跑这些模型。DrugComb、DrugCombDB、O’Neil共享记录严重，不能互称独立外部验证。

## 6. 本轮发现的数据及决定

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

## 7. 最值得借鉴的结论

- **最有价值的实验不是堆模型，而是信息合同清楚的对照。** 比较时要同时冻结single可用性、是否训练过其他组合、是否有目标donor control、外部图/预训练等。
- **不同模型适合不同问题。** PBMC优先通用组合表示；遗传模型验证seen0/1/2；化学结构模型才适合未见小分子；搜索模型放在通过正向验证之后。
- **需要证明组合特异增益。** 相对不变化好还不够；应超过强单因子、真实单因子加和（当可用）、模型自身单因子加和。
- **失败也有信息。** 若真实interaction本身不可重复，应给出“不足以评价”的结论，而不是强行对复杂模型排出协同能力名次。
- **SLE仍是后续假设生成，不是主评测真值。** 应先在真实四臂数据证明组合增量，才能讨论候选排序的参考价值。

可执行的任务定义、基线公式、指标和资源策略见[研究框架](02_benchmark_research_framework_zh.md)。新增数据状态见[数据补充](03_new_data_audit_zh.md)。
