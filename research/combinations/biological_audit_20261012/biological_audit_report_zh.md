# 组合扰动数据生物学审计与训练／验证用途分级

日期：2026-10-12。范围：本次资源清单中的全部已下载数据，以及此前已完成分析的 Dong/CINEMA-OT PBMC。未整体取得的“32研究文献汇编”不计入已审计实验库。

## 1. 执行结论

**数据可以支撑组合预测研究，但不能合并为同一种生物学任务。最重要的区分是：预测组合后的表达，不等于预测非加和交互，更不等于预测治疗协同。**

| 建议 | 数据 | 当前可回答的问题 |
|---|---|---|
| 优先方法学训练与组合留出 | Norman | 已见单基因效应能否推广到未见双基因组合；需要额外检验交互稳定性 |
| 优先直接免疫场景验证 | 已有 PBMC | IFNβ 与另一个细胞因子的组合预测；不能推广为所有 cytokine 或 SLE 疗效 |
| 第二条小分子表达验证线 | ComboSciPlex | A549 中双药表达预测；仅7个组合可直接构建完整实测四臂基线 |
| 完成表达对象整理后训练 | Wessels/CaRPool-seq | 同一 THP1 背景中的双基因敲低、分化相关调控；需处理单因子低覆盖和guide效应 |
| 辅助机制验证 | GSE171170、GSE24767 | 角质形成细胞中 TWEAK/TNF/IL17 交互；不提供单细胞生成或患者迁移真值 |
| 专门方法分支，不直接当常规双组合真值 | GSE221321 | 压缩筛选、模块效应、多guide解混；cell-pooling观测不是同一细胞接受组合 |
| 独立的功能协同支线 | O’Neil、NCI-ALMANAC、DrugComb/DB、MARSY | 存活／生长抑制或协同评分预测，不能用来评价 RNA 分布生成 |
| 暂不做严格三阶交互验证 | DrugCombDB 三药表 | 可探索三药终点，但缺完整同剂量八臂 |

本轮未启动新模型训练，也未修改原始文件。已有PBMC的模型结论复用此前报告；其余新增结果为数据设计审计和描述性信号检查。

## 2. 审计标准与证据边界

依次检查：生物体系 → 干预类型 → 读出 → 对照／单因子／组合覆盖 → 剂量时间 → 重复与批次 → 输入尺度 → 真值可重复性 → 数据泄漏 → 可执行任务。

- **双组合四臂**：同一背景下的 C、A、B、AB。合并后的四臂齐全，只是必要条件；剂量、时间、技术批次和重复来源仍需核实。
- **三组合八臂**：C、A、B、D、AB、AD、BD、ABD，要求剂量对应一致。
- 每臂至少20细胞只是本次稳定性标记，**不是功效计算、显著性门槛或cell-eval硬性要求**。低覆盖组应保留并标注，不静默删除。
- 随机把细胞分半只检验技术重复性。测序lane、GEM group、不同guide不自动等于独立donor。
- 本报告的“可训练”指能构建明确的监督任务，不代表数据已证明模型有效，也不代表所有原始质量控制已完成。
- 全库化学结构级去重、所有guide敲低效率复核、重新doublet鉴定、临床有效性以及商业使用授权审查尚未完成。

## 3. 单细胞表达数据

### 3.1 Dong/CINEMA-OT PBMC：最贴近当前cytokine方向

**本地规模**：103,518细胞、21,819原始基因，3 donor、2时间、7细胞类型、10条件。三个双组合是 IFNβ+IL6、IFNβ+TNFα、IFNβ+IFNγ。来源：[Dryad原始发布](https://datadryad.org/dataset/doi:10.5061/dryad.4xgxd25g1)。

组合×donor×时间×类型共126层：63层四臂均≥20；34层非空但至少一臂偏少；29层缺臂。不能把126层当126个独立生物重复。部分对照层仅1–10细胞，尤其会放大交互残差噪声。

**用途**：保留为免疫组合的直接证据；同时做“组合留出”和“组合×donor双留出”，两种泛化难度分别报告。现有三折评测是组合留出，不是新donor外推。

**已有模型证据**：相对同模型IFNβ-only，CellFlow三个组合的表达RMSE分别增加约2.68%（IL6）、4.44%（IFNγ）、59.31%（TNFα）。部分交互残差指标有改善，但整体尚未证明稳定的第二因子特异增益。不能只拿较弱的加和基线证明组合成功。详见[组合特异性评测](../../../docs/local_only_research_sources.md#source-cefc419c415043b4)。

**局限**：三个组合共享IFNβ，只有三个donor；不是疾病患者给药实验，也没有剂量组合矩阵。不能由此推导SLE治疗组合排序的可靠性。

### 3.2 Norman：组合泛化的优先方法学基准

**本地版本**：111,255细胞×19,018基因；105单基因、131双基因、1对照；K562、CRISPRa。8个GEM group是技术组织，不是8名患者。来源：[GSE133344](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344)。

131组合均有全局四臂；8×131=1,048个批次组合层中843层四臂均≥20。每条件细胞数54–11,835，中位354，对照11,835；应组合等权，不能只做细胞数加权。counts为非负整数，X为处理值；训练计数模型应使用counts。

**本轮新增信号检查**：从counts统一total10k+log1p，固定42/43/44三个seed在各条件内分半。先对每组合三个seed取中位，再在组合间取中位：整体响应分半cosine为0.839，交互残差仅0.293。跨GEM group四臂各≥20的比较覆盖114组合；先在每组合批次对内取中位、再在组合间取中位，响应cosine约0.603、交互约0.102。

这说明交互目标更难稳定估计，**不是证明没有遗传交互**。技术批次与抽样噪声、扰动效率、细胞状态组成都可能贡献；本轮不能单独归因。

**可执行任务**：组合整组留出，明确“两组分已见／一个未见／两个未见”；以均值delta恢复为主任务，稳定交互子集为另一个任务。不能按测试表现选择“容易组合”。GEARS类遗传组合任务和通用组合生成模型可在此比较，但CRISPRa不能与cytokine刺激视为同一干预。

### 3.3 ComboSciPlex：表达组合可训练，四臂覆盖有限

**本地规模**：63,378细胞×27,518基因；A549、1对照、6单药、25双药。25个组合中仅7个有完整实测四臂。每条件476–3,298细胞，中位1,963；主要问题是缺单药，而不是总细胞少。来源：[发布文件](https://exampledata.scverse.org/pertpy/combosciplex.h5ad)、[CPA论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10258562/)。

原split中train/test覆盖同一批27条件，分别49,653/5,516细胞；ood为5个独立条件共8,209细胞。随机test不能当未见组合外推。五个OOD条件是Dacinostat+Danusertib、Givinostat+Cediranib、Panobinostat+Alvespimycin、Panobinostat+SRT2104、SRT2104+Alvespimycin；其中前两个在当前文件缺对应完整单药，后三个具备。不能把这5个条件一律称为“两种单药均有实测”的任务。

**信号检查**：7个完整组合的整体响应分半cosine中位0.967，交互0.825；在本次log尺度下，加和的RMSE优于两个真实单药中较好者的组合数为0/7。说明该子集的非加和偏离可以重复，但简单加和不是强基线；不等于已证明药物治疗协同。

**可执行任务**：先在7个完整组合上做四臂交互和同信息基线；其余18组保留为不同输入覆盖的表达任务。缺单药不可填零，也不可暗中拿其他来源／剂量的单药替代。当前obs不足以完整确认剂量和暴露时间，严格生物交互分析还要补实验合同；本次数字属于按condition标签的描述性分析。

### 3.4 Wessels/CaRPool-seq：有guide重复，但单因子覆盖较弱

**本地THP1目标集**：30,707注释细胞、20,639表达基因，187个GenePair＝158双靶标+28单靶标+1阴性；Dual 28,095、Single 2,188、NT 424。28个单靶标并非全部有效调控靶点，设计包含26调控因子及2个阴性对照基因。[GSE213957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213957)、[原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10030154/)。

原始表达包含71,981个lane×barcode，已验证目标30,707条全部能精确连接；剩余41,274条不能未经注释直接加入THP1任务。应只选Gene Expression；413个Guide Capture特征、HTO不得作为表达输出，避免直接暴露干预标签。辅助ADT可以单列机制验证。

158组合均有全局四臂，但只有142个各臂≥20；按4个lane拆分仅126/632层合格。MYB单因子15细胞，多个单因子仅数十。141/158双组合有至少两个CRISPR.Array；115/158满足至少两array且每个已观察array组均≥20。**array重复有利于检查guide稳健性，但不是donor泛化。**

**训练前必做**：构建表达h5ad、全MTX数值扫描、按lane核对阴性控制、guide效率与同靶点不同array一致性。不得因单因子稀少直接删除，否则四臂丢失。后续可以组合留出、array敏感性验证及分化相关通路检查；当前不把原始包称为开箱即用训练集。

### 3.5 GSE221321：压缩筛选不等于大规模高覆盖双组合

本轮已解包4份h5ad和4份设计矩阵，逐一核对barcode顺序及活跃靶标数，均一致。GSM进一步确认Cas9-KO与dCas9-KRAB-KD分支均经过PMA诱导分化、随后LPS 100 ng/mL刺激3h；并非未刺激原代PBMC。598有效靶基因+non-targeting/safe-targeting两种控制，设计矩阵共600行。X抽样显示非整数处理值，未发现counts层；不能直接假设为原始计数。[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221321)、[最终论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11035494/)。

| 分支 | barcode数 | 基因数 | NT-only | 严格纯双靶条件 | 四臂各≥5 | 四臂各≥20 |
|---|---:|---:|---:|---:|---:|---:|
| KO conventional | 86,956 | 16,952 | 4,932 | 5,637 | 0 | 0 |
| KO cell-pooled | 32,700 | 14,387 | 1,049 | 7,970 | 0 | 0 |
| KD conventional | 66,283 | 18,017 | 2,645 | 3,384 | 34 | 0 |
| KD guide-pooled | 24,192 | 15,668 | 476 | 4,732 | 1 | 0 |

“严格纯双靶”指恰好两个不同有效靶基因，且不混入NT/safe控制guide；单因子采用同样纯标签规则，NT-only作对照。此定义是保守审计子集，不是所有可能分析的唯一标准。控制guide混入与重复同靶guide不应静默等价处理。

**关键生物学区别**：cell-pooling可能把多个细胞转录物装入同一观测，不能当作一个细胞接受多个基因扰动；guide-pooling才是在同细胞多guide，但具体随机基因对重复很少。KD分支有Run1/Run2，却同时存在低／高MOI、不同通道条件，不能忽略协议混杂。

原论文也采用模块层面聚合来提高交互分析功效，不能拿随机多靶barcode数冒充数千个高功效组合。作者FRPerturb推断效应可以作方法参考；若效应由全数据推断而来，再当作留出组合真值会引入信息泄漏。

**用途**：conventional单靶分支可作同平台单扰动训练；guide-pooled用于专门多靶模型／模块交互；cell-pooled用于压缩测量重建。暂不加入常规双组合单细胞生成主榜。

![随机多靶观测的靶标数分布](figures/compressed_target_multiplicity.png)

## 4. 新增表达信号诊断如何计算

对ComboSciPlex和Norman，使用全部可用基因，由原始counts逐细胞计算 `x=log1p(10000*counts/total_counts)`。令各条件平均向量为μ：

```text
整体响应：delta_AB = mu_AB - mu_C
加和参考：delta_add = (mu_A - mu_C) + (mu_B - mu_C)
交互残差：I_AB = mu_AB - mu_A - mu_B + mu_C
加和误差：RMSE(delta_AB, delta_add)
真实较好单药参考：min[RMSE(delta_AB, delta_A), RMSE(delta_AB, delta_B)]
```

| 数据 | 完整组合 | 响应分半cosine中位 | 交互分半cosine中位 | 加和优于真实较好单因子 |
|---|---:|---:|---:|---:|
| ComboSciPlex | 7 | 0.967 | 0.825 | 0/7 |
| Norman | 131 | 0.839 | 0.293 | 84/131 |

![整体响应与交互的技术重复性](figures/response_vs_interaction_repeatability.png)

图上每点为组合；颜色越亮表示交互范数／响应范数越大，仅作辅助编码。三次分半不是三次实验；技术批次内共享偏差可能使相关性偏乐观。较好真实单因子是查看AB后选出的oracle诊断，不是无需AB的部署基线。正式测试需提前固定选单因子的规则。

这里未作DE显著性检验、未验证靶点效率、未使用独立生物重复，不能把数值当因果交互结论。log尺度加和与线性尺度加和假设不同；应冻结主尺度并补线性尺度敏感性分析。当前表不与不同gene-space的RMSE混排。

## 5. Cytokine bulk数据：机制辅助而非单细胞训练

### 5.1 GSE171170：TWEAK协同炎症反应

38,500 feature×18样本，control/TWEAK/TNF/IL17/TWEAK+TNF/TWEAK+IL17各3重复。GSM记录确认：人新生儿原代角质形成细胞，TWEAK 100 ng/mL、IL17A 100 ng/mL、TNF 10 ng/mL，48h，三重复培养孔。**不应写成三个独立donor。** [GEO实验资料](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171170)。

可研究2个组合的bulk非加和效应、炎症通路放大与角质形成细胞背景。counts可用于规范bulk分析，但培养孔的p值不代表人群可重复性。与PBMC差异包括组织来源、细胞状态、剂量和48h终点；不能将其作为PBMC/SLE预测的直接表达真值。训练复杂生成器的独立实验条件过少，优先作机制验证。

### 5.2 GSE24767：IL17×TNF，剂量与样本配对有价值

48,802探针×22表达样本，另22列Detection P值，不是48,802个基因或44个样本。GSM确认IL17 200 ng/mL，TNF 1或10 ng/mL，24h。Culture ID1/2/3各有六条件：control、IL17、两个TNF剂量、两个对应组合；ID4/5仅control和IL17。因此两个剂量各只有3个完整配对四臂，不是5个完整重复。[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE24767)。

原文件名为non-normalized；作者GSM描述采用lumi、先批次内后跨批次quantile normalization，不意味着下载的非标准化矩阵已处理。须结合检测P值、探针注释及culture/batch映射处理，不能套RNA-seq counts模型。RAW.tar实际仅平台bgx注释，不是完整原始扫描包。

元数据存在一处模板冲突：title/cell type写keratinocytes，但extract protocol写macrophages；报告保留该问题，以主要实验设计解释，不静默修改为已完全核实。用途为配对剂量机制辅助，非单细胞训练。探针到基因映射、规范标准化与批次敏感性仍待完成。

## 6. 功能协同资源：必须另设任务

| 资源 | 本地量级 | 可以做 | 主要限制 |
|---|---|---|---|
| O’Neil整理版 | 23,052标签行；38药、39细胞系、583无序药对；22,737药对×细胞键 | 复现药物功能协同、冷药对／冷细胞系划分 | 作者特征不等于scRNA；重复键需同折；pickle未执行 |
| NCI-ALMANAC当前评分版 | 5,355行、5,242唯一NSC药对、105 NSC、60细胞列；306,365有效评分 | 功能协同与细胞背景泛化 | 当前版本不是原论文计数；不是完整原始剂量曲线 |
| DrugCombDB双药 | 498,865评分行、405,749药对×细胞键；6,103,237响应行 | 剂量响应／协同模型 | 含ONeil/ALMANAC；93,116重复键；不同标签定义与协议混杂 |
| DrugComb v1.5 | 1,432,351行；其中739,557个不同双药记录 | 多研究协同、跨研究验证 | 692,387单药行、407同药配对；汇总没有实际dose坐标／暴露时间 |
| MARSY整理子集 | 86,348行×10字段及作者特征／划分 | 严格复现作者任务 | 不是新独立实验；Ri1/Ri2等单药响应特征带额外信息，必须披露 |
| DrugCombDB三药 | 1,860行、9名义三药、5细胞系 | 探索三药存活／凋亡终点 | 只有1,044条三药剂量均正记录；当前八臂不全 |

来源：[DrugComb v1.5发布](https://zenodo.org/records/15235991)、[DrugCombDB](http://drugcombdb.denglab.org/)、[O’Neil整理资源](https://www.bioinf.jku.at/software/DeepSynergy/)、[NCI发布](https://discover.nci.nih.gov/cellminer/download/processeddataset/DTP_NCI60_ALMANAC_COMBO_SCORE.zip)、[MARSY](https://github.com/Emad-COMBINE-lab/MARSY)。

### 6.1 来源重复不能当外部验证

DrugComb不同双药部分有634,943药对×细胞键、73,108药对、288细胞名、4,268药物名；4,187键出现在多个study。按小写名称规范化匹配，与O’Neil共享6,732键，与DrugCombDB共享237,092键。O’Neil和DrugCombDB另有19,822/22,737键重合（87.18%）。**这些是名称键重叠，不是所有实验记录或化学结构完全相同的证明，也不是完整去重。**

跨库训练测试应追溯原study、标准药物结构、细胞ID、剂量时间与plate，不应仅按文件来源划分。DrugCombDB响应表中一些值超0–100，可能来自响应定义/噪声；不能未经查定义直接裁剪。不同ZIP/Bliss/Loewe/HSA分数不能当同一个标签。

![DrugComb各study中真正不同双药记录占比](figures/drugcomb_study_composition.png)

### 6.2 三药表为何暂不适合三阶交互

严格在名义三药×细胞×replicate内寻找同剂量八臂，1,044条三药正剂量记录中0条完整。进一步放宽为同细胞×replicate、跨名义标签共享同药同剂量对照，仍为0条完整；其中1,026条只有4个可用臂，18条只有3个。此放宽本来也只能作为上限，因为相同replicate编号未必表示同一plate。

因此可以拟合三药终点，但不能可靠分解纯三阶交互。缺臂不能用0填补，也不应以理论单药乘积代替实测后宣称验证成功。

## 7. 推荐冻结的训练与评测合同

1. **分任务，不拼总榜**：原代PBMC cytokine、肿瘤细胞小分子、遗传组合、bulk机制、功能协同五条线分别报告。
2. **组合留出**：同一无序组合所有细胞／重复整组留出；另设donor、细胞背景或study留出，不将随机细胞test包装成外推。
3. **只在训练折拟合预处理**：gene空间、HVG、PCA、特征标准化、超参数和guide筛选规则均冻结。不得用测试AB挑适合模型的组合。
4. **分清模型输入信息**：control-only、目标背景真实单因子可用、化学结构可用是不同任务。oracle较好单因子只作诊断，不与可部署基线混淆。
5. **分层指标**：整体delta cosine/RMSE；关键基因effect-size及方向恢复；固定PCA的energy/MMD；第二因子增量 `AB-A`；交互 `AB-A-B+C` 相对零交互／加和的gain。弱交互层cosine单独标注。
6. **强基线必须齐全**：不变化、预先指定单因子、训练内选择的单因子、加和，以及同模型AB对同模型A的直接增益。真实较好单因子作为oracle上限另列。
7. **避免伪重复**：donor/实验为不确定性单位；无足够独立重复只报描述性区间或技术稳定性。不同guide/lane有助排查技术偏差，但不等于患者泛化。
8. **完整支持集与稳定子集并列**：包括缺臂、低细胞、弱效应组，不把过滤后的高分冒充全数据性能。

## 8. 执行优先级与资源策略

| 优先级 | 工作 | 通过／失败后如何处理 |
|---|---|---|
| P0 | 固定Norman组合留出、组分seen/unseen合同；完成批次敏感性后训练 | 响应任务可以推进；交互不稳定组合仍报告，不作强机制结论 |
| P0 | 在已有PBMC相同冻结划分上加入第二模型与多seed | 必须看第二因子增益，不能只胜加和；不稳定则维持探索性结论 |
| P1 | ComboSciPlex核实剂量时间和缺单药；先7完整组合 | 无法核实则仅表达条件预测，不声称严格药理协同 |
| P1 | Wessels建对象、MTX QC、guide/lane检查 | 标签或guide不一致时降为机制辅助，不强行合并 |
| P1 | 两套bulk建立配对处理及通路交互 | 作为组织特异支持；不能据此替代PBMC结果 |
| P2 | DrugComb/DB等化学结构级去重，单独功能任务 | 未追溯study不作跨库独立验证 |
| P2 | Compressed数据模块／多guide专用任务 | 不纳入标准双组合主榜；cell-pooling不作单细胞真值 |
| 暂缓 | 三药高阶机制结论 | 补足八臂和plate合同后再评估 |

本轮新信号检查采用稀疏矩阵一次读取和稀疏聚合，没有将大矩阵转为全细胞×全基因dense。新增解包约3.3 GiB，可复用，不改变已有训练环境。后续先分别运行单个数据集，不需要把所有资源同时装入内存。

## 9. 产物、复现与尚未完成项

本报告升级此前[数据完整性与格式审计](../../../docs/local_only_research_sources.md#source-cc680abd4dd65647)，并补齐其中GSE221321、DrugComb v1.5和三药覆盖的待审计部分。23/23下载文件完成不等于23个独立实验，也不等于所有下游生物质控完成。

- `audit.json`：本轮DrugComb、Compressed、Wessels、严格三药审计；errors应为空。
- `followup.json`：GSM样本设计、三药跨标签上限、ComboSciPlex原split。
- `signal_summary.json`：Norman/ComboSciPlex表达与交互技术稳定性。
- `tables/data_use_decisions.csv`：各数据的用途、优先级和训练前条件。
- `tables/`：逐组合、guide、样本和study明细，便于追溯，不仅是汇总。
- `figures/`：本轮三张审计图；旧报告另有七张覆盖/QC图。
- `../scripts/biological_audit_core.py`、`biological_audit_followup.py`、`biological_signal_audit.py`：可复现审计。
- `../logs/biological_audit_core.log`、`biological_audit_followup.log`、`biological_signal_audit.log`：执行日志。

重新执行计算（已执行完成，无需现在重跑；使用已有下载和metadata）：

```bash
cd /data/zyfeng/CellFlow/combination_resources_20261012
PY=/home/ziyao_feng/miniforge3/envs/cellflow/bin/python
mkdir -p logs
for s in biological_audit_core biological_audit_followup biological_signal_audit finalize_biological_audit; do
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 "$PY" -u "scripts/$s.py" \
    > "logs/${s}.$(date +%Y%m%d_%H%M%S).log" 2>&1 || break
done
```

历史GSE24767 full-text下载曾超时，未作为本报告证据；本次使用完整22样本brief metadata。GSE171170使用完整18样本metadata。`prepare_biological_audit.py`已改为小型brief、`.part`原子落盘，避免把未完成下载当作有效metadata。

**剩余边界**：本轮没有重跑所有数据的DE、通路富集、guide效率估计、独立重复生物学验证或新模型训练。Wessels全MTX数值QC、ComboSciPlex精确剂量时间、bulk正式标准化、跨库结构级去重和许可核查均明确保留为训练前工作。最可用的结论是资源与任务的对应关系、覆盖不足及信号可靠性，而不是新的疗效结论。
