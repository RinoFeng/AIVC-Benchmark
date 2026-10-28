"""Narrative rewrite from completed experiments; no fitting or prediction."""
from pathlib import Path
import csv,json,hashlib,datetime,shutil,re,html
import pandas as pd
import mistune
from PIL import Image
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008');A=R/'state/sle/analysis';O=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_mapping_review_20261009')
p=A/'SLE90_formal_model_results_20261009_zh.md'
backup=p.with_suffix('.before_narrative_rewrite_20261010.md')
if not backup.exists():shutil.copy2(p,backup)
def table(df):
 def f(x):
  if pd.isna(x):return '未定义'
  return f'{x:.4f}' if isinstance(x,float) else str(x).replace('|','/')
 return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(f(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))+'\n'
rank=pd.read_csv(A/'rankings_with_consistency.csv');summary=pd.read_csv(A/'cohort_summary.csv');scope=pd.read_csv(A/'prediction_scope.csv');pc=pd.read_csv(A/'parse_context_metrics.csv').groupby(['method','donor'])[['cosine','distance_gain']].mean().reset_index();pc=pc[pc.method.ne('No_change')]
text='''# 从共同表示到SLE细胞因子筛选：scANVI–State完整研究报告

**更新日期：2026-10-10。** 本文以已经完成的全类型reference、原规模State及SLE90因子预测为主线，重新组织研究动机、实验设计、结果与启发。早期方法仅用于解释路线选择，不把旧六类pilot结果当作本轮正式模型结果。图片直接复用本轮正式输出；本次整理不新增拟合或预测。

## 摘要：我们解决了什么，还没有解决什么

本项目希望将Parse-PBMC中学到的细胞因子效应迁移到公开SLE单细胞数据：读取对照细胞状态，预测90种细胞因子的作用，再与患者疾病状态比较，为后续筛选提供候选。

当前采用**Parse训练细胞＋SLE合格Healthy共同训练scVI/scANVI reference，冻结后只用Parse训练State**的方案。SLE并没有提供cytokine刺激真值，因此State的干预规律仍全部来自Parse，不是两个数据集共同监督了干预预测。

实验已完成reference、全量编码、150,000步State训练、Parse测试及395,601个Healthy细胞的90因子预测。主要发现如下：

| 问题 | 已观察到的结果 | 结论等级 |
|---|---|---|
| 两域能否放入同一表示？ | 已实现统一128维编码，主要类型在UMAP中占据大致对应区域 | 工程可行、部分类型结构保留 |
| 是否消除了来源差异？ | 14个可评估类型的留出域AUROC接近1；SLE类型识别低于Parse | 尚未实现充分跨域兼容 |
| State是否提供额外预测价值？ | Parse测试cosine 0.446、gain −0.026，低于真实效应搬用0.485、0.123 | 当前内部评估不支持优于强基线 |
| SLE可以筛出哪些方向？ | IFN-alpha1在C2/C4 Managed与C3 Flare居首；部分IFN因子反复靠前 | 疾病方向候选，不是因果靶点 |
| 是否准确模拟了疾病变化？ | 四组目标的90因子汇总均无正distance gain | 尚无可靠疾病重建证据 |

**总体定位：这是一条可复现的跨域候选生成与可靠性评估流程，目前不是已经验证的患者级药效预测系统。**

## 1. 为什么要做这项研究

### 1.1 从benchmark走向实际应用

先前的Parse留出donor/类型评估主要回答模型能否在相近实验体系中泛化。实际早研应用更进一步：新的患者样本来自不同平台、处理流程和生物背景，模型是否仍能利用这些患者细胞的信息？

设想的应用不是直接预测一个临床终点，而是做早期筛选：

```text
SLE数据中的Healthy细胞
→ 模型分别施加90种虚拟细胞因子刺激
→ 得到各因子的预测变化方向与幅度
→ 与同cohort患者Managed/Flare的变化比较
→ 输出需要后续验证的疾病相关方向及候选
```

这里的Healthy来自公开队列，不默认与每位患者配对，也不是每位患者的非病灶组织。Disease−Healthy同时包含疾病、个体差异和可能的处理差异；它不是某种cytokine的真实实验响应。

### 1.2 为什么必须检验迁移，而不能直接排序

输入均值、检测率和基因覆盖与Parse不同，原模型可能在训练范围外工作。即使输出了漂亮的排名，也可能只是训练域的平均效应，或不同表示对疾病方向的偏好。因此实验必须同时检查：

1. 基因、counts和身份合同是否正确。
2. 共同表示是否保留细胞身份及扰动信息。
3. State是否比简单效应搬用更好。
4. 排名在不同cohort、donor和处理合同下是否稳定。
5. 分数是否支持绝对改善，而不只是“总能排出第一名”。

## 2. 数据、划分与实际覆盖

### 2.1 两套数据提供的证据不同

| 数据 | 本地范围 | 对本项目提供什么 |
|---|---|---|
| Parse-PBMC | 9,697,974 cells，18类型；训练部分8 donors、6,182,854 cells | PBS及真实cytokine干预，为State提供监督 |
| Science SLE（PMID35389781） | 1,263,676 cells；Healthy、Managed、Flare、Treated | Healthy用于表示学习/输入，疾病用于观察性评价 |
| 本轮共同基因 | 17,517个无歧义overlap | 固定counts列身份与顺序，不是沿用旧17,521或6000基因缓存 |

SLE原始`X`含缩放值；reference使用审计确认的`raw/X` counts，不把缩放负值作为计数输入。只有相容的细胞注释映射到Parse标签；其余保留Unknown，不强行补标签。

### 2.2 Cohort为什么要区分

C1/C2未抗体染色，C3/C4分别有不同抗体面板的Mux-AbSeq/CITE-seq处理背景。这些是已知实验差异，但现有分析不能把RNA域差异因果归结到某一个环节。

| Cohort | 主要状态与用途 | 限制 |
|---|---|---|
| C1 | Healthy；提供域覆盖和预测稳定性参照 | 没有同cohort疾病目标，不做跨cohortDisease−Healthy |
| C2 | Healthy、Managed；主要方向发现 | 与C4存在Managed患者ID重叠 |
| C3 | Healthy、Managed、Flare、Treated | Managed仅4人，低功效；本轮不分析Treated治疗效应 |
| C4 | Healthy、Managed；留出拟合后的检查 | 历史上已多次观察，不能称新的盲测 |

C2与C4有26位Managed donor ID重叠。其排名相关性不等于独立患者复现；本轮另做C4目标去重敏感性，但身份别名仍需完整crosswalk确认。

### 2.3 不混淆训练、编码、预测和展示范围

- Reference拟合：6,182,854个Parse训练细胞＋316,021个合格C1–C3 Healthy细胞，共6,498,875；SLE拟合55个donor标签，排除了C4身份重叠和不确定身份。
- 全量编码：Parse及SLE全部细胞均编码；这不代表所有SLE类型都具备可靠对应。
- SLE预测：仅14个可匹配类型的395,601个Healthy细胞，共1801个cohort×donor×类型；不设每层细胞上限。
- Healthy总数486,418中另90,817个细胞因类型不兼容/不确定不进入State。
- UMAP：从既有QC抽样中取10万细胞，仅用于展示，不等于训练只用了10万细胞。

原预测含99个Healthy donor标签，其中`ICC_control`不是可直接视作独立受试者的普通ID。排除其1276细胞、14 contexts后，为98个donor标签、394,325细胞；不因此宣称已排除所有身份别名。

本轮预测覆盖如下，cohort间donor数不可直接相加：

'''+table(scope.rename(columns={'cohort':'Cohort','cells':'Healthy细胞','contexts':'预测context','donors':'Donor标签','types':'可匹配类型'}))+'''
## 3. 为什么从Adapter转向Joint Reference

### 3.1 早期尝试提供了哪些启发

| 路线 | 想解决的问题 | 历史观察与启发 |
|---|---|---|
| 表达/SE adapter | 不改原模型，只修正SLE输入 | 均值可变得很像，但截断、幅度和结构保留有风险；高Pearson不等于可靠响应 |
| Harmony、BBKNN | 用成熟工具诊断/改善整合 | 图结构或低维校正不自动兼容原State输入与decoder；强混合可能来自算法建图约束 |
| Symphony / scArches query mapping | 固定Parse reference后映射SLE Healthy | 早期有encoder未变化的工程合同问题；修复后仍有明显域差异 |
| 基因空间与donor验证 | 排除HVG太少、单个困难donor等解释 | 扩基因改善部分内部扰动保留，但未单独解决跨域 |
| Joint reference pilot | 让表示学习阶段见到两域 | 局部类型对齐改善，促使开展当前全类型、原规模验证 |

这些不是相同数据、相同抽样下的统一排行榜。本轮正式结果也不能从旧六类pilot直接推断。

### 3.2 当前到底采用哪一种训练路线

```text
Parse训练donor：PBS＋所有合格cytokine刺激细胞
                         ＋
SLE合格C1–C3 Healthy：仅对照，不含Disease或C4
                         ↓
              联合训练scVI → scANVI
                         ↓
                 冻结reference encoder
                         ↓
       Parse、SLE Healthy和Disease编码到同一latent
                         ↓
       只用Parse的对照/刺激数据，重新训练State
                         ↓
       将SLE Healthy送入State，预测cytokine与PBS
```

**scANVI负责共同表示；State负责学习干预规律。** 共同训练reference不意味着SLE也提供了干预监督。当前C4及Disease通过冻结encoder编码，没有再用它们做query adaptation。

与之不同，旧路线是“Parse先训reference → SLE Healthy做受约束query适配”。本轮不是旧路线的别名，而是新的联合reference和新的State权重；不能直接复用原SE-State。

### 3.3 关键训练合同

Reference为128维、hidden256、2层，计划scVI100/scANVI30 epochs；5%细胞内分层validation不是独立donor验证。按自然细胞数拟合，Parse约占95%，并未做域等权训练；这是可能影响SLE表示的因素，但尚未通过严格消融证明因果。

State为8层hidden768、12 heads、set512、有效batch32，训练150,000步；使用Parse validation选择step135000。训练目标细胞覆盖6,182,764/6,182,854（99.9985%），因此不是旧六类小模型，但也不能说每个训练细胞都作为目标被访问。Reference和scaler冻结，Disease不参与checkpoint选择。

## 4. Reference结果：相同坐标是否意味着相同分布

### 4.1 方法与图的范围

复用正式QC保存的UMAP坐标，不重新拟合。原QC每donor×类型最多256 cells，再全局随机取100,000。包含Parse训练/测试PBS与SLE Healthy，不包含Parse刺激细胞或SLE Managed/Flare。

UMAP基于reference原始128维latent；后面的预测评分基于State固定标准化后的latent。它们不是同一个距离度量。C4未进入reference训练，但进入原联合UMAP拟合，故图是描述性展示，不是冻结UMAP的全新query验证。

![正式reference的来源、cohort和类型分布](formal_reference_umap_panels.png)

**图1解读：** 四个panel使用相同坐标。左上看来源，右上看cohort，下排分别显示两域类型，另一域置灰。B细胞、单核细胞等主要类型位于大致对应区域，支持部分类型结构保留；同一大区域内仍有cohort局部分区。SLE有84,457点、Parse15,543点，所以绿色更多不代表更好混合或SLE占据了整个生物空间。

### 4.2 用高维QC避免只凭UMAP下结论

![类型识别与高维域分离](formal_reference_quantitative_qc.png)

**图2方法：** 类型分类器在Parse训练PBS拟合；domain分类器在类型内区分Parse与合格SLE Healthy，测试Parse留出donor与C4。类型评估样本量不是UMAP的全局10万抽样，Unknown不作为可信标签参与类型准确率计算。

**结果：** Parse Donor1/Test的balanced accuracy约0.897/0.904；SLE C1/C2/C3/C4约0.787/0.772/0.793/0.721。14个可评估类型的留出domain AUROC约0.999999–1；CD8 Memory、HSPC、ILC、NKT缺少可对应query，记为不可评估而非0。

**启发：** 两域可以共享细胞身份结构，但仍有强来源方向。UMAP压缩为二维会隐藏高维差异，因此视觉靠近与AUROC接近1并不矛盾。此结果提示风险，而不是仅凭AUROC宣布预测必然无效；下一步必须看干预预测是否有效。

## 5. State验证：有没有超过直接搬用真实效应

### 5.1 为什么设置这个强基线

若同类型的cytokine效应在donor间已有共性，直接使用Parse训练donor真实平均效应就可能表现不错。State读取新donor细胞应证明它提供了额外价值，而不能只与“不变化”比较。

本轮比较：不变化、Parse训练donor真实delta等权搬用、State预测cytokine−预测PBS。真实测试目标来自Donor3/4/6，使用全部测试细胞和PBS；先cytokine宏平均，再类型宏平均，再donor宏平均。评分均在本轮标准化latent，非DEG显著性指标。

![训练选择与Parse内部评估](formal_training_parse.png)

**图3解读：** 左图是validation energy及选定checkpoint，未用SLE分数选模型。右图显示State与真实效应搬用的对照。训练loss下降或训练完成不等于泛化优势。

| 方法 | Cosine | Distance gain |
|---|---:|---:|
| 不变化 | 零向量，方向未定义 | 0 |
| 真实训练效应搬用 | 0.4846 | 0.1227 |
| State | 0.4456 | −0.0256 |

逐donor结果也需要查看：

'''+table(pc.rename(columns={'method':'方法','donor':'Donor','cosine':'Cosine','distance_gain':'Distance gain'}))+'''
**结果与启发：** 三个donor的State两项分数均低于搬用基线；Donor6的State gain虽为正，也未超过基线。当前平均结果不支持“原规模训练已经获得额外预测优势”。正式模型尚未按17,517基因新合同完成Kang实测验证，旧6k模型的Kang分数不能移植到这里。

这限制了SLE解释，但不阻止按照明确的探索合同观察输出。下文排名不是在科学gate已通过之后作出的临床结论。

## 6. SLE90预测如何形成排名

### 6.1 输入与推理

对每个cohort×Healthy donor×类型，保留全部合格control，seed42洗牌并分成不超过512 cells的集合。同一批细胞和分组分别预测PBS及90种cytokine，无重复padding。冻结模型不再训练；保存每个context的91×128均值差分。预测耗时约15分钟，2026-10-09 22:25正常结束。

216个context不足20个control cells：全量主结果保留并标记，另报过滤小样本敏感性。这个数量限制不是暗中下采样其他组。

### 6.2 疾病差分与聚合

在同cohort×类型内，先求各真实donor平均状态，再对donor等权平均：

```text
d = donor_macro_mean(Managed或Flare) − donor_macro_mean(Healthy)
p = mean(predicted cytokine) − mean(predicted PBS)
```

每因子先Healthy donor等权，再类型等权。当前14类在四组目标中均有支持；C3 Managed仅4位疾病donor，仍然低功效。C1没有疾病组，只用来分析预测delta稳定性；不把C1与其他cohort疾病直接相减。

### 6.3 方向、幅度和距离要同时看

| 指标 | 定义 | 能说明什么 |
|---|---|---|
| Cosine | `dot(d,p)/(norm(d)*norm(p))` | 干预与疾病是否同方向，不看幅度 |
| Distance gain | `1−norm(d−p)/norm(d)` | 相比不变化，是否更接近疾病差分 |
| Effect norm ratio | `norm(p)/norm(d)` | 预测变化与疾病变化的强度比 |
| Reversal gain | `1−norm(d+p)/norm(d)` | 把预测向量反向后的几何比较，不是疾病给药模拟 |

Gain=0.2表示在该空间距离缩短20%；−0.5表示距离变成原来的1.5倍。若真实变化为1、预测为3，方向完全一致但gain=−1，所以cosine正而gain负不矛盾。弱疾病向量会令比值不稳定，需结合norm和类型支持解释。

**SLE与Kang的根本差别：** SLE目标是观察性疾病差异，不是cytokine刺激真值。某单因子不能重建整个SLE，并不直接证明其真实刺激预测一定错误；反过来，即使gain正，也不能证明该因子致病或阻断有效。

## 7. SLE结果：IFN方向靠前，但没有整体距离改善

![90因子分布、跨cohort一致性及Top10并集](formal_sle90_summary.png)

**图4解读：** 上排每点是一种因子的汇总，不是独立患者；先看gain零线。左下C2/C4比较是重复性，不是准确率。右下颜色表示排名，小名次靠前，但第二、第三名可能对身份及低细胞数处理敏感。

'''+table(summary[['cohort','target','top3','median_cosine','median_gain','positive_gain']].rename(columns={'cohort':'Cohort','target':'疾病目标','top3':'前三名（全量原合同）','median_cosine':'Cosine中位数','median_gain':'Gain中位数','positive_gain':'正gain因子数/90'}))+'''
### 7.1 方向上得到什么信息

C2 Managed和C3 Flare均以IFN-alpha1、IFN-omega、IFN-beta居前；C4 Managed也以IFN-alpha1第一。该方向具有候选参照意义，但本项目没有由此验证致病因果。

C2 IFN-alpha1 cosine约0.229、norm比约1.50、gain约−0.694；C4约0.196、1.92、−1.051。方向相似度有限，且平均幅度偏大，不能只挑其中一个正cosine解释成成功。

### 7.2 哪些结论不能下

四组目标合计360个因子汇总均无正distance gain或reversal gain。**这是汇总层面的结论，不代表每位donor×每类细胞全部为负。** 当前结果不支持已模拟或逆转疾病；将Healthy变化方向与疾病同向匹配，也不等价于在Disease细胞上做阻断预测。

C3 Managed的Noggin/BAFF/TL1A排序来自仅4个疾病donor，应作为低功效探索，不能据其与C2不同宣布不同治疗亚型。

## 8. 排名有多稳健：将稳定性与准确性分开

| 检查 | 结果 | 含义 |
|---|---|---|
| C2/C4全14类 | Spearman 0.8835 | 有跨cohort一致性，但存在患者重叠与共享模型偏差 |
| 固定旧六类再聚合 | 0.9152 | 类型覆盖会影响排名；共同类型比较仍不能证明准确 |
| C4去除与C2重叠的Managed目标ID | 与原C4相关0.9416 | 目标患者构成有影响；不能排除未解析别名 |
| 对照≥20 cells、状态各≥3 donor | 主方向及无正gain判断保留；C4前三变为IFN-alpha1/IL-12/IFN-lambda3 | 局部名次对稀有类型支持敏感 |
| 同时从Healthy签名和预测聚合排除ICC_control | C4相关0.9981，前三变为IFN-alpha1/IFN-lambda3/IL-12 | 第一名稳定不代表第二、第三名也稳定 |
| 同六类型对比旧3k/100k分支 | 相关仅约0.18–0.35 | 新旧表示、模型及覆盖同时改变，不能归因于单个因素 |

旧六类pilot中C3a/Leptin靠前，当前全类型分支更偏IFN。不能据这种变化认定新排名自动更正确，也不能推翻旧结果后忽略方法敏感性。

跨cohort同类型同因子的平均预测delta，C1/C4 cosine中位约0.757，C2/C4约0.899。它说明输出存在一定来源稳定性及来源敏感性，但仍无外部刺激真值。

每位Healthy donor可计算其可用类型宏平均排名及Top10比例；这反映输入donor稳定性，不是Managed患者个体疗效。多个预测donor共享疾病signature，Healthy本身也参与定义基线，因此不能把它们当作独立疾病复现。

## 9. 综合启发：哪些进展成立，哪些仍是瓶颈

### 9.1 已经成立的进展

- 建立了可运行、可追溯的两域共同reference与原规模State流程，不再依赖旧六类型pilot范围。
- 明确分开reference表示学习与State干预学习，避免将共同编码误解为SLE已有干预监督。
- 将UMAP、高维QC、Parse强基线、SLE绝对分数和敏感性放在同一证据链，发现了“局部靠近但来源可分”“排名稳定但gain为负”的不同层面。
- 在身份审计中单列ICC_control，避免把99个donor标签直接说成99位独立健康受试者。

### 9.2 不能由现有数据判定的原因

残余差异可能涉及平台、处理、检测率、细胞亚型、真实生物状态及自然域比例，但没有严格因果消融。不能把全部问题都归为批次效应，也不能说只要继续对齐就会改善预测。

State不及搬用基线还可能与训练目标、控制/目标集合构造、缩放、表示中的扰动信息或泛化有关。当前只有观察结果，尚未区分这些机制；不应将原因单独归咎于SLE，因为Parse内部也已显示增量不足。

### 9.3 对早研应用的定位

**可用：** 产生机制方向参照、比较候选对方法是否敏感、设计后续外部验证与阴性对照。

**不可用：** 宣称患者级预测准确、判定某因子因果致病、预测阻断疗效，或依据排名直接决定靶点。

最重要的启发不是“必须把来源混到完全不可区分”，而是“在保留生物结构的前提下，模型是否在真实外部干预中比已知效应搬用提供额外信息”。

## 10. 下一步：用明确判据推进，而不是继续追求漂亮UMAP

| 优先级 | 工作 | 目的与判断方式 |
|---|---|---|
| P0 | 审查Parse逐类型/条件的State−搬用差值、幅度偏差和弱响应 | 先解释训练域内增量不足；不按SLE名次调参 |
| P0 | 按新17,517基因reference重新完成Kang IFNB验证 | 比较不变化、真实效应搬用、同decoder latent搬用和State；旧6k分数不能替代 |
| P1 | 固定外部评价合同，分别评估绝对状态、配对delta及患者中心化 | 区分一般刺激效应与个体特异预测 |
| P1 | 只有在Parse validation/独立数据上预先选择的调整才进入下一轮 | 避免根据Disease相似度选择adapter、scaler或checkpoint |
| P2 | 扩展更多独立公开干预数据、剂量/时间和因子覆盖 | 单个IFNB测试不能证明90因子都可靠 |

上述是后续计划，并未在本轮自动执行。若新模型仍不优于强基线，应如实定位为效应迁移探索，而不是通过换空间或挑名次制造应用成功。

## 11. 可追溯性与本次整理范围

本报告只重新组织已经完成的实验，未修改训练参数、预测结果、主排名或既有gate。原逐步报告已保存为同目录`*.before_narrative_rewrite_20261010.md`。现有图片分别来自正式QC和正式模型预测，不混用旧pilot图。

| 文件/目录 | 用途 |
|---|---|
| `../../../qc/` | 请以根目录下`qc/`为准：UMAP坐标、抽样清单、标签及域分类结果 |
| `prediction_scope.csv`、`umap_actual_scope.csv` | 预测与展示范围，二者不是同一个抽样合同 |
| `analysis_summary.json`、`identity_audit.json` | 覆盖、有限性和特殊身份审计 |
| `rankings_with_consistency.csv` | 完整90因子分数、幅度、Healthy donor稳定性 |
| `rankings_identity_valid_only.csv` | ICC等特殊身份两端排除后的敏感性 |
| `rankings_min3_donors_min20_controls.csv` | 低支持敏感性，不替换主结果 |
| `C4_nonoverlap_target_scores.csv` | C4目标患者ID去重结果 |
| `ranking_correlations.csv` | 跨cohort、旧模型、共同类型相关性 |
| `umap_reuse_contract.json` | 正式UMAP来源及“不重新拟合”记录 |
| `reproducibility_sha256.tsv` | 预测及分析主要文件校验值 |

实验根目录：

```text
/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008
```

执行与分析脚本：

```text
/data/zyfeng/State/Script/scanvi_state_alltypes/
  predict_sle.py
  analyze_sle90.py
  analyze_sle90_identity.py
  enrich_sle90_visual_report.py
  rewrite_integrated_report_20261010.py
  checks/sle90_execution_20261009.md
```

如需重建本次完整叙事版本，最后运行`rewrite_integrated_report_20261010.py`；早期`report_sle90.py`是追加式历史生成器，不应作为最终排版的最后一步。

**最终结论：共同reference已经使流程可运行，并保留部分细胞类型结构；但高维域残差、Parse强基线差距及SLE无正汇总gain共同说明，当前证据只支持探索性的疾病方向候选，不支持可靠的患者级干预或疗效预测。**
'''
text=text.replace('| `../../../qc/` | 请以根目录下`qc/`为准：','| 根目录`qc/` |')
p.write_text(text)
body=mistune.create_markdown(plugins=['table'])(text);items=[]
def anchor(m):
 key=f'section-{len(items)}';items.append((key,re.sub('<[^>]+>','',m[1])));return f'<h2 id="{key}">{m[1]}</h2>'
body=re.sub(r'<h2>(.*?)</h2>',anchor,body);nav='<nav><strong>目录</strong>'+''.join(f'<a href="#{k}">{html.escape(v)}</a>' for k,v in items)+'</nav>'
css='body{max-width:1240px;margin:40px auto;padding:0 28px;font:17px/1.85 "Noto Sans CJK SC","Microsoft YaHei",sans-serif;color:#24333d}h1{font-size:32px}h2{border-bottom:2px solid #28798a;padding-top:30px;font-size:25px}h3{font-size:21px}img{max-width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:14px;display:block;overflow:auto}td,th{border:1px solid #ccd6dd;padding:9px;text-align:left}th{background:#edf4f6}nav{background:#edf4f6;padding:20px}nav a{display:block;color:#176f94}pre{white-space:pre-wrap;background:#f3f5f6;padding:18px}code{overflow-wrap:anywhere}@media print{body{font-size:10pt;padding:0;margin:0}h2{break-before:page}nav{display:none}img{max-height:220mm;object-fit:contain}tr,img{break-inside:avoid}}'
p.with_suffix('.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>从共同表示到SLE细胞因子筛选</title><style>'+css+'</style><body>'+nav+body+'</body></html>')
for f in re.findall(r'!\[[^\]]*\]\(([^)]+)\)',text):
 with Image.open(A/f) as im:im.verify()
with (O/'evidence_manifest.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'));fields=list(rows[0])
for row in rows:
 if row['id']=='R29':row.update(source=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),mtime=datetime.datetime.fromtimestamp(p.stat().st_mtime).isoformat())
with (O/'evidence_manifest.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
(A/'narrative_report_validation_20261010.json').write_text(json.dumps({'date':datetime.datetime.now().isoformat(),'new_experiments':False,'images':4,'image_integrity':'passed','historical_backup':str(backup),'report_sha256':hashlib.sha256(p.read_bytes()).hexdigest()},indent=2))
print(p);print(p.with_suffix('.html'));print('4 figures integrated into methods/results sections; previous text backed up.')
