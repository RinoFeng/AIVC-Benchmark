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

## 摘要

本轮用Parse训练细胞与SLE合格Healthy共同建立scANVI reference，再仅用Parse重训State，完成90因子预测。共同表示保留了部分类型结构，但来源差异仍强；State在Parse内部未超过真实效应搬用基线。SLE中IFN轴靠前，但四组目标均无正汇总distance gain。

**因此，目前支持探索性候选排序，不支持可靠的患者级干预预测。这提示“latent＋State”组合需要诊断，尚不能单独判定latent设计不合理。**

## 1. 研究目的

验证Parse中学到的细胞因子效应能否迁移到SLE，并为候选筛选提供参考。重点不是重复原benchmark，而是检查**新表示是否保留干预信息、重训State是否超过平均效应搬用、SLE排名是否稳健**。历史数据背景与adapter过程已在之前报告介绍，此处从简。

## 2. 本轮数据与范围

| 环节 | 实际范围及限制 |
|---|---|
| Reference拟合 | 17,517共同基因、128维；约618万Parse训练细胞＋31.6万合格C1–C3 Healthy；不含Disease及C4 |
| State监督 | 仅Parse的PBS/真实刺激数据；8训练donor，Donor1验证，Donor3/4/6测试 |
| SLE预测 | 395,601个Healthy细胞、14种可匹配类型、1801 contexts，无每层细胞cap |
| 身份审计 | 99个donor标签含ICC_control；排除后98个标签、394,325细胞，不能保证身份别名完全解析 |
| 疾病目标 | 同cohort的Managed/Flare−Healthy；C1不构建疾病目标，C3 Managed仅4人 |
| UMAP | 10万细胞抽样展示，不是训练或预测范围缩减 |

SLE使用审计确认的counts；未知类型不强行对应。C2/C4有26个Managed donor ID重叠，C4也已被多轮历史分析查看，因此不称全新独立盲测。完整覆盖表保留在`prediction_scope.csv`与`umap_actual_scope.csv`。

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

### 9.2 是否说明当前latent设计不合理？

**这是当前“scANVI latent＋State训练方案”尚不理想的信号，但不能仅凭State不及基线，就把原因全部归于latent。** 两条证据需要分开：

| 已有证据 | 可以支持的判断 | 不能直接推出的判断 |
|---|---|---|
| Parse内部State低于真实delta搬用 | 当前组合未体现额外预测价值；问题不只在SLE跨域 | latent完全没有干预信息，或scANVI整体不适合 |
| 两者在同一latent评分，搬用仍取得正gain | 空间至少保留了部分跨donor共享干预信息 | 该空间一定适合从control推断响应或迁移到SLE |
| 同类型域AUROC接近1 | 共同encoder不等于两域分布兼容 | 所有干预预测必然无效，或只要AUROC降低就会成功 |

基线直接平均**已经观测到的真实效应**；State必须从control与因子条件推断效应。两者难度不同，所以“latent中存在信息”和“State能学会利用信息”不是同一个结论。

#### 可能原因：目前均为待检验假设

| 假设 | 为什么值得检查 | 证据边界 |
|---|---|---|
| Reference目标与干预任务不完全匹配 | scANVI主要优化重建与类型身份，没有直接保证cytokine响应可预测 | 需检查真实扰动编码前后的保留，不能仅凭UMAP推断 |
| 类型内部变化被弱化 | 类型分得清，不代表同类型内的刺激变化保留充分 | 可能压缩，也可能去噪，方向需用真值验证 |
| Parse约占拟合细胞95% | 共同训练不等于域贡献均衡 | 尚未通过域权重消融证明它导致当前结果 |
| 标准化改变距离权重 | 低方差维度缩放可能改变损失和评分关注点 | 需检查尺度与各维贡献，不能按SLE分数选scaler |
| State优化或集合构造不适配新表示 | 原规模结构不保证原训练策略最优；拟合和泛化均可能不足 | 需先分清训练条件与留出条件的表现 |
| 来源/生物异质性残留 | 平台、检测率、亚型及患者差异可能叠加 | 不能把所有残差都称为可消除的技术批次效应 |

#### 为什么重新比较perturbation baseline？

这里与之前benchmark的思想一致，都是检验模型是否超过平均干预效应；但本轮基线具体是**同类型、同因子的训练donor真实delta等权平均**，未必与旧`perturbation mean`的实现完全相同。换了reference和State权重后，必须在相同的新评价空间重新计算两者。旧模型在原空间的结论不会被这次结果自动推翻。

#### 下一步怎样区分latent问题与State问题

1. **先检查真实扰动保留。** 固定同批Parse细胞、类型、条件和donor划分，比较gene space与latent的真实delta检索、几何和强度排序；不直接比较不同维数的绝对距离。
2. **再检查训练与留出差距。** 使用可比口径计算训练条件及留出条件的预测；若训练条件也差，优先查实现、优化及输入/目标构造；若训练好而留出差，优先查泛化。训练donor上的搬用应采用leave-one-donor-out，避免把该donor真值纳入自己的基线。此诊断仍不能单独定因。
3. **拆开方向与幅度。** 按类型和条件检查cosine、norm比、gain及弱真实响应，区分方向没学到与幅度失准。
4. **最后做受控改动。** 固定其余合同，分别测试reference目标/域权重、scaler或State训练策略；只能依据预先确定的Parse验证或独立干预数据选择，不依据SLE疾病相似度选择。

上述诊断尚未在本次报告整理中执行。**当前更准确的结论是：这套表示与预测模型的组合尚未验证适合目标用途，而不是已经证明scANVI不合理，也不是继续消除批次效应就必然能解决。**

### 9.3 对早研应用的定位

**可用：** 产生机制方向参照、比较候选对方法是否敏感、设计后续外部验证与阴性对照。

**不可用：** 宣称患者级预测准确、判定某因子因果致病、预测阻断疗效，或依据排名直接决定靶点。

最重要的启发不是“必须把来源混到完全不可区分”，而是“在保留生物结构的前提下，模型是否在真实外部干预中比已知效应搬用提供额外信息”。

## 10. 下一步：用明确判据推进，而不是继续追求漂亮UMAP

| 优先级 | 工作 | 目的与判断方式 |
|---|---|---|
| P0 | 依第9.2节检查真实扰动保留、训练/留出差距及方向/幅度误差 | 优先区分latent信息保留与State学习问题，不按SLE名次调参 |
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
