"""Reproducible report from completed branch outputs; no training or new prediction."""
from pathlib import Path
import json,shutil,itertools,re,hashlib
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import markdown
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013')
O=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_three_branch_State_report_20261015')
F=O/'figures';T=O/'tables'
F.mkdir(parents=True,exist_ok=True);T.mkdir(exist_ok=True)
B=['unadapted','mapping','joint'];names={'unadapted':'Unadapted','mapping':'Mapping','joint':'Joint'}
plt.rcParams.update({'font.size':12,'axes.titlesize':14,'savefig.bbox':'tight'})
def table(df):
 d=df.copy()
 for c in d.select_dtypes(include='number'):d[c]=d[c].map(lambda v: 'NA' if pd.isna(v) else f'{v:.4f}' if isinstance(v,(float,np.floating)) else str(v))
 return '| '+' | '.join(map(str,d.columns))+' |\n|'+'|'.join(['---']*len(d.columns))+'|\n'+'\n'.join('| '+' | '.join(str(v).replace('|','/') for v in row)+' |' for row in d.itertuples(index=False,name=None))
def save(fig,name):
 fig.savefig(F/(name+'.png'),dpi=180);fig.savefig(F/(name+'.pdf'));plt.close(fig)
def pic(name,caption):return f'\n![{caption}](figures/{name}.png)\n\n*{caption}*\n'
assert json.loads((R/'flare_comparison/COMPLETE.json').read_text())['three_branch_complete']
for p in (R/'comparison').glob('three_branch_*'):
 if p.suffix in ['.png','.pdf']:shutil.copy2(p,F/p.name)
for p in (R/'flare_comparison').glob('rank_*.png'):shutil.copy2(p,F/p.name)
rank=pd.read_csv(R/'flare_comparison/C3_Flare_celltype_rankings.csv');rank.to_csv(T/'C3_Flare_celltype_rankings.csv',index=False)
a=rank[rank.exposure.eq('all_healthy')].copy();types=sorted(a.cell_type.unique());assert len(types)==14
assert a.groupby(['branch','cell_type']).size().eq(90).all()
qc=pd.read_csv(R/'comparison/heldout_qc_by_type.csv');qc.to_csv(T/'heldout_qc_by_type.csv',index=False)
qs=qc.groupby('branch').agg(domain_auc_median=('heldout_domain_auc','median'),balanced_cross_knn_median=('balanced_cross_knn','median'),C4_type_balanced_accuracy=('C4_type_recall','mean'),n_types_auc=('heldout_domain_auc','count')).reindex(B)
qs.to_csv(T/'qc_summary.csv')
summary=[];training=[];coverage=[]
fig,axes=plt.subplots(2,3,figsize=(17,8))
for i,b in enumerate(B):
 assert (R/b/'state/sle/COMPLETE.json').exists()
 h=pd.read_csv(R/b/'state/training_history.csv');c=json.loads((R/b/'state/sle/COMPLETE.json').read_text());best=h.loc[h.step.eq(c['checkpoint_step'])].iloc[0]
 training.append({'branch':b,'completed_steps':int(h.step.max()),'selected_step':c['checkpoint_step'],'selected_validation_energy':best.validation_energy})
 for j,col in enumerate(['train_loss','validation_energy']):
  ax=axes[j,i];ax.plot(h.step,h[col],color=['#377ca5','#d98228','#278c77'][i]);ax.axvline(c['checkpoint_step'],color='gray',ls='--');ax.set(title=names[b]+' | '+col,xlabel='Training steps',ylabel=col);ax.grid(alpha=.2)
 summary.append(pd.read_csv(R/b/'state/parse_test_summary.csv').assign(branch=b))
 m=pd.read_csv(R/b/'state/sle/prediction_manifest.csv',dtype={'cohort':str,'donor':str});coverage.append({'branch':b,'contexts':len(m),'healthy_cells':int(m.n_controls.sum()),'cohort_donor_pairs':len(m[['cohort','donor']].drop_duplicates()),'cell_types':m.cell_type.nunique()})
fig.tight_layout();save(fig,'training_three_branches')
s=pd.concat(summary,ignore_index=True);s.to_csv(T/'parse_test_summary.csv',index=False);training=pd.DataFrame(training);coverage=pd.DataFrame(coverage)
training.to_csv(T/'training_summary.csv',index=False);coverage.to_csv(T/'prediction_coverage.csv',index=False)
fig,axes=plt.subplots(1,2,figsize=(14,5))
for ax,metric in zip(axes,['cosine','distance_gain']):
 for i,method in enumerate(['Parse_train_transfer','State_scANVI']):
  vals=s[s.method.eq(method)].set_index('branch').reindex(B)[metric];ax.bar(np.arange(3)+(i-.5)*.33,vals,width=.33,label=method,color=['#aaa38e','#2c788e'][i])
 ax.set_xticks(range(3),[names[b] for b in B]);ax.set_ylabel(metric);ax.axhline(0,c='black',lw=.6);ax.set_title('Within-branch baseline comparison');ax.legend(fontsize=10)
fig.suptitle('Native latent spaces differ: do not interpret cross-branch values as a common-space leaderboard',fontsize=12);fig.tight_layout();save(fig,'parse_validation')
stability=[];candidates=[]
for ct in types:
 p=a[a.cell_type.eq(ct)].pivot(index='cytokine',columns='branch',values='rank')
 for x,y in itertools.combinations(B,2):
  overlap=set(p.nsmallest(10,x).index)&set(p.nsmallest(10,y).index)
  stability.append({'cell_type':ct,'comparison':x+' vs '+y,'spearman_rho':p[x].corr(p[y],method='spearman'),'top10_overlap':len(overlap)})
 common=p[(p<=10).all(axis=1)]
 candidates.append({'cell_type':ct,'three_branch_top10_count':len(common),'shared_cytokines':'; '.join(common.index) or '无'})
stability=pd.DataFrame(stability);candidates=pd.DataFrame(candidates);stability.to_csv(T/'rank_stability.csv',index=False);candidates.to_csv(T/'shared_top10_candidates.csv',index=False)
fig,axes=plt.subplots(1,2,figsize=(14,8))
for ax,col,title,cm,lo,hi in zip(axes,['spearman_rho','top10_overlap'],['All 90: rank Spearman','Top 10: shared count'],['RdBu_r','YlGnBu'],[-1,0],[1,10]):
 v=stability.pivot(index='cell_type',columns='comparison',values=col).reindex(types);im=ax.imshow(v,aspect='auto',cmap=cm,vmin=lo,vmax=hi);ax.set_yticks(range(len(v)),v.index,fontsize=10);ax.set_xticks(range(len(v.columns)),v.columns,rotation=25,ha='right',fontsize=10);ax.set_title(title)
 for j in range(len(v)):
  for k in range(len(v.columns)):ax.text(k,j,f'{v.iloc[j,k]:.2f}' if col=='spearman_rho' else str(int(v.iloc[j,k])),ha='center',va='center',fontsize=10,bbox={'facecolor':'white','alpha':.65,'edgecolor':'none','pad':1})
 fig.colorbar(im,ax=ax,shrink=.55)
fig.tight_layout();save(fig,'rank_stability')
for b in B:
 v=a[a.branch.eq(b)].pivot(index='cytokine',columns='cell_type',values='cosine').reindex(columns=types);v=v.reindex(v.mean(axis=1).sort_values(ascending=False).index)
 fig,ax=plt.subplots(figsize=(14,24));im=ax.imshow(v,aspect='auto',cmap='RdBu_r',vmin=-1,vmax=1);ax.set_yticks(range(len(v)),v.index,fontsize=10);ax.set_xticks(range(len(types)),types,rotation=50,ha='right');ax.set_title(names[b]+' | 90 cytokines vs C3 Flare\nWithin-branch standardized latent; exploratory direction similarity');fig.colorbar(im,ax=ax,shrink=.45,label='Healthy-donor mean cosine');fig.tight_layout();save(fig,b+'_90_cosine')
ss=stability.groupby('comparison').agg(median_rho=('spearman_rho','median'),min_rho=('spearman_rho','min'),max_rho=('spearman_rho','max'),median_top10_overlap=('top10_overlap','median')).reset_index()
top=a.sort_values('rank').groupby(['cell_type','branch']).first().reset_index().pivot(index='cell_type',columns='branch',values='cytokine').reindex(columns=B).reset_index();top.to_csv(T/'top1_by_type.csv',index=False)
exposure=rank.groupby(['branch','exposure']).agg(n_cell_types=('cell_type','nunique'),min_healthy_donors=('n_healthy_donors','min'),max_healthy_donors=('n_healthy_donors','max')).reset_index()
support=a[a.branch.eq('joint')].groupby('cell_type')[['n_healthy_donors','n_flare_donors']].first().reset_index()
report='''# SLE三分支整合、State训练与90细胞因子预测报告

日期：2026-10-15；数据快照：本次三分支流水线05:43完成后的结果。

## 1. 摘要与结论

本轮比较三条路线：Parse-only encoder直接编码（Unadapted）、用SLE Healthy进行query adaptation（Mapping）、Parse与SLE Healthy联合reference（Joint）。三者均将支持类型的SLE Healthy以PBS条件纳入State训练；不是把旧State检查点直接应用到SLE。

**工程上三条路线均完成；科学上尚不能认定迁移预测可靠。** Joint的C4细胞类型识别明显更好，但来源差异仍需看高维QC；在各自latent内的Parse真实留出响应测试中，三条路线的State均未超过Parse真实效应搬用基线。SLE90因子排名反映与Flare观察性疾病方向的相似性，不是SLE真实扰动验证，也不等价于药效或可阻断靶点。

本报告集中嵌入统一UMAP、训练曲线、内部验证图、90因子热图、跨分支稳定性图及全部14类细胞的排名对照图。相邻`tables/`保存可追溯数值。

本轮关键数值：三分支逐类型来源AUROC中位数均为1.000，Joint虽改善局部混合和类型识别，仍未消除高维来源差异。跨方法90因子排名的逐类型Spearman中位数仅0.113–0.306；14类中12类没有三分支共同Top10。**目前未形成稳健的跨方法SLE靶点清单。**

## 2. 实验问题与数据范围

目标是检验：让模型接触SLE Healthy，并采用不同reference/query处理后，是否改善整合及预测；预测的细胞因子效应与C3 Flare疾病方向如何对应？

SLE来源为前期已下载审计的Science单细胞SLE数据（PMID35389781），本轮沿用项目的C1–C4、Healthy/Managed/Flare注释与类型映射；不重新合并跨cohort疾病signature。原始路径：`/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad`，计数来自`raw/X`。Parse来源为`/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad`。

| 项目 | 本轮设置 |
|---|---|
| 共同基因输入 | 17,517基因；不是旧2000HVG/六类型pilot |
| reference latent | 128维scVI/scANVI |
| Parse reference | 6,182,854细胞，训练donor的PBS和干预细胞；不是仅PBS reference |
| SLE reference/query | 316,021 Healthy细胞；C1–C3候选、排除C4 donor身份；不使用Managed/Flare拟合 |
| State Healthy辅助目标 | 255,074细胞；同cohort×donor×类型独立抽取Healthy集合，在PBS条件下重建其分布 |
| State规模 | 8层、768隐藏维、12头、约1.057亿参数；150k步；seed42；每集合最多512细胞 |
| State选择 | 仅按Parse Donor1验证结果选检查点；Donor3/4/6测试；不用Flare相似度选择模型 |
| 标准化 | 各分支仅使用Parse训练细胞估计均值和标准差 |
| 预测 | 所有支持类型的Healthy细胞，无每donor细胞数截断；ICC_control及不明确类型不进入预测 |

Healthy辅助目标约占训练目标细胞4%，它提供健康状态约束，**没有提供SLE受cytokine干预后的真值**。不能称为已经学会SLE特异扰动效应。

### 2.1 三条路线

| 路线 | reference与输入处理 | State训练 |
|---|---|---|
| Unadapted | Parse-only scVI→scANVI；SLE直接通过该encoder并使用Parse batch编码 | Parse扰动监督＋SLE Healthy PBS辅助 |
| Mapping | 同一Parse reference上做Healthy-only scArches；分类器冻结，部分共享encoder/decoder参数可更新；Parse与SLE都重新编码 | 相同训练目标，使用新latent |
| Joint | 复用已有Parse＋Healthy all-types联合reference | 重新训练含Healthy辅助的State |

Unadapted不是“原始表达完全不处理”，而是**没有SLE域适配的编码**。Joint复用历史reference，不是三条路线相同训练时长的严格消融；本次对照主要保证基因、latent维数、State框架、检查点选择和绘图细胞合同一致。

## 3. UMAP及定量整合QC

同一批100,000个细胞用于三分支展示。每个domain×cohort×donor×cell type先最多抽256个，再全局抽至10万；只展示Parse PBS与SLE Healthy。三分支分别拟合UMAP（seed42、30邻居、min_dist0.3），因此**只比较每个面板内的混合与类型结构，不比较不同面板坐标位置**。这只是展示抽样，不是reference训练仅用10万细胞。
'''
report+=pic('three_branch_all_display','图1：相同细胞的三分支UMAP；上排来源，下排类型。')
report+=pic('three_branch_heldout','图2：上述同一UMAP中的Parse测试donor及C4 Healthy子集；不是独立UMAP transform验证。')
report+='''
### 3.1 如何判断整合

- 来源AUROC：每个类型内，用训练来源细胞拟合二分类器，再在Parse测试donor＋C4 Healthy上测试。接近0.5表示较难区分来源，接近1表示差异明显；不能单独作为成功标准。
- balanced cross-kNN：在同类型留出细胞中平衡两个来源，计算30近邻中异来源比例，理想随机混合约0.5；过度混合也可能破坏生物差异。
- C4类型识别：仅用Parse训练细胞拟合类型分类器，测试C4 Healthy；下表为各类型recall宏平均。反映跨域类型保留，不是扰动预测正确率。

'''+table(qs.reset_index())+'\n'
report+='''
C4类型识别约为Unadapted **29.4%**、Mapping **29.1%**、Joint **70.4%**。此次Mapping没有改善这一指标。标签映射差异、稀有类型和缺乏支持会影响解释，应结合逐类型表而非只看整体值。Joint优于前两者的类型识别，不自动意味着cytokine响应也预测更好。

Mapping不是无操作：相同抽样细胞的latent位移中位数为Parse 1.547、SLE 2.912。位移本身只证明表示改变，不证明批次效应被合理消除。QC的ENGINEERING_PASS只是工程完成标记，scientific_gate_pass仍为false。C4以前已被查看，本轮不能包装为从未使用过的最终确认集。

## 4. State训练及Parse真实响应验证

'''+table(training)+'\n'+pic('training_three_branches','图3：训练和验证轨迹，虚线为各自选择的检查点。不同latent的loss数值不是统一性能刻度。')
report+='''
State完成150k步并不意味着使用最后一步：Unadapted用150k、Mapping用135k、Joint用35k检查点。Joint后期验证不再改善，因此使用较早检查点。

### 4.1 计算口径

在每个分支的标准化latent中：

```text
真实响应 t = 测试donor干预均值 − 同donor同类型PBS均值
State响应 p = State(该donor PBS, cytokine)均值 − State(同一PBS, PBS)均值
搬用基线 p = Parse训练donor的[干预均值 − 同类型PBS均值]的donor等权平均
不变化基线 p = 0
cosine = (t·p) / (||t|| ||p||)
distance gain = 1 − ||t−p|| / ||t||
effect norm = ||p||
```

distance gain>0表示比不变化基线更接近目标；<0表示反而更远。零向量基线的cosine未定义，不应记作0来比较。cosine看方向，不惩罚幅度失真；distance gain同时反映方向和幅度。

聚合先在donor×类型内等权平均cytokine，再等权平均类型、最后平均donor；不按大细胞群细胞数加权。

'''+table(s[['branch','method','cosine','distance_gain']])+'\n'+pic('parse_validation','图4：只比较同分支内State与真实效应搬用基线。跨分支latent不同，不是common-space排行榜。')
report+='''
**关键结论：三条路线的State在cosine和distance gain上均未胜过同空间搬用基线。** Unadapted和Mapping的State平均distance gain为负，说明某些幅度/方向错误抵消了正向贡献；Joint为正，但仍不及搬用基线。因此“整合图好看”与“患者特异干预预测可靠”必须分开评价。本次是Parse域内留出验证，不包含新的Kang测试或真实SLE扰动测量。

## 5. SLE90因子排名的计算与覆盖

每个cohort、每种类型先按病人求均值，再对病人等权平均，疾病方向为该cohort Flare均值−Healthy均值。本报告主体选C3，因为其中支持Healthy与Flare的同cohort比较。对每个Healthy donor施加90因子，预测delta为预测干预−预测PBS，再计算与疾病方向的cosine、distance gain和effect norm。每类内平均Healthy donor得分，以cosine降序排名。

高正cosine = 模拟疾病方向的候选；负cosine = 相反方向的线索。**这不是证明高排名因子导致疾病，也不是证明反方向因子能够治疗疾病**。炎症共性、代偿反应、用药、病人异质性均可能影响疾病signature。先平均donor的cosine与先平均delta后算cosine不是同一计算，本轮采用前者。

'''+table(coverage)+'\n\nC3逐类型疾病signature支持数：\n\n'+table(support)+'\n'
report+='\n覆盖表的cohort_donor_pairs是cohort×donor组合数，不等于互不重复的独立病人数；同一身份跨cohort可能重复。本轮每分支预测394,325个Healthy细胞、1,787个cohort×donor×类型组合。\n\nHealthy训练暴露分层：\n\n'+table(exposure)+'\n'
report+='''
`all_healthy`为主显示，另保留`fit_seen`和`heldout_identity`。不能把纳入训练的Healthy当作完全独立泛化验证。置信区间仅对Healthy donor bootstrap 500次，Flare signature固定，**没有覆盖疾病端全部不确定性**；本次也没有针对SLE加入独立生信候选真值或药效终点。

### 5.1 90因子方向分布

三图均显示cosine，但属于各自标准化latent，不能据绝对颜色更红判定哪条路线生物学更准确。应结合各图内候选、跨方法排序一致性及前述真实响应验证。
'''
for b in B:report+=pic(b+'_90_cosine',f'图5-{b}：{names[b]}的90因子×14细胞类型方向相似性。')
report+='\n### 5.2 每类首位与稳定性\n\n'+table(top)+'\n'+pic('rank_stability','图6：跨方法90因子排序Spearman与Top10交集；稳定不等于正确。')+table(ss)+'\n\n三条路线均进入Top10的候选：\n\n'+table(candidates)+'\n'
report+='''
本轮实际结果：Unadapted–Mapping的Spearman中位数为0.306、Top10交集中位数2；Unadapted–Joint为0.207、1.5；Mapping–Joint为0.113、1。三分支共同Top10仅见于CD16 Mono（HGF、IL-5）和Treg（M-CSF），其余12类为空。**说明排名对latent与适配方法高度敏感，不能将一条路线的首位因子当作稳定结论。**

上表应作为后续核验清单，而不是按三方法投票就认定为靶点。三分支共享Parse训练信息和State结构，误差并非独立。若某类型Top10交集少，应报告“候选对处理方法敏感”，不能挑选最符合预期的一条路线。

## 6. 分细胞类型完整排名对照图

每图展示任一分支Top10的并集，颜色为在各自90因子中的名次（1最好）；不是cosine值。没有画出的因子不是没有预测，完整90因子见CSV。
'''
for ct in types:
 name='rank_'+ct.replace('/','_').replace(' ','_');assert (F/(name+'.png')).exists()
 report+='\n### '+ct+'\n'+pic(name,ct+'：三分支疾病方向名次对照。')
report+='''
## 7. 能得到什么结论，不能得到什么结论

| 证据层次 | 可支持的结论 | 不能推出 |
|---|---|---|
| 工程完成 | 三分支训练、编码和90因子筛选可重复执行 | 科学gate已通过 |
| 整合与类型保留 | Joint在本次C4类型识别更好；Mapping未改善此项 | 已消除全部批次差异或保留全部干预机制 |
| Parse真实响应验证 | 三条State均未超过真实效应搬用基线 | State已提供额外患者个体化预测价值 |
| SLE90排名 | 可形成分类型、带方法敏感性的疾病方向候选 | 因果驱动、疗效、阻断方向或临床靶点被证实 |
| 方法一致性 | 可以优先审查跨分支稳定候选 | 多个相似模型共识就是独立实验验证 |

后续应先补共同表达/可解释基因signature层面的验证，避免只在encoder自己的空间比较；并使用独立公开真实扰动数据验证患者control输入是否带来超过不变化和搬用基线的增益。对于SLE候选，应联合病人级稳定性、细胞类型支持、独立生信证据核验。当前不建议继续仅以UMAP混合好坏筛选adapter或以Flare排名调参。

## 8. 文件及复现记录

- 原始结果根目录：`/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013`。
- 三分支协议：`experiment_contract.json`。
- UMAP细胞合同：`comparison/fixed_umap_cells.csv`；逐类型QC：`comparison/heldout_qc_by_type.csv`。
- 各分支训练：`<branch>/state/training_history.csv`；内部验证：`parse_test_metrics.csv`、`parse_test_summary.csv`。
- 各分支SLE：`<branch>/state/sle/prediction_contract.json`、`prediction_manifest.csv`、`donor_type_scores.csv`、`rankings.csv`。
- 三分支主排名：`flare_comparison/C3_Flare_celltype_rankings.csv`。
- 最终完成：2026-10-15 05:43:19，`PARALLEL_STATUS.log`标记ALL_BRANCHES_AND_RANKINGS_COMPLETE。
- 两次工程修复：未使用Unknown类别位置导致标签越界；小型loader样本导致18/19分类数误判。修复后复用正式reference权重，完成编码与训练，未将工程测试当作科学结果。
- 本报告生成脚本：`/data/zyfeng/State/Script/sle_three_branch_20261013/build_final_report.py`。

本报告没有重新预测或更改训练结果；新增的排名稳定性为事后描述性分析，未用其选择训练检查点。
'''
path=O/'SLE_three_branch_State_comprehensive_report_20261015_zh.md';path.write_text(report)
html=markdown.markdown(report,extensions=['tables','fenced_code'])
(O/(path.stem+'.html')).write_text('<!doctype html><html lang="zh"><meta charset="utf-8"><title>SLE三分支报告</title><style>body{max-width:1100px;margin:36px auto;padding:0 28px;font:16px/1.7 sans-serif;color:#24343b}img{max-width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:13px}td,th{border:1px solid #ced6da;padding:7px;text-align:left}th{background:#eaf2f2}pre{white-space:pre-wrap;background:#f2f5f5;padding:16px}h1,h2,h3{color:#195b66}h2{border-bottom:2px solid #bed3d7;padding-top:20px}@media print{body{margin:0;font-size:10pt}img{max-height:245mm;object-fit:contain}h2,h3{break-after:avoid}tr,img{break-inside:avoid}}</style><body>'+html+'</body></html>')
# Every Markdown image must be locally available and decodable.
from PIL import Image
imgs=re.findall(r'!\[[^\]]*\]\(([^)]+)\)',report)
for im in imgs:
 with Image.open(O/im) as obj:obj.verify()
manifest={'report':str(path),'embedded_images':len(imgs),'all_images_verified':True,'source_contract_sha256':hashlib.sha256((R/'experiment_contract.json').read_bytes()).hexdigest(),'all_branches_complete':True}
(O/'report_manifest.json').write_text(json.dumps(manifest,indent=2))
print(table(qs.reset_index()));print(table(ss));print(table(candidates));print(manifest)
