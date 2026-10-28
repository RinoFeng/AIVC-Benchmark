"""Reuse frozen-reference QC UMAP coordinates; no new fit, training or predictions."""
from pathlib import Path
import json,hashlib,shutil,csv,datetime,re,html
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import mistune
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008');Q=R/'qc';A=R/'state/sle/analysis';O=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_mapping_review_20261009')
o=pd.read_csv(Q/'umap_cells.csv',dtype={'donor':str,'cohort':str});u=np.load(Q/'umap.npy');assert len(o)==len(u)==100000 and np.isfinite(u).all()
counts=o.groupby(['domain','cohort'],dropna=False).agg(cells=('donor','size'),donor_labels=('donor','nunique'),types=('cell_type','nunique')).reset_index();counts.to_csv(A/'umap_actual_scope.csv',index=False)
# Same point order and coordinates, so panel differences only reflect coloring/filtering.
order=np.random.default_rng(42).permutation(len(o));colors={x:plt.get_cmap('tab20')(i) for i,x in enumerate(sorted(o.cell_type.unique()))}
fig,axs=plt.subplots(2,2,figsize=(19,15),layout='constrained');plt.rcParams.update({'font.size':12})
for ax,key,title in [(axs[0,0],'domain','Same latent: dataset / split'),(axs[0,1],'cohort','Same latent: cohort'),(axs[1,0],'cell_type','Parse PBS: cell identity'),(axs[1,1],'cell_type','SLE Healthy: cell identity')]:
 mask=np.ones(len(o),dtype=bool)
 if ax is axs[1,0]:mask=o.domain.str.startswith('Parse').to_numpy()
 if ax is axs[1,1]:mask=o.domain.eq('SLE_Healthy').to_numpy()
 ax.scatter(u[~mask,0],u[~mask,1],s=1,c='#e3e7eb',alpha=.2,rasterized=True)
 cats=sorted(o.loc[mask,key].dropna().unique());palette=colors if key=='cell_type' else {x:plt.get_cmap('tab10')(i) for i,x in enumerate(cats)}
 # One shuffled scatter prevents a last-plotted domain systematically hiding others.
 ix=order[mask[order]];ax.scatter(u[ix,0],u[ix,1],s=1.5,c=[palette[x] for x in o.iloc[ix][key]],alpha=.55,rasterized=True)
 handles=[plt.Line2D([],[],marker='o',ls='',color=palette[x],label=x,markersize=7) for x in cats]
 ax.legend(handles=handles,loc='upper left',bbox_to_anchor=(1.01,1),fontsize=10,frameon=False)
 ax.set_title(title,fontsize=17);ax.set_xlabel('UMAP 1');ax.set_ylabel('UMAP 2')
fig.savefig(A/'formal_reference_umap_panels.png',dpi=170);plt.close(fig)
lt=pd.read_csv(Q/'label_transfer.csv');au=pd.read_csv(Q/'domain_auc_C4_donor_heldout.csv')
fig,axs=plt.subplots(1,2,figsize=(15,7),layout='constrained')
axs[0].barh(lt['query'],lt.balanced_accuracy,color=['#4379a8']*2+['#dc9151']*4);axs[0].set_xlim(0,1.08);axs[0].set_title('Cell-label transfer (balanced accuracy)',fontsize=15)
for i,v in enumerate(lt.balanced_accuracy):axs[0].text(v+.015,i,f'{v:.3f}',va='center')
v=au[au.status.eq('evaluated')];axs[1].barh(v.cell_type,v.auroc,color='#6e8293');axs[1].set_xlim(0,1.12);axs[1].axvline(.5,ls='--',c='gray');axs[1].set_title('Held-out domain classifier: C4 vs Parse test',fontsize=15)
for i,x in enumerate(v.auroc):axs[1].text(x+.01,i,f'{x:.6f}',va='center',fontsize=10)
fig.savefig(A/'formal_reference_quantitative_qc.png',dpi=170);plt.close(fig)
def tab(df):
 return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(f'{x:.4f}' if isinstance(x,float) else str(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))+'\n'
section='''
## 8. 正式Reference Latent空间：分布、覆盖与解读

这里使用的是**本次全类型正式reference**的QC，不是旧六类pilot图片。直接复用`qc/umap.npy`与`qc/umap_cells.csv`，不重新训练encoder、不重新拟合UMAP、不重新选择细胞。Reference使用17,517共同基因、128维latent；UMAP基于未施加State训练scaler的reference latent，而90因子评分使用State固定标准化空间，两者不可当成同一距离。

### 8.1 这张图包含哪些细胞

原QC按donor×类型最多256个细胞抽样，再从合并样本中全局随机保留100,000个细胞。包含Parse训练PBS、Parse测试PBS及各cohort SLE Healthy；不包含SLE Managed/Flare，也不包含Parse刺激细胞，不能用它判断疾病是否被还原。Parse Donor1未进入该UMAP，虽在类型识别QC中评估。

这是**抽样诊断展示**，不是reference仅使用10万细胞训练，也不是SLE预测仅使用这些细胞。全局抽样不保证每个donor/类型等量；两个数据集密度不同不能直接解释成整合好坏。

'''+tab(counts)+'''
![正式reference：来源、cohort和同坐标类型分布](formal_reference_umap_panels.png)

**读图顺序：** 左上看Parse/SLE和训练/测试来源；右上看不同SLE cohort；下排把两域的细胞类型分别着色，另一域置灰，所有panel复用相同坐标和细胞。不要把灰色背景误认作额外的未抽样细胞。

**这张图实际显示：** B细胞、单核细胞等主要类型占据大致对应的区域，支持共同表示保留了部分类型结构；同一大区域内不同cohort仍有位置偏移或局部分区。展示中SLE占84,457点、Parse占15,543点，因此左上绿色占主导首先受到展示数量影响，不能据颜色覆盖判定完全混合。UMAP压缩到二维会隐藏高维可分方向，故视觉靠近与域AUROC接近1并不矛盾。

**重要限制：** C4未用于训练reference，但原QC的联合UMAP拟合确实包含C4 Healthy。`QC_SCOPE.json`中的`C4_used_for_fitting=false`应理解为reference训练，而不是UMAP拟合。故这张图是描述性展示，不是冻结UMAP后对完全未见query的独立验证。图中Unknown是保留的注释不确定细胞，不强行解释为一个生物细胞类型。

### 8.2 配合高维指标，不能只凭视觉判断

![正式reference的类型识别与域分离QC](formal_reference_quantitative_qc.png)

- 类型迁移：Parse训练PBS训练分类器，Parse Donor1 balanced accuracy约0.897，Parse测试约0.904；SLE C1/C2/C3/C4约0.787/0.772/0.793/0.721。说明部分细胞身份仍可识别，但跨域明显下降，C4更困难。这是balanced accuracy，不是F1，也不是细胞因子响应准确率。
- 类型标签评估的样本量不同于UMAP的10万全局抽样；SLE类型识别时排除了Unknown。对照标签来自当前注释映射合同，并非重新独立人工标注的金标准。
- 域分类器在Parse训练PBS与合格SLE Healthy上拟合，测试端为Parse留出donor与C4，并在类型内区分来源。14类可评估类型的AUROC约0.999999–1.000000；CD8 Memory/HSPC/ILC/NKT缺少足够可对应query，记为不可评估，不填0。
- 这说明即使局部有靠近、类型簇有一定对应，高维来源信息仍然非常强；不能称批次效应已经消除。该域结果也不单独证明预测必然无用，需结合真实扰动验证。

### 8.3 与预测结果放在一起，结论是什么

1. **工程接口成立：** 可把两域编码到相同维数、相同模型的latent，并完成State预测；不等于已经实现生物学可交换。
2. **身份结构部分保留：** 类型识别仍明显好于随意分配，但SLE低于Parse；具体类型及稀有类型仍需谨慎。
3. **来源残差未解决：** 同类型内仍几乎完全可区分Parse/SLE，提示不是只由两域细胞比例不同造成。
4. **结果不支持可靠疾病重建：** 新State在Parse不及真实效应搬用基线，SLE四组目标均无正的因子汇总distance gain。因此IFN轴靠前只能作为方向性候选参照，不是准确模拟疾病或证明阻断疗效。
5. **不能与旧UMAP轴位置直接比较：** 本图与旧六类图的细胞、基因、reference和UMAP拟合均不同。不能说“新图看起来更近，所以预测更好”。

## 9. 如何阅读前面的预测图

第7节第一张图：左侧validation energy用于选定checkpoint；右侧Parse指标显示State相对真实训练效应搬用的差距。No-change向量的cosine未定义，不能当成0比较方向。

第7节第二张图：上排每点是一种cytokine的汇总分数，不是独立患者；先看gain零线，四组均无正汇总gain。左下C2/C4相关约0.884是排序/评分的可重复性，不是预测准确率。右下是两个cohort Top10并集，颜色表示名次，小名次更靠前；ICC和小细胞数敏感性会改变第二、第三名。C3 Managed仅4位患者，必须按低功效探索解释。

**一句话汇报：共同reference保留了部分细胞身份，但未消除来源差异；State完成了全量推理，IFN方向有参照价值，但距离改善与强基线结果仍不足以支持可靠SLE干预预测。**
'''
p=A/'SLE90_formal_model_results_20261009_zh.md';backup=p.with_suffix('.before_umap.md')
if not backup.exists():shutil.copy2(p,backup)
s=p.read_text().split('\n## 8. 正式Reference')[0];p.write_text(s.rstrip()+'\n'+section)
body=mistune.create_markdown(plugins=['table'])(p.read_text());css='body{max-width:1250px;margin:40px auto;padding:0 25px;font:17px/1.8 "Noto Sans CJK SC","Microsoft YaHei",sans-serif;color:#24323d}h2{border-bottom:2px solid #26788a;padding-top:30px}img{max-width:100%;height:auto}table{border-collapse:collapse;display:block;overflow:auto;font-size:14px}td,th{border:1px solid #ccc;padding:8px}th{background:#eef4f5}code{overflow-wrap:anywhere} @media print{h2{break-before:page}img{max-height:230mm;object-fit:contain}body{font-size:10pt}}'
p.with_suffix('.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>SLE90正式模型与Reference可视化</title><style>'+css+'</style><body>'+body+'</body></html>')
# Keep the main synthesis linked and consistent.
for src,dst in [('formal_reference_umap_panels.png','26_formal_reference_umap.png'),('formal_reference_quantitative_qc.png','27_formal_reference_qc.png')]:shutil.copy2(A/src,O/'figures'/dst)
report=O/'SLE_mapping_and_State_testing_comprehensive_report_20261009_zh.md';s=report.read_text();mark='\n<!-- SOURCE_INDEX -->';head=s.split(mark)[0];head=head.split('\n### 18.6 正式Reference可视化')[0];head+='''
### 18.6 正式Reference可视化与定量QC补充

复用正式QC已保存的10万细胞UMAP坐标，不重新拟合。Parse训练/测试PBS与SLE Healthy进入展示；所有panel使用同一坐标。每donor×类型上限256后全局随机抽样至10万，非训练范围缩减。C4未参与reference训练，但参与了联合UMAP拟合，因此是描述性展示，不是冻结UMAP外部映射验证。

![正式reference UMAP](figures/26_formal_reference_umap.png)

![正式reference定量QC](figures/27_formal_reference_qc.png)

类型迁移balanced accuracy：Parse测试0.904，SLE C1–C4为0.787/0.772/0.793/0.721；14个可评估类型的留出域AUROC约1。工程上同一latent可用，但身份对齐只部分成立，来源残差强。结合Parse弱于效应搬用和SLE无正汇总gain，不可宣称已经准确模拟疾病。此图不包含Managed/Flare或预测细胞，不能用它说明干预使Healthy靠近Disease。抽样明细与逐图解释见本轮独立报告第8–9节。[R29]
''';head=head.replace('现共25张图','现共27张图').replace('24–25为本轮正式模型训练/Parse及SLE90结果。','24–25为本轮正式模型训练/Parse及SLE90结果，26–27补充正式reference已有QC的可视化。');report.write_text(head)
with (O/'evidence_manifest.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'));fields=list(rows[0])
rows=[r for r in rows if r['id'] not in ['R29','F26','F27']]
for key,src,loc in [('R29',p,''),('F26',A/'formal_reference_umap_panels.png','figures/26_formal_reference_umap.png'),('F27',A/'formal_reference_quantitative_qc.png','figures/27_formal_reference_qc.png')]:rows.append(dict(id=key,kind='report' if key=='R29' else 'figure',source=str(src),sha256=hashlib.sha256(src.read_bytes()).hexdigest(),mtime=datetime.datetime.fromtimestamp(src.stat().st_mtime).isoformat(),local_copy=loc))
with (O/'evidence_manifest.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
(A/'umap_reuse_contract.json').write_text(json.dumps({'source_coords':str(Q/'umap.npy'),'source_cells':str(Q/'umap_cells.csv'),'coords_sha256':hashlib.sha256((Q/'umap.npy').read_bytes()).hexdigest(),'metadata_sha256':hashlib.sha256((Q/'umap_cells.csv').read_bytes()).hexdigest(),'new_umap_fit':False,'visualization_only':True,'n_cells':len(o),'C4_in_reference_fit':False,'C4_in_joint_umap_fit':True},indent=2))
print(counts.to_string(index=False));print(p);print(p.with_suffix('.html'))
