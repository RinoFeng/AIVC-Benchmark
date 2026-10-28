"""Describe opposite-direction scores; no claim of disease inhibition."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
P=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_five_branch_cytokine_rankings_20261016')
O=P/'opposite_direction';O.mkdir(exist_ok=True)
f=pd.read_csv(P/'five_branch_native_scores_and_ranks.csv')
methods=['scANVI unadapted','scANVI mapping','scANVI joint','SE unadapted','SE diagonal'];types=sorted(f.cell_type.unique())
assert len(f)==6300 and not f.duplicated(['branch','cell_type','cytokine']).any()
assert f.groupby(['branch','cell_type']).size().eq(90).all() and np.isfinite(f.cosine).all()
g=f.groupby(['branch','cell_type']).cosine
f['rank_same_direction']=g.rank(ascending=False,method='min');f['rank_opposite_direction']=g.rank(ascending=True,method='min')
assert np.array_equal(f['rank'],f.rank_same_direction)
f['cosine_negative']=f.cosine<0
f['interpretation']=np.where(f.cosine<0,'opposite_to_Flare_delta_not_proven_inhibition',np.where(f.cosine>0,'same_direction_as_Flare_delta_not_proven_activation','orthogonal'))
f=f.sort_values(['branch','cell_type','rank_opposite_direction','cytokine'])
f.to_csv(O/'all_methods_cosine_bidirectional_ranks.csv',index=False)
files={}
for method in methods:
 slug=method.replace(' ','_');d=f[f.branch.eq(method)];name=slug+'_cosine_bidirectional_ranks.csv';d.to_csv(O/name,index=False);files[method]=name
for metric in ['cosine','rank_same_direction','rank_opposite_direction']:
 f.pivot(index=['cell_type','cytokine'],columns='branch',values=metric).reindex(columns=methods).to_csv(O/(metric+'_wide.csv'))
w=f.pivot(index=['cell_type','cytokine'],columns='branch',values='rank_opposite_direction').reindex(columns=methods)
mean=w.groupby('cytokine').mean().mean(axis=1).sort_values(kind='stable');genes=mean.index.tolist();top=genes[:20]
mean.rename('equal_weight_mean_opposite_rank').to_csv(O/'display_selection_mean_opposite_rank.csv')
summary=f.groupby(['branch','cell_type']).agg(n_negative=('cosine_negative','sum'),cosine_min=('cosine','min'),cosine_max=('cosine','max')).reset_index();summary.to_csv(O/'negative_cosine_counts_by_type.csv',index=False)
# Scores remain native to each representation; no cross-latent cosine averaging.
macro=f.groupby(['branch','cytokine']).agg(mean_rank_opposite=('rank_opposite_direction','mean'),mean_cosine_native=('cosine','mean'),negative_celltype_count=('cosine_negative','sum')).reset_index();macro['macro_rank_opposite']=macro.groupby('branch').mean_rank_opposite.rank(method='min');macro.to_csv(O/'celltype_equal_summary_by_method.csv',index=False)
norm=Normalize(-1,1);rn=Normalize(1,90)
def area(r):return 12+145*((90-np.asarray(r))/89)**1.5
for mode,gs in [('opposite_top20_bubble',top),('opposite_top20_rank_heatmap',top),('signed_cosine_all90',genes)]:
 bubble=mode.endswith('bubble');full=mode.endswith('all90');rankplot='rank_heatmap' in mode
 fig=plt.figure(figsize=(30,32 if full else 13));grid=fig.add_gridspec(1,6,width_ratios=[1]*5+[.055],left=.10,right=.975,top=.94 if full else .89,bottom=.10 if full else .24,wspace=.14)
 for j,m in enumerate(methods):
  d=f[f.branch.eq(m)];values=d.pivot(index='cytokine',columns='cell_type',values='cosine').loc[gs,types].to_numpy();ranks=d.pivot(index='cytokine',columns='cell_type',values='rank_opposite_direction').loc[gs,types].to_numpy()
  ax=fig.add_subplot(grid[0,j])
  if bubble:
   x,y=np.meshgrid(np.arange(14),np.arange(len(gs)));ax.scatter(x.ravel(),y.ravel(),c=values.ravel(),s=area(ranks.ravel()),cmap='RdBu_r',norm=norm,edgecolors='#64748b',linewidths=.25)
   ax.set_xlim(-.6,13.6);ax.set_ylim(len(gs)-.4,-.6);ax.set_axisbelow(True);ax.grid(color='#e5e7eb',linewidth=.5)
  else:ax.imshow(ranks if rankplot else values,aspect='auto',interpolation='nearest',cmap='viridis_r' if rankplot else 'RdBu_r',norm=rn if rankplot else norm)
  ax.set_title(m,fontsize=19,pad=18);ax.set_xticks(range(14),[t.replace('B Intermediate/Memory','B Int./Memory') for t in types],rotation=65,ha='right',fontsize=12);ax.set_yticks(range(len(gs)),gs if j==0 else ['']*len(gs),fontsize=11 if full else 13);ax.tick_params(length=0,pad=5)
 cb=fig.colorbar(ScalarMappable(norm=rn if rankplot else norm,cmap='viridis_r' if rankplot else 'RdBu_r'),cax=fig.add_subplot(grid[0,5]));cb.set_label('Ascending cosine rank: 1 = lowest cosine' if rankplot else 'Native latent cosine: blue < 0; red > 0',fontsize=15);cb.ax.tick_params(labelsize=13)
 fig.suptitle('C3 Flare-opposite candidate screen | descriptive, not demonstrated disease inhibition',fontsize=23,y=.98 if full else .975)
 fig.text(.10,.962 if full else .93,'Same cells/types and factor order | ordered by mean ascending rank across 14 types and 5 branches',fontsize=15)
 if bubble:
  handles=[Line2D([],[],marker='o',markersize=np.sqrt(area(r)),linestyle='',color='#64748b',label=str(r)) for r in [1,10,20,50,90]]
  fig.legend(handles=handles,title='Bubble area: ascending rank (1 = most opposite within column)',loc='lower center',bbox_to_anchor=(.54,.09),ncol=5,fontsize=14,title_fontsize=14,frameon=False)
 fig.text(.10,.025,'Low rank alone is insufficient: require cosine < 0. Scores refer to different native latent geometries; color magnitude is NOT a cross-method accuracy comparison.',fontsize=13)
 for ext in ['png','pdf']:fig.savefig(O/(mode+'.'+ext),dpi=170,bbox_inches='tight')
 plt.close(fig)
report='''# C3 Flare 反方向 cytokine 候选：双向排名与读图说明

## 科学含义

预测效应为 Healthy 输入经模型预测的 cytokine−PBS；疾病差异为同类型 C3 Flare−Healthy。cosine>0 表示同方向，cosine<0 表示反方向，接近0表示方向关系弱。

**正向不能直接称“激活Flare”，负向不能直接称“抑制Flare”。** 当前输入是Healthy，不是Flare细胞；在Healthy上产生疾病反方向变化，不代表在Flare上可逆转疾病，也不证明阻断正向因子有效。结果属于探索性候选。

## 排名合同

- 在每个方法×细胞类型内，对90个因子的donor等权平均cosine排序。
- `rank_same_direction`：从大到小，1表示最同方向。
- `rank_opposite_direction`：从小到大，1表示最反方向；直接从cosine重算，非简单91减原rank，以正确处理并列。
- 反向候选还须满足 `cosine_negative=True`。若一列所有cosine均为正，即使排反向第1也不属于反方向。
- 表格保留native cosine、distance gain以及原有SE坐标敏感性字段；不同latent的cosine幅度不视为统一预测准确性。
- rank是每列内部的相对优先级，不能据此判断跨细胞类型绝对效应强弱。

## 1. 反向前20气泡图

![反向候选气泡](opposite_top20_bubble.png)

[PDF](opposite_top20_bubble.pdf)

横轴为14类细胞（英文名称顺序），纵轴为因子，五个面板为方法。**气泡大小表示反向排名，颜色表示实际cosine**：越大越靠前；蓝色负值、红色正值、白色接近0。大红点说明只是该列相对较低，并不是真正反方向。

前20按14类型×五方法的平均反向名次选取，不筛选疾病结果调模型；五分支等权是描述性展示，不是五个独立验证。不同方法的颜色绝对深浅不用于判定哪种模型更可靠。

## 2. 反向前20排名热图

![反向排名](opposite_top20_rank_heatmap.png)

[PDF](opposite_top20_rank_heatmap.pdf)

相同因子和顺序，颜色只表示反向名次。用于比较候选相对优先级，需结合上一图的正负号。

## 3. 完整90因子cosine热图

![90因子cosine](signed_cosine_all90.png)

[PDF](signed_cosine_all90.pdf)

全部因子同一行序、色标固定[-1,1]，不对各面板分别拉伸颜色。用于核查哪些类型和方法有真实负值、哪些只是接近0。若颜色浅，说明绝对方向相似度弱，而不是没有数据。

## 表格路径与字段

- [五方法完整数值与双向排名](all_methods_cosine_bidirectional_ranks.csv)：6300行，包含方法、细胞类型、因子、cosine、正反向名次、cosine是否为负。
- [cosine宽表](cosine_wide.csv)：每行celltype×cytokine，五方法分别一列。
- [反向排名宽表](rank_opposite_direction_wide.csv)。
- [同方向排名宽表](rank_same_direction_wide.csv)。
- [每种方法的跨类型等权汇总](celltype_equal_summary_by_method.csv)：不跨方法平均cosine；主排序按各类型等权平均反向名次。
- [各类型负cosine个数](negative_cosine_counts_by_type.csv)。
'''
for method,name in files.items():report+=f'\n- [{method}独立表]({name})。'
report+='\n\n## 可靠性限制\n\n本轮只对已有结果重新排序，不重训或新增预测，不代表通过输入gate或真实SLE扰动验证。部分Healthy身份参与训练，低细胞数类型不稳定。反向排名不是显著性检验，cosine幅度、donor一致性、效应强度与真实扰动验证仍需一起考虑。原先distance gain是朝Flare方向的距离变化，不应被直接用作逆转效果指标。\n'
(O/'opposite_direction_readme_zh.md').write_text(report)
try:
 with pd.ExcelWriter(O/'five_methods_cosine_bidirectional_ranks.xlsx',engine='openpyxl') as writer:
  f.to_excel(writer,sheet_name='all_methods',index=False)
  for method,name in files.items():f[f.branch.eq(method)].to_excel(writer,sheet_name=method.replace(' ','_'),index=False)
  summary.to_excel(writer,sheet_name='negative_counts',index=False)
except ImportError:print('Excel dependency unavailable; CSVs complete')
manifest={'source':str(P/'five_branch_native_scores_and_ranks.csv'),'source_sha256':hashlib.sha256((P/'five_branch_native_scores_and_ranks.csv').read_bytes()).hexdigest(),'rows':len(f),'negative_rows':int(f.cosine_negative.sum()),'rank_direction':'ascending for opposite, descending for same','no_new_prediction':True}
(O/'manifest.json').write_text(json.dumps(manifest,indent=2))
with zipfile.ZipFile(P/'opposite_direction_figures_tables_20261016.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in sorted(O.iterdir()):
  if p.is_file():z.write(p,'opposite_direction/'+p.name)
with zipfile.ZipFile(P/'opposite_direction_figures_tables_20261016.zip') as z:assert z.testzip() is None
main=P/'SLE_five_branch_cytokine_rankings_zh.md';s=main.read_text();section='\n\n## Flare 反方向候选补充\n\n新增cosine升序排名（需同时为负才属于反方向）。[读图说明、图片和表格](opposite_direction/opposite_direction_readme_zh.md)。这不是已证实的疾病抑制效应。\n'
if '## Flare 反方向候选补充' not in s:main.write_text(s+section)
print(f.groupby('branch').cosine_negative.sum().to_string());print('DONE',O)
