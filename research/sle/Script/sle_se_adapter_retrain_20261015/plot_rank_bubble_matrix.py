from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
P=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_five_branch_cytokine_rankings_20261016')
f=pd.read_csv(P/'five_branch_ranks_wide.csv');methods=list(f.columns[2:]);types=sorted(f.cell_type.unique())
mean=f.groupby('cytokine')[methods].mean().mean(axis=1).sort_values(kind='stable');genes=list(mean.index);top=genes[:20]
mean.rename('mean_rank_14_types_5_methods').to_csv(P/'bubble_selection_mean_ranks.csv')
assert f.shape[0]==1260 and np.isfinite(f[methods]).all().all()
norm=Normalize(1,90);cmap=plt.get_cmap('viridis_r')
short={'B Intermediate/Memory':'B Int./Memory','NK CD56bright':'NK CD56bright'}
def area(r):return 12+145*((90-np.asarray(r))/89)**1.5
for mode,gs in [('bubble_top20',top),('heatmap_all90',genes)]:
 bubble=mode.startswith('bubble');height=13 if bubble else 32
 fig=plt.figure(figsize=(30,height));grid=fig.add_gridspec(1,6,width_ratios=[1]*5+[.055],left=.10,right=.975,top=.89 if bubble else .94,bottom=.24 if bubble else .10,wspace=.14)
 for j,m in enumerate(methods):
  ax=fig.add_subplot(grid[0,j]);v=f.pivot(index='cytokine',columns='cell_type',values=m).loc[gs,types].to_numpy()
  if bubble:
   xx,yy=np.meshgrid(np.arange(len(types)),np.arange(len(gs)))
   ax.scatter(xx.ravel(),yy.ravel(),c=v.ravel(),s=area(v.ravel()),cmap=cmap,norm=norm,edgecolors='#475569',linewidths=.25)
   ax.set_xlim(-.6,len(types)-.4);ax.set_ylim(len(gs)-.4,-.6)
   ax.set_axisbelow(True);ax.grid(color='#e5e7eb',linewidth=.6)
  else:ax.imshow(v,aspect='auto',cmap=cmap,norm=norm,interpolation='nearest')
  ax.set_title(m,fontsize=19,pad=18);ax.set_xticks(range(len(types)),[short.get(t,t) for t in types],rotation=65,ha='right',fontsize=12)
  ax.set_yticks(range(len(gs)),gs if j==0 else ['']*len(gs),fontsize=13 if bubble else 11)
  ax.tick_params(axis='both',length=0,pad=5)
  for spine in ax.spines.values():spine.set_color('#cbd5e1')
 cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_subplot(grid[0,5]),ticks=[1,10,20,40,60,90]);cb.set_label('Within-cell-type cytokine rank (1 = highest cosine)',fontsize=15,labelpad=13);cb.ax.tick_params(labelsize=13)
 fig.suptitle('C3 Flare-direction cytokine ranks across cell types and five branches',fontsize=25,y=.975 if bubble else .98)
 fig.text(.10,.93 if bubble else .962,'Same rows, columns and color scale in every panel | rows ordered by equal-weight mean rank across 14 cell types and 5 branches',fontsize=15)
 if bubble:
  handles=[plt.scatter([],[],s=area(r),c=[cmap(norm(r))],edgecolors='#475569',linewidths=.25,label=str(r)) for r in [1,10,20,50,90]]
  fig.legend(handles=handles,title='Bubble size: rank',loc='lower center',bbox_to_anchor=(.54,.09),ncol=5,fontsize=14,title_fontsize=15,frameon=False)
  fig.text(.10,.06,'Top 20 selected by overall mean rank; cell-type-specific candidates outside this list remain in the full 90-factor figure.',fontsize=15)
 fig.text(.10,.025 if bubble else .025,'Exploratory ranking, not efficacy. Native latent cosine values are NOT compared across branches; no significance is implied.',fontsize=14,color='#475569')
 for ext in ['png','pdf']:fig.savefig(P/(mode+'.'+ext),dpi=170,bbox_inches='tight',facecolor='white')
 plt.close(fig)
report=P/'SLE_five_branch_cytokine_rankings_zh.md'
s=report.read_text();section='''## Cytokine × 细胞类型 × 方法综合图

五个面板分别代表五个分支，横轴为14类细胞，纵轴为因子，颜色为各细胞类型内90因子排名（1最好）。所有面板行列顺序完全一致。

### 前20因子气泡矩阵

先对14类细胞、五个分支的排名等权平均，选取平均名次最靠前的20个因子，再按平均名次从小到大排列。气泡越大表示排名越靠前，大小是排名的非线性视觉编码，不是效应量或显著性；颜色同样表示排名。

![前20气泡矩阵](bubble_top20.png)

[气泡矩阵高清PDF](bubble_top20.pdf)

总体Top20可能漏掉仅在个别细胞类型靠前的因子，请结合下图及分类型Top10并集查看。

### 完整90因子热图

采用相同平均名次顺序，保留所有因子；建议打开PDF放大查看。

![完整90因子热图](heatmap_all90.png)

[完整热图高清PDF](heatmap_all90.pdf)

'''
if '## Cytokine × 细胞类型 × 方法综合图' not in s:s=s.replace('## 比较合同',section+'## 比较合同');report.write_text(s)
print('DONE',P);print(mean.head(20).to_string())
