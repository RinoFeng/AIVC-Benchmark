"""Paired independent-donor QC and UMAP for reverse scANVI mapping."""
import os,json
os.environ.setdefault('NUMBA_NUM_THREADS','4')
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score,balanced_accuracy_score
from sklearn.neighbors import NearestNeighbors
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
import umap
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scanvi_reverse import OUT,SE,log,js,TYPES
REPORT=SE.parent/'Parse_to_SLE_scANVI_mapping_20261020'
REPORT.mkdir(parents=True,exist_ok=True)
m=pd.read_csv(SE/'heldout_display_manifest.csv',dtype={'donor':str,'cohort':str})
emb={}
for branch,file in [('Reference_encoder_only','latent_before.npz'),('Parse_to_SLE_scArches','latent_after.npz')]:
 a=np.load(OUT/file);z=np.full((len(m),128),np.nan,dtype='float32')
 for domain in ['Parse','SLE']:
  h=ad.read_h5ad(OUT/f'heldout_{domain}.h5ad',backed='r');ids=h.obs.display_row.to_numpy(dtype=int);assert np.array_equal(m.iloc[ids].cell_type.to_numpy(),h.obs.cell_type.astype(str).to_numpy());z[ids]=a[domain];h.file.close()
 assert np.isfinite(z).all();emb[branch]=z
rows=[]
for name,z in emb.items():
 for ct in TYPES:
  ids=np.flatnonzero(m.cell_type.eq(ct));m0=m.iloc[ids];x=z[ids];y=m0.domain.eq('SLE').to_numpy().astype(int);groups=(m0.domain+':'+m0.donor).to_numpy()
  ix=NearestNeighbors(n_neighbors=min(31,len(ids)),n_jobs=4).fit(x).kneighbors(x,return_distance=False)[:,1:]
  auc=[]
  if min(m0[m0.domain.eq(d)].donor.nunique() for d in ['Parse','SLE'])>=3 and min(np.bincount(y))>=30:
   for tr,te in StratifiedGroupKFold(3,shuffle=True,random_state=42).split(x,y,groups):
    if len(np.unique(y[tr]))<2 or len(np.unique(y[te]))<2:continue
    model=make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000,solver='liblinear',random_state=42));model.fit(x[tr],y[tr]);auc.append(roc_auc_score(y[te],model.predict_proba(x[te])[:,1]))
  rows.append(dict(branch=name,cell_type=ct,mean_distance=float(np.linalg.norm(x[y==0].mean(0)-x[y==1].mean(0))),opposite_domain_neighbor_fraction=float((y[ix]!=y[:,None]).mean()),donor_heldout_domain_AUROC=np.mean(auc) if auc else np.nan,auc_valid_folds=len(auc)))
 log('QC '+name)
qc=pd.DataFrame(rows);qc.to_csv(REPORT/'qc_by_type.csv',index=False)
summary=qc.groupby('branch')[['mean_distance','opposite_domain_neighbor_fraction','donor_heldout_domain_AUROC']].mean();summary.to_csv(REPORT/'qc_macro.csv')
bio=[]
for domain in ['Parse','SLE']:
 mask=m.domain.eq(domain).to_numpy();mm=m[mask]
 centers=[]
 for name,z in emb.items():
  labels=mm.cell_type.to_numpy();x=z[mask];ix=NearestNeighbors(n_neighbors=31,n_jobs=4).fit(x).kneighbors(x,return_distance=False)[:,1:]
  key='before' if name=='Reference_encoder_only' else 'after';pred=pd.read_csv(OUT/f'labels_{key}_{domain}.csv')
  bio.append(dict(domain=domain,branch=name,type_knn_purity=float((labels[ix]==labels[:,None]).mean()),balanced_label_accuracy=balanced_accuracy_score(pred.truth,pred.prediction)))
  df=pd.DataFrame(x,index=pd.MultiIndex.from_frame(mm[['cell_type','donor']])).groupby(level=[0,1]).mean();centers.append(pdist(df.to_numpy()))
 bio[-1]['donor_type_geometry_spearman_vs_before']=float(spearmanr(*centers).statistic)
pd.DataFrame(bio).to_csv(REPORT/'biological_diagnostics.csv',index=False)
order=np.random.default_rng(42).permutation(len(m));palette={'Parse':'#df8b24','SLE':'#168773'};types={ct:plt.get_cmap('tab20')(i) for i,ct in enumerate(TYPES)}
fig,axes=plt.subplots(2,2,figsize=(17,12));fig.subplots_adjust(left=.04,right=.79,top=.88,bottom=.04,hspace=.12,wspace=.08)
for j,(name,z) in enumerate(emb.items()):
 log('UMAP '+name);e=umap.UMAP(n_neighbors=30,min_dist=.3,random_state=42,n_jobs=1).fit_transform(z);np.save(REPORT/f'{name}_umap.npy',e)
 for row,(column,pal) in enumerate([('domain',palette),('cell_type',types)]):
  ax=axes[row,j];ax.scatter(e[order,0],e[order,1],c=[pal[v] for v in m.iloc[order][column]],s=3,alpha=.5,rasterized=True);ax.set_xticks([]);ax.set_yticks([])
  if row==0:ax.set_title(['SLE reference encoder only','Parse PBS -> SLE: query adapted'][j],fontsize=17,pad=14)
  if j==0:ax.set_ylabel(['Data source','Cell type'][row],fontsize=15)
  if j==1:ax.legend(handles=[Line2D([],[],marker='o',ls='',color=c,label=k) for k,c in pal.items()],bbox_to_anchor=(1.02,1),loc='upper left',frameon=False,fontsize=11 if row else 14)
fig.suptitle('SLE Healthy-only scANVI reference | independent-donor evaluation\nSame held-out cells; UMAP fitted separately per panel',fontsize=18)
for ext in ['png','pdf']:fig.savefig(REPORT/f'scanvi_reverse_heldout.{ext}',dpi=180,bbox_inches='tight')
plt.close(fig)
def table(df):
 return '| '+' | '.join(map(str,df.columns))+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(f'{x:.4f}' if isinstance(x,float) else str(x) for x in r)+' |' for r in df.itertuples(index=False,name=None))
report=f'''# Parse → SLE：scANVI/scArches 反向映射

## 目的与设计

这是新建 **SLE Healthy-only reference** 后的 Parse PBS query adaptation，不是把以前的 Parse-reference 结果反过来解释。使用17,517个审计后的共同基因原始计数。仅C2合格Healthy的14个可兼容类型参与reference（全部可用细胞），Parse 8个训练donor的PBS参与query训练；不使用任何Managed/Flare，也不使用C4/Parse Donor3/4/6拟合参数。

reference：scVI latent128、hidden256、2层、NB likelihood、最多100 epochs，再scANVI最多30 epochs；query最多15 epochs，seed42，验证损失早停。encoder显式接收batch covariate并逐层注入，使scArches冻结表达权重后仍能学习新增Parse batch的适配参数；训练前检查encoder有效梯度非零。各阶段最佳验证checkpoint用于编码。scANVI使用已知细胞类型标签，是受监督的类型保持，不是无监督证明。

scArches采用freeze_expression=True，冻结分类器及两侧batchnorm、dropout；新增Parse batch类别。表达输入层受限，但共享更深层权重仍可能更新，因此适配后两域都重新编码。结果不能称为完全不变的SLE latent。训练数目见 `{OUT}/PREPARED.json`，每donor×type计数另存。

## 配对UMAP

![独立donor反向scANVI](scanvi_reverse_heldout.png)

与SE诊断使用相同14,974个held-out细胞，Parse Donor3/4/6和C4 Healthy，各类型两域等量、每域最多600、轮询donor抽取。抽样只用于QC/绘图，不是拟合数据规模。左图是SLE reference encoder直接编码，Parse在未见batch前使用SLE reference batch标签；因此左图**不是原始表达空间、也不是SE unadapted**。右图是增加Parse query batch并适配后的编码。两panel独立UMAP，不能比较其坐标值或跨panel距离。

## 高维来源差异

{table(summary.reset_index())}

邻居混合按每类型内部30邻居计算，等量样本随机混合参考约0.5。来源AUROC用StandardScaler+L2 logistic，domain:donor分组3折；细胞不足类型留空。不同latent的距离尺度不相同，不能直接拿SE2048维的mean_distance与本表128维数值比较大小。

## 生物结构诊断

{table(pd.DataFrame(bio))}

类型邻域纯度、未见donor标签平衡准确率用于查看是否混掉细胞类型；donor×type中心距离的前后Spearman反映几何保持，但高值不等于疾病效应或扰动效应保留。标签已参与reference/query监督，不能将该准确率称为独立标签发现。

## 解释边界

UMAP混合、来源可分性和类型保持需合看，不能单凭混合更好声称可用于State预测。该reference只学习Healthy/PBS，没有验证真实扰动响应。此轮无State训练、无cytokine预测；也没有为了让C4图更好而重选超参数。C4已在历史分析中被查看，本轮属于拟合独立的诊断复用，不应称为全新未触及的临床独立验证。SE反向诊断见[配套报告](../Parse_to_SLE_SE_mapping_20261020/Parse_to_SLE_SE_mapping_report_zh.md)。
'''
(REPORT/'Parse_to_SLE_scANVI_mapping_report_zh.md').write_text(report)
js(REPORT/'COMPLETE.json',{'cells':len(m),'mapping':'SLE Healthy reference -> Parse PBS query adaptation','state_prediction':False});log('ALL COMPLETE '+str(REPORT))
