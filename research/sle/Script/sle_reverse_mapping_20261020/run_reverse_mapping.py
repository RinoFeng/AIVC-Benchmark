"""Reverse constrained SE mapping diagnostic; no State training or disease fitting."""
from pathlib import Path
import os,json,time,hashlib,warnings
os.environ.setdefault('NUMBA_NUM_THREADS','4')
import numpy as np,pandas as pd,joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score
from sklearn.neighbors import NearestNeighbors
import umap
ROOT=Path('/data/zyfeng/State/results/sle_external_validation_20260831');OLD=ROOT/'multicohort_full_se_20260907';A=ROOT/'se_adapter_retrain_20261015';OUT=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/Parse_to_SLE_SE_mapping_20261020');OUT.mkdir(parents=True,exist_ok=True)
def log(s):print(time.strftime('%F %T'),s,flush=True)
def js(path,x):path.write_text(json.dumps(x,indent=2,ensure_ascii=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
a=np.load(A/'adapter.npz');contract=json.loads((A/'contract.json').read_text());cts=list(a['cell_types']);fitdonors=set(contract['fit_healthy_donors']);testdonors={'Donor3','Donor4','Donor6'}
p=pd.read_csv(OLD/'parse_pbs_manifest.csv');p['latent_row']=np.arange(len(p));p['cell_type']=p.mapped_cell_type;p['domain']='Parse';p['cohort']='Parse'
s=pd.read_csv(A/'sle_metadata.tsv.gz',sep='\t',dtype={'donor':str,'cohort':str});s['domain']='SLE';assert s.analysis_state.eq('Healthy').all();assert not fitdonors & set(s.loc[s.cohort.eq('4'),'donor'])
px=np.load(OLD/'parse_pbs_x_state.npy',mmap_mode='r');sx=np.load(OLD/'sle_all_healthy_x_state.npy',mmap_mode='r');assert px.shape[1]==sx.shape[1]==2058
rng=np.random.default_rng(42)
def pick(df,n):
 groups=[rng.permutation(g.index) for _,g in df.groupby('donor',sort=True)];chosen=[];k=0
 while len(chosen)<n:
  progressed=False
  for g in groups:
   if k<len(g):chosen.append(g[k]);progressed=True
   if len(chosen)==n:break
  if not progressed:break
  k+=1
 return df.loc[chosen].copy()
cols=['domain','donor','cohort','cell_type','source_row','latent_row'];chunks=[];counts=[]
for ct in cts:
 pp=p[p.donor.isin(testdonors)&p.cell_type.eq(ct)];ss=s[s.cohort.eq('4')&s.cell_type.eq(ct)&s.donor.ne('ICC_control')];n=min(600,len(pp),len(ss));assert n>0
 chunks.extend([pick(pp,n)[cols],pick(ss,n)[cols]]);counts.append(dict(cell_type=ct,n_per_domain=n,parse_available=len(pp),sle_available=len(ss)))
m=pd.concat(chunks,ignore_index=True);m.to_csv(OUT/'heldout_display_manifest.csv',index=False);pd.DataFrame(counts).to_csv(OUT/'display_counts.csv',index=False)
def load(meta):
 z=np.empty((len(meta),2048),dtype='float32')
 for domain,x in [('Parse',px),('SLE',sx)]:
  ix=np.flatnonzero(meta.domain.eq(domain));z[ix]=x[meta.iloc[ix].latent_row.to_numpy(dtype=int),:2048]
 assert np.isfinite(z).all();return z
z=load(m)
def transform(x,meta,reverse=False):
 out=x.copy();domain='Parse' if reverse else 'SLE'
 for j,ct in enumerate(cts):
  ix=np.flatnonzero(meta.cell_type.eq(ct)&meta.domain.eq(domain));src=a['target_mean'][j] if reverse else a['source_mean'][j];tgt=a['source_mean'][j] if reverse else a['target_mean'][j];sdsrc=a['target_sd'][j] if reverse else a['source_sd'][j];sdtgt=a['source_sd'][j] if reverse else a['target_sd'][j];scale=np.clip(sdtgt/sdsrc,.5,2)
  out[ix]=x[ix]+.25*((tgt-src)+(x[ix]-src)*(scale-1))
 assert np.isfinite(out).all();return out
branches={'Unadapted':z,'SLE_to_Parse':transform(z,m),'Parse_to_SLE':transform(z,m,True)}
mask=m.domain.eq('SLE').to_numpy();assert np.array_equal(branches['Parse_to_SLE'][mask],z[mask]);assert np.array_equal(branches['SLE_to_Parse'][~mask],z[~mask])
np.savez_compressed(OUT/'reverse_adapter.npz',cell_types=a['cell_types'],source_mean=a['target_mean'],source_sd=a['target_sd'],target_mean=a['source_mean'],target_sd=a['source_sd'],scale=np.clip(a['source_sd']/a['target_sd'],.5,2),alpha=.25)
log(f'Independent held-out cells={len(m)}, types={len(cts)}')
# QC is in full 2048-dimensional SE space, not UMAP or its visualization PCA.
rows=[]
for name,x in branches.items():
 for ct in cts:
  ids=np.flatnonzero(m.cell_type.eq(ct));mm=m.iloc[ids];v=x[ids];y=mm.domain.eq('SLE').to_numpy().astype(int);groups=(mm.domain+':'+mm.donor.astype(str)).to_numpy();n0=int((y==0).sum());n1=int((y==1).sum())
  r={'branch':name,'cell_type':ct,'parse_cells':n0,'sle_cells':n1,'mean_distance':float(np.linalg.norm(v[y==0].mean(0)-v[y==1].mean(0)))}
  k=min(30,len(ids)-1);nn=NearestNeighbors(n_neighbors=k+1,n_jobs=4).fit(v).kneighbors(v,return_distance=False)[:,1:];r['opposite_domain_neighbor_fraction']=float((y[nn]!=y[:,None]).mean());auc=[]
  if min(mm[mm.domain.eq(d)].donor.nunique() for d in ['Parse','SLE'])>=3 and min(n0,n1)>=30:
   for train,test in StratifiedGroupKFold(3,shuffle=True,random_state=42).split(v,y,groups):
    if len(set(y[train]))<2 or len(set(y[test]))<2:continue
    clf=make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000,solver='liblinear',random_state=42));clf.fit(v[train],y[train]);auc.append(roc_auc_score(y[test],clf.predict_proba(v[test])[:,1]))
  r['donor_heldout_domain_AUROC']=float(np.mean(auc)) if auc else np.nan;r['auc_valid_folds']=len(auc);rows.append(r)
 pd.DataFrame(rows).to_csv(OUT/'qc_by_type.csv',index=False);log('QC '+name)
q=pd.DataFrame(rows);summary=q.groupby('branch')[['mean_distance','opposite_domain_neighbor_fraction','donor_heldout_domain_AUROC']].mean();summary.to_csv(OUT/'qc_macro.csv')
# Same control-only calibration cells used for visualization PCA; no held-out fitting.
trainparse=set(contract['parse']['path'] for _ in [])  # Explicit donor set below.
trainparse={'Donor2','Donor5','Donor7','Donor8','Donor9','Donor10','Donor11','Donor12'}
ref=[]
for ct in cts:
 pp=p[p.donor.isin(trainparse)&p.cell_type.eq(ct)];ss=s[s.donor.isin(fitdonors)&s.cohort.eq('2')&s.cell_type.eq(ct)];n=min(600,len(pp),len(ss));ref.extend([pick(pp,n)[cols],pick(ss,n)[cols]])
ref=pd.concat(ref,ignore_index=True);ref.to_csv(OUT/'visualization_reference_manifest.csv',index=False);rz=load(ref);pca=PCA(50,svd_solver='randomized',random_state=42).fit(rz);joblib.dump(pca,OUT/'visualization_pca.joblib')
embedding={};palette={'Parse':'#df8b24','SLE':'#168773'};typecolors={ct:plt.get_cmap('tab20')(j) for j,ct in enumerate(cts)};order=np.random.default_rng(42).permutation(len(m))
for name,x in branches.items():
 log('UMAP '+name);e=umap.UMAP(n_neighbors=30,min_dist=.3,metric='euclidean',random_state=42,n_jobs=1).fit_transform(pca.transform(x));np.save(OUT/(name+'_umap.npy'),e);embedding[name]=e
fig,axes=plt.subplots(2,3,figsize=(22,12));fig.subplots_adjust(left=.035,right=.84,top=.88,bottom=.04,wspace=.1,hspace=.12)
labels={'Unadapted':'Frozen SE: no mapping','SLE_to_Parse':'SLE Healthy -> Parse PBS','Parse_to_SLE':'Parse PBS -> SLE Healthy'}
for j,(name,e) in enumerate(embedding.items()):
 for i,(key,pal) in enumerate([('domain',palette),('cell_type',typecolors)]):
  ax=axes[i,j];ax.scatter(e[order,0],e[order,1],c=[pal[v] for v in m.iloc[order][key]],s=3,alpha=.5,rasterized=True);ax.set_xticks([]);ax.set_yticks([])
  if i==0:ax.set_title(labels[name],fontsize=17,pad=12)
  if j==0:ax.set_ylabel('Data source' if i==0 else 'Cell type',fontsize=16)
  if j==2:ax.legend(handles=[Line2D([],[],marker='o',ls='',color=color,label=label) for label,color in pal.items()],bbox_to_anchor=(1.02,1),loc='upper left',fontsize=11 if i else 14,frameon=False)
fig.suptitle('Independent-donor check: Parse Donor3/4/6 and C4 Healthy\nSame cells and visualization PCA; each panel has independently fitted UMAP',fontsize=18)
for ext in ['png','pdf']:fig.savefig(OUT/('SE_mapping_directions.'+ext),dpi=180,bbox_inches='tight')
plt.close(fig)
# Complementary fixed SLE-reference chart; SLE query coordinates remain identical.
log('Fit SLE-only reference UMAP')
rr=rz[ref.domain.eq('SLE')];spca=PCA(50,svd_solver='randomized',random_state=42).fit(rr);su=umap.UMAP(n_neighbors=30,min_dist=.3,random_state=42,n_jobs=1).fit(spca.transform(rr));e0=su.transform(spca.transform(z));e1=e0.copy();e1[~mask]=su.transform(spca.transform(branches['Parse_to_SLE'][~mask]));np.savez_compressed(OUT/'fixed_SLE_reference_coordinates.npz',before=e0,after=e1,reference=su.embedding_);joblib.dump(spca,OUT/'SLE_reference_visualization_pca.joblib');joblib.dump(su,OUT/'SLE_reference_umap.joblib')
fig,axes=plt.subplots(1,2,figsize=(15,6),layout='constrained')
for ax,e,title in zip(axes,[e0,e1],['Unadapted queries','Parse -> SLE; alpha=0.25']):
 ax.scatter(su.embedding_[:,0],su.embedding_[:,1],s=2,color='#cccccc',alpha=.25,rasterized=True)
 ax.scatter(e[order,0],e[order,1],c=[palette[v] for v in m.iloc[order].domain],s=4,alpha=.55,rasterized=True);ax.set_title(title,fontsize=16);ax.set_xlabel('Fixed SLE-reference UMAP 1');ax.set_ylabel('Fixed SLE-reference UMAP 2')
axes[1].legend(handles=[Line2D([],[],marker='o',ls='',color=color,label=label) for label,color in palette.items()],loc='best');fig.suptitle('One frozen SLE Healthy reference layout | projection is not proof of alignment',fontsize=16)
for ext in ['png','pdf']:fig.savefig(OUT/('fixed_SLE_reference.'+ext),dpi=180,bbox_inches='tight')
plt.close(fig)
def table(df):
 d=df.reset_index();return '| '+' | '.join(map(str,d.columns))+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(f'{v:.4f}' if isinstance(v,float) else str(v) for v in row)+' |' for row in d.itertuples(index=False,name=None))
counts=pd.read_csv(A/'adapter_fit_counts.csv');counts.to_csv(OUT/'full_fit_counts_reused.csv',index=False)
text=f'''# Parse-PBMC 到 SLE Healthy 的反向SE映射诊断

日期：2026-10-20。**方法是冻结SE后的受约束Diagonal adapter，不是scANVI/scArches反向参考训练。** 不重训State、不做cytokine预测，不使用Managed/Flare拟合。旧SLE结果保留不变。

## 目的与数据

检查参考方向反转后，同类细胞的来源差异是否减小，同时避免仅在拟合数据上观察效果。使用已保存的全量SE编码前2048个生物学维度；末尾10个dataset维度不参与本次分析。支持14种有兼容标签的类型；未知/不支持类型不强制配对。

参数来自既有14类型、donor等权矩估计：Parse 8个训练donor的全部可用PBS、C2合格Healthy donor的全部可用细胞，不是本次绘图子集拟合。细胞数见full_fit_counts_reused.csv。Plasmablast等低支持类型需谨慎解读。

独立展示与QC使用Parse Donor3/4/6和C4 Healthy，均未用于适配矩拟合；相同细胞跨三图配对。每类型两个来源等量、每来源最多600，来源内轮询donor平衡抽取，共{len(m):,}个细胞。这是绘图/QC抽样上限，不是拟合细胞上限；完整行号见heldout_display_manifest.csv。

## 变换公式

反向：s=clip(sd_SLE/sd_Parse,0.5,2)，z_new=z+0.25×[(mu_SLE−mu_Parse)+(z−mu_Parse)×(s−1)]。

只修改Parse，SLE保持原值。正向对照则交换两侧，仅修改SLE。alpha=.25固定，不为了图混合而调大；比例限制后有效缩放在0.875–1.25。**交换均值/方差后重算反向变换，不是原收缩变换的精确数学逆。**

## 三方向配对UMAP

![三方向比较](SE_mapping_directions.png)

上排按来源、下排按类型。同样细胞和同一visualization PCA50，每panel独立拟合UMAP（30邻居、min_dist=.3、seed42）。比较同类细胞的局部混合，不比较面板绝对轴坐标。PCA只用于可视化；mapping和高维QC均在2048维。

## 固定SLE参考坐标

![固定SLE坐标](fixed_SLE_reference.png)

C2 Healthy校准细胞拟合SLE-only PCA50/UMAP，然后将未适配与反向适配的Parse查询投影到同一个布局；C4 Healthy坐标保持不变。灰色背景为参考细胞。该图便于看同一坐标中的移动，但UMAP.transform会把域外点投影到已有结构，**视觉贴近不能单独证明跨域问题解决**。

## 独立donor高维QC

{table(summary)}

mean_distance：各类型两个域的平均SE向量欧氏距离，越小仅表示位置更近。opposite_domain_neighbor_fraction：每类型内部30邻居来自另一个域的比例，等量抽样下随机混合基准约0.5。domain AUROC：按类型、2048维、StandardScaler+L2 LogisticRegression，按domain:donor分组3折，训练与测试donor不重叠；接近0.5代表该分类器较难分来源。类型样本/独立donor不足时留空，不补0。表为类型宏平均，逐类型有效折数见qc_by_type.csv。

不将AUROC作为唯一硬gate，不从图或这些QC推断扰动预测准确率。标签用于拟合分类型adapter，因此不能再用同一标签transfer得分证明无监督生物学保留。统一按原标签着色用于排查明显混类，但不是独立注释验证。

## 如何使用本结果

若反向后均值距离下降而AUROC仍高，说明只消除了部分位置/尺度差异，剩余来源信息仍强；不应宣称mapping成功。如果二维图混合但高维仍可区分，也不矛盾。反向表现更好亦不意味着Parse训练的State可以直接读取该SLE坐标，模型输入坐标改变后需另外验证或重训。

本轮是健康对照之间的几何敏感性分析，不是疾病效应恢复，也不是模型预测真实性验证。下一步是否开展SLE-only scANVI reference/query adaptation应另立合同，不能把本图称为其结果。
'''
(OUT/'Parse_to_SLE_SE_mapping_report_zh.md').write_text(text)
js(OUT/'COMPLETE.json',{'method':'reverse frozen-SE donor-balanced constrained diagonal','alpha':.25,'cells':len(m),'types':cts,'adapter_sha256':hashlib.sha256((A/'adapter.npz').read_bytes()).hexdigest(),'disease_fit':False,'evaluation':'independent Parse3/4/6 and C4 Healthy','scope':'mapping QC only; no State inference'})
log('DONE '+str(OUT))
