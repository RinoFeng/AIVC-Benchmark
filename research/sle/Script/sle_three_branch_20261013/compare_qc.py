"""New UMAPs on identical cell IDs; held-out classification does not use UMAP."""
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score,roc_auc_score
from sklearn.neighbors import NearestNeighbors
import umap
from common import *
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013')
def main():
 out=R/'comparison';out.mkdir(exist_ok=True)
 po=pd.read_csv(R/'joint/audit/parse_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False,dtype={'donor':str,'cohort':str}).reset_index(drop=True)
 so=pd.read_csv(R/'joint/audit/sle_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False,dtype={'donor':str,'cohort':str}).reset_index(drop=True)
 pool=pd.concat([po[po.cytokine.eq('PBS')].assign(domain='Parse',original_row=lambda x:x.index),so[so.analysis_state.eq('Healthy')&so.donor.ne('ICC_control')].assign(domain='SLE',original_row=lambda x:x.index)],ignore_index=True)
 rng=np.random.default_rng(42);ids=[]
 for _,g in pool.groupby(['domain','cohort','donor','cell_type'],observed=True):ids.extend(rng.choice(g.index,min(256,len(g)),replace=False))
 ids=np.sort(ids)
 if len(ids)>100000:ids=np.sort(rng.choice(ids,100000,replace=False))
 a=pool.iloc[ids].reset_index(drop=True);a['fit_role']=np.where(a.reference_eligible,'reference_fit_pool','not_reference_fit');a.to_csv(out/'fixed_umap_cells.csv',index=False)
 rows=[];embeddings={};moved={}
 for branch in ['unadapted','mapping','joint']:
  log('QC '+branch);pz=np.load(R/branch/'encoded/parse_latent.npy',mmap_mode='r');sz=np.load(R/branch/'encoded/sle_latent.npy',mmap_mode='r')
  z=np.empty((len(a),128),dtype='float32')
  for d,data in [('Parse',pz),('SLE',sz)]:mask=a.domain.eq(d).to_numpy();z[mask]=data[a.loc[mask,'original_row']]
  assert np.isfinite(z).all()
  if branch=='unadapted':base=z.copy()
  if branch=='mapping':
   for d in ['Parse','SLE']:
    ix=a.domain.eq(d);moved[d]=float(np.median(np.linalg.norm(z[ix]-base[ix],axis=1)))
   assert moved['SLE']>1e-6,'Mapping no-op: stop before State'
  tr=a.domain.eq('Parse')&a.split.eq('train');test_sle=a.domain.eq('SLE')&a.cohort.eq('4')&~a.reference_eligible
  clf=make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000));clf.fit(z[tr],a.loc[tr,'cell_type'])
  for ct in sorted(a.cell_type.unique()):
   if ct=='Unknown':continue
   m=a.cell_type.eq(ct);fit=m&((tr)|(a.domain.eq('SLE')&a.reference_eligible));test=m&((a.domain.eq('Parse')&a.split.eq('test'))|test_sle)
   y=a.domain.eq('SLE').astype(int).to_numpy();row={'branch':branch,'cell_type':ct}
   if len(set(y[fit]))==2 and len(set(y[test]))==2 and min(np.bincount(y[test]))>=20:
    c=make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=500,class_weight='balanced'));c.fit(z[fit],y[fit]);row['heldout_domain_auc']=roc_auc_score(y[test],c.predict_proba(z[test])[:,1])
    # Equal source quotas for a transparent local mixing reference (chance approx .5).
    rr=np.random.default_rng(42);i0=np.flatnonzero(test&~a.domain.eq('SLE'));i1=np.flatnonzero(test&a.domain.eq('SLE'));n=min(1000,len(i0),len(i1));ii=np.r_[rr.choice(i0,n,False),rr.choice(i1,n,False)]
    nn=NearestNeighbors(n_neighbors=min(31,len(ii))).fit(z[ii]).kneighbors(z[ii],return_distance=False)[:,1:];row['balanced_cross_knn']=float((y[ii][nn]!=y[ii,None]).mean());row['mixing_cells_per_source']=n
   else:row['status']='insufficient_heldout_support'
   if (m&test_sle).sum():row['C4_type_recall']=float((clf.predict(z[m&test_sle])==ct).mean())
   row['n_C4']=int((m&test_sle).sum());rows.append(row)
  target=test_sle&a.cell_type.ne('Unknown');score=balanced_accuracy_score(a.loc[target,'cell_type'],clf.predict(z[target]));log(f'{branch} C4 type balanced accuracy={score:.4f}')
  embedding=umap.UMAP(n_neighbors=30,min_dist=.3,metric='euclidean',random_state=42,n_jobs=1).fit_transform(z);np.save(out/f'{branch}_umap.npy',embedding);embeddings[branch]=embedding
  js(R/branch/'qc/ENGINEERING_PASS.json',{'reference_hash':sha(R/branch/'reference/scanvi/model/model.pt'),'fixed_ID_QC':True,'scientific_gate_pass':False,'status':'engineering completion only, predictions exploratory'})
 pd.DataFrame(rows).to_csv(out/'heldout_qc_by_type.csv',index=False);js(out/'mapping_movement.json',moved)
 colors={'Parse':'#dd8c27','SLE':'#168773'};types=sorted(a.cell_type.unique());typecolors={ct:plt.get_cmap('tab20')(i%20) for i,ct in enumerate(types)}
 for scope,mask in [('all_display',np.ones(len(a),dtype=bool)),('heldout',((a.domain.eq('Parse')&a.split.eq('test'))|test_sle).to_numpy())]:
  fig,axes=plt.subplots(2,3,figsize=(22,13));fig.subplots_adjust(left=.04,right=.83,top=.91,bottom=.05,hspace=.15,wspace=.12)
  for col,b in enumerate(embeddings):
   e=embeddings[b]
   for row,key,palette in [(0,'domain',colors),(1,'cell_type',typecolors)]:
    ax=axes[row,col]
    for name,color in palette.items():
     ix=mask&a[key].eq(name).to_numpy();ax.scatter(e[ix,0],e[ix,1],s=2,alpha=.45,color=color,label=name,rasterized=True)
    ax.set_xticks([]);ax.set_yticks([])
    if row==0:ax.set_title(b,fontsize=19)
   axes[0,0].set_ylabel('Data source',fontsize=17);axes[1,0].set_ylabel('Cell type',fontsize=17)
  axes[0,2].legend(loc='upper left',bbox_to_anchor=(1.02,1),markerscale=5,fontsize=14)
  axes[1,2].legend(loc='upper left',bbox_to_anchor=(1.02,1),markerscale=5,fontsize=10)
  fig.suptitle(f'Matched-cell comparison: {scope}; separately fitted UMAP axes',fontsize=19);fig.savefig(out/f'three_branch_{scope}.png',dpi=200);fig.savefig(out/f'three_branch_{scope}.pdf');plt.close(fig)
 js(out/'COMPLETE.json',{'n_display':len(a),'manifest_sha256':sha(out/'fixed_umap_cells.csv'),'same_cells_all_branches':True,'heldout_panel':'subset of joint visualization, not UMAP transform validation','no_Disease_visualization_or_tuning':True})
if __name__=='__main__':main()
