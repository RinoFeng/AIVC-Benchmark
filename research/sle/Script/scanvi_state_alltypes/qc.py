"""Explicitly sampled diagnostic QC, separate from uncapped reference/State training."""
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score,roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from common import *

def pick(o,mask,cap=256):
 r=np.random.default_rng(42);parts=[]
 for ids in o.loc[mask].groupby(['donor','cell_type'],observed=True).groups.values():
  ids=np.asarray(ids,dtype='int64');parts.append(r.choice(ids,min(cap,len(ids)),replace=False))
 return np.sort(np.concatenate(parts)) if parts else np.array([],dtype='int64')
def main():
 out=ROOT/'qc';out.mkdir(exist_ok=True);c=contract();po=metadata('parse').reset_index(drop=True);so=metadata('sle').reset_index(drop=True)
 pz=np.load(ROOT/'encoded/parse_latent.npy',mmap_mode='r');sz=np.load(ROOT/'encoded/sle_latent.npy',mmap_mode='r')
 assert len(po)==len(pz) and len(so)==len(sz)
 assert not (so.reference_eligible&(~so.analysis_state.eq('Healthy')|so.cohort.eq('4'))).any()
 assert set(po.loc[po.reference_eligible,'donor'])==TRAIN
 pa=pick(po,po.split.eq('train')&po.cytokine.eq('PBS'));pv=pick(po,po.split.eq('val')&po.cytokine.eq('PBS'));pt=pick(po,po.split.eq('test')&po.cytokine.eq('PBS'));sh=pick(so,so.analysis_state.eq('Healthy'))
 clf=make_pipeline(StandardScaler(),LogisticRegression(max_iter=1000,C=.1));clf.fit(pz[pa],po.iloc[pa].cell_type)
 rows=[]
 for label,ix in [('Parse_Donor1',pv),('Parse_test',pt)]:rows.append({'query':label,'n_cells':len(ix),'balanced_accuracy':float(balanced_accuracy_score(po.iloc[ix].cell_type,clf.predict(pz[ix])))})
 known=sh[so.iloc[sh].cell_type.ne('Unknown').to_numpy()];pred=clf.predict(sz[known]);pd.DataFrame({'row':known,'donor':so.iloc[known].donor.to_numpy(),'cohort':so.iloc[known].cohort.to_numpy(),'true_label':so.iloc[known].cell_type.to_numpy(),'predicted_label':pred}).to_csv(out/'sle_label_transfer_sample.csv',index=False)
 for co in sorted(so.cohort.unique()):
  ix=known[so.iloc[known].cohort.eq(co).to_numpy()]
  if len(ix):rows.append({'query':'SLE_C'+co,'n_cells':len(ix),'balanced_accuracy':float(balanced_accuracy_score(so.iloc[ix].cell_type,clf.predict(sz[ix])))})
 pd.DataFrame(rows).to_csv(out/'label_transfer.csv',index=False)
 # Domain classifier fitted without C4; evaluated on held-out Parse and frozen C4 per type.
 domains=[]
 for ct in c['types']:
  a=pa[po.iloc[pa].cell_type.eq(ct).to_numpy()];b=sh[(so.iloc[sh].cell_type.eq(ct)&so.iloc[sh].reference_eligible).to_numpy()]
  aa=pt[po.iloc[pt].cell_type.eq(ct).to_numpy()];bb=sh[(so.iloc[sh].cell_type.eq(ct)&so.iloc[sh].cohort.eq('4')&~so.iloc[sh].donor.isin(so.loc[so.reference_eligible,'donor'])).to_numpy()]
  if min(len(a),len(b),len(aa),len(bb))<20:domains.append({'cell_type':ct,'status':'insufficient_cells','auroc':None});continue
  d=make_pipeline(StandardScaler(),LogisticRegression(max_iter=500,C=.1,class_weight='balanced'));d.fit(np.vstack([pz[a],sz[b]]),np.r_[np.zeros(len(a)),np.ones(len(b))]);score=d.predict_proba(np.vstack([pz[aa],sz[bb]]))[:,1]
  domains.append({'cell_type':ct,'status':'evaluated','auroc':float(roc_auc_score(np.r_[np.zeros(len(aa)),np.ones(len(bb))],score))})
 pd.DataFrame(domains).to_csv(out/'domain_auc_C4_donor_heldout.csv',index=False)
 # Full latent group means, not a new perturbation-retention success gate.
 pm=[]
 for k,ids in po.groupby(['donor','cell_type','cytokine'],observed=True).indices.items():pm.append((*k,len(ids),float(np.linalg.norm(pz[ids].mean(0)))))
 pd.DataFrame(pm,columns=['donor','cell_type','cytokine','n_cells','latent_mean_norm']).to_csv(out/'parse_condition_coverage.csv',index=False)
 sample=np.vstack([pz[pa],pz[pt],sz[sh]]);anno=pd.concat([po.iloc[pa].assign(domain='Parse_train'),po.iloc[pt].assign(domain='Parse_test'),so.iloc[sh].assign(domain='SLE_Healthy')],ignore_index=True)
 # UMAP is visualization only; declare any global cap explicitly in its manifest.
 limit=100000;r=np.random.default_rng(42);ix=np.sort(r.choice(len(sample),min(limit,len(sample)),replace=False));sample=sample[ix];anno=anno.iloc[ix].copy()
 anno.to_csv(out/'umap_cells.csv',index=False)
 import umap
 embedding=umap.UMAP(n_neighbors=30,min_dist=.3,random_state=42).fit_transform(sample);np.save(out/'umap.npy',embedding)
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,axes=plt.subplots(1,2,figsize=(18,7),layout='constrained')
 for ax,key in zip(axes,['domain','cell_type']):
  for label in sorted(anno[key].unique()):mask=anno[key].eq(label).to_numpy();ax.scatter(embedding[mask,0],embedding[mask,1],s=1,alpha=.4,label=label,rasterized=True)
  ax.set_title(key);ax.set_xticks([]);ax.set_yticks([]);ax.legend(markerscale=6,fontsize=8,loc='upper left',bbox_to_anchor=(1,1))
 fig.savefig(out/'alltypes_reference_umap.png',dpi=180);plt.close(fig)
 js(out/'QC_SCOPE.json',{'training_cell_cap':None,'diagnostic_cap_per_donor_type':256,'umap_global_cap':limit,'umap_n_cells':len(sample),'same_embedding_all_panels':True,'C4_used_for_fitting':False,'automatic_biological_gate':False,'note':'AUROC and label transfer are descriptive. Not proof of perturbation transfer. Old gate is not overridden.'})
 js(out/'ENGINEERING_PASS.json',{'metadata_splits_checked':True,'reference_hash':sha(ROOT/'reference/scanvi/model/model.pt'),'scientific_transfer_validated':False})
 log('QC complete; engineering pass is NOT a scientific gate pass')
if __name__=='__main__':main()
