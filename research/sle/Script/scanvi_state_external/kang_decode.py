import os,json,time
from pathlib import Path
import anndata as ad
import numpy as np,pandas as pd,scvi,torch
from scipy import sparse
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831');K=BASE/'scanvi_state_kang_20261008';R=Path(os.environ.get('STATE_RUN',str(BASE/'scanvi_state_pilot_20261008')));OUT=R/'kang';REF=BASE/'scanvi_joint_reference_allpert_20260928/models/latent_128';DATA=BASE/'scanvi_gene_space_ablation_20260924/data/balanced6000'
a=ad.read_h5ad(K/'kang_counts6000.h5ad');a.obs['reference_batch']=pd.Categorical(['SLE']*len(a),categories=['Parse','SLE']);from frozen_reference import load_reference; m=load_reference();m.module.eval();z=np.load(OUT/'predicted_cell_latents.npy');o=pd.read_csv(OUT/'predicted_cell_metadata.csv',dtype={'donor':str});assert len(z)==len(o)
# Read the actual registered batch code rather than assuming SLE=1.
registry=m.adata_manager.get_state_registry('batch').categorical_mapping;code=list(registry).index('SLE');decoded=np.empty((len(z),len(a.var)),dtype='float32')
with torch.inference_mode():
    for i in range(0,len(z),512):
        zz=torch.as_tensor(z[i:i+512],device=m.device);v=m.module.generative(z=zz,library=torch.full((len(zz),1),float(np.log(1e4)),device=m.device),batch_index=torch.full((len(zz),1),code,dtype=torch.long,device=m.device))['px'].mu
        assert torch.isfinite(v).all() and (v>=0).all();assert torch.allclose(v.sum(1),torch.full((len(zz),),1e4,device=m.device),rtol=.01,atol=.1)
        decoded[i:i+len(zz)]=torch.log1p(v).cpu().numpy()
def norm(x):
    x=x.tocsr().astype('float32');lib=np.asarray(x.sum(1)).ravel();assert (lib>0).all();x=(sparse.diags(1e4/lib)@x).tocsr();x.data=np.log1p(x.data);return x
real=norm(a.X);pa=ad.read_h5ad(DATA/'parse_response_retention.h5ad');assert pa.var_names.equals(a.var_names);mask=pa.obs.split.astype(str).eq('train')&pa.obs.cytokine.astype(str).isin(['PBS','IFN-beta'])&pa.obs.cell_type.astype(str).isin(a.obs.cell_type.astype(str).unique());pa=pa[mask].copy();px=norm(pa.X);baseline={}
for ct in a.obs.cell_type.astype(str).unique():
    dd=[]
    for d,g in pa.obs[pa.obs.cell_type.astype(str).eq(ct)].groupby('donor',observed=True):
        s=pa.obs.donor.astype(str).eq(str(d))&pa.obs.cell_type.astype(str).eq(ct);i=np.flatnonzero(s&pa.obs.cytokine.astype(str).eq('IFN-beta'));j=np.flatnonzero(s&pa.obs.cytokine.astype(str).eq('PBS'));
        if len(i)==0 or len(j)==0:continue
        dd.append(np.asarray(px[i].mean(0)-px[j].mean(0)).ravel())
    assert len(dd)>0;baseline[ct]=np.mean(dd,0)
def score(t,p):
    nt=np.linalg.norm(t);nn=np.linalg.norm(p);ii=np.argsort(-abs(t))[:100];jj=np.argsort(-abs(p))[:100];shared=np.intersect1d(ii,jj)
    return dict(cosine=float(t@p/nt/nn) if nn>1e-12 else np.nan,distance_gain=float(1-np.linalg.norm(t-p)/nt),norm_ratio=float(nn/nt),signed_top100=float(((np.sign(t[shared])==np.sign(p[shared]))&(p[shared]!=0)).sum()/100))
observed=a.var.observed.to_numpy(bool);rows=[]
for (d,ct),g in a.obs.groupby(['donor','cell_type'],observed=True):
    sel=a.obs.donor.astype(str).eq(str(d))&a.obs.cell_type.astype(str).eq(ct);i=np.flatnonzero(sel&a.obs.stim.eq('stim'));j=np.flatnonzero(sel&a.obs.stim.eq('ctrl'));c=np.asarray(real[j].mean(0)).ravel();t=np.asarray(real[i].mean(0)).ravel()-c
    pp=o.donor.eq(str(d))&o.cell_type.eq(ct);pred=decoded[pp&o.condition.eq('IFN-beta')].mean(0);ctrl=decoded[pp&o.condition.eq('PBS')].mean(0)
    for name,delta in [('State_scANVI',pred-ctrl),('State_scANVI_absolute',pred-c),('Parse_train_transfer',baseline[ct]),('No_change',np.zeros_like(t))]:rows.append(dict(donor=str(d),cell_type=ct,method=name,n_ctrl=len(j),n_stim=len(i),eligible=min(len(i),len(j))>=20,**score(t[observed],delta[observed])))
f=pd.DataFrame(rows);f.to_csv(OUT/'gene_metrics.csv',index=False);summary=f[f.eligible].groupby(['method','donor'])[['cosine','distance_gain','norm_ratio','signed_top100']].mean().groupby('method').mean();summary.to_csv(OUT/'gene_summary.csv');print(summary.to_string());(OUT/'DECODE_COMPLETE.json').write_text(json.dumps({'n_observed_genes':int(observed.sum()),'gene_universe':6000,'normalization':'log1p(10000 counts / sum of counts over input6000 genes)','library_decoder':10000,'per_cell_decode':True,'n_predicted_cells':len(z)},indent=2))
