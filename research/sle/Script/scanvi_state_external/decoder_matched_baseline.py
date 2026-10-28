"""A decoder-matched effect-transfer baseline isolates State from decoder smoothing."""
import os,json
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,torch
from scipy import sparse
from frozen_reference import load_reference,BASE,REF,DATA
R=Path(os.environ.get('STATE_RUN',str(BASE/'scanvi_state_pilot_20261008')));OUT=R/'kang';K=BASE/'scanvi_state_kang_20261008'
a=ad.read_h5ad(K/'kang_counts6000.h5ad');ko=a.obs.reset_index(drop=True);ko.donor=ko.donor.astype(str);z=np.load(K/'kang_latents.npz')['SLE'];po=pd.read_csv(REF/'parse_metadata.tsv.gz',sep='\t');pz=np.load(REF/'parse_latent_scanvi.npy');refs={}
for ct in ko.cell_type.unique():
    dd=[]
    for donor in po[po.split.eq('train')].donor.unique():
        q=po.split.eq('train')&po.donor.eq(donor)&po.cell_type.eq(ct);i=np.flatnonzero(q&po.cytokine.eq('IFN-beta'));j=np.flatnonzero(q&po.cytokine.eq('PBS'))
        if len(i) and len(j):dd.append(pz[i].mean(0)-pz[j].mean(0))
    refs[ct]=np.mean(dd,0)
m=load_reference();m.module.eval();code=list(m.adata_manager.get_state_registry('batch').categorical_mapping).index('SLE');obs=a.var.observed.to_numpy(bool);x=a.X.tocsr().astype('float32');x=(sparse.diags(1e4/np.asarray(x.sum(1)).ravel())@x).tocsr();x.data=np.log1p(x.data)
def decode(z):
    chunks=[]
    with torch.inference_mode():
        for i in range(0,len(z),512):
            zz=torch.as_tensor(z[i:i+512],device=m.device);mu=m.module.generative(z=zz,library=torch.full((len(zz),1),float(np.log(1e4)),device=m.device),batch_index=torch.full((len(zz),1),code,dtype=torch.long,device=m.device))['px'].mu;chunks.append(torch.log1p(mu).cpu().numpy())
    return np.concatenate(chunks).mean(0)
rows=[]
for (d,ct),g in ko.groupby(['donor','cell_type'],sort=True):
    i=g.index[g.stim.eq('stim')].to_numpy();j=g.index[g.stim.eq('ctrl')].to_numpy();t=np.asarray(x[i].mean(0)-x[j].mean(0)).ravel()[obs];v=(decode(z[j]+refs[ct])-decode(z[j]))[obs];nt=np.linalg.norm(t);nv=np.linalg.norm(v);overlap=np.intersect1d(np.argsort(-abs(t))[:100],np.argsort(-abs(v))[:100]);rows.append(dict(donor=d,cell_type=ct,method='Parse_latent_transfer_decoded',n_ctrl=len(j),n_stim=len(i),eligible=min(len(i),len(j))>=20,cosine=float(t@v/nt/nv),distance_gain=float(1-np.linalg.norm(t-v)/nt),norm_ratio=float(nv/nt),signed_top100=float((np.sign(t[overlap])==np.sign(v[overlap])).sum()/100)))
f=pd.read_csv(OUT/'gene_metrics.csv',dtype={'donor':str});f=f[~f.method.eq('Parse_latent_transfer_decoded')];f=pd.concat([f,pd.DataFrame(rows)],ignore_index=True);f.to_csv(OUT/'gene_metrics.csv',index=False);s=f[f.eligible].groupby(['method','donor'])[['cosine','distance_gain','norm_ratio','signed_top100']].mean().groupby('method').mean();s.to_csv(OUT/'gene_summary.csv');print(s.to_string());(OUT/'MATCHED_BASELINE_COMPLETE.json').write_text(json.dumps({'reference':'Parse train donors only, same frozen latent and decoder, no State','n_primary':23},indent=2))
