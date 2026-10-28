"""Encode disease using the SAME frozen joint reference; no query optimization."""
import os,json,time
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scvi
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_pilot_20261008')
REF=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_joint_reference_allpert_20260928/models/latent_128')
DATA=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_gene_space_ablation_20260924/data/balanced6000')
scvi.settings.seed=42
print(time.ctime(),'load frozen SLE counts',flush=True)
a=ad.read_h5ad(DATA/'sle_query.h5ad');a.obs['reference_batch']=pd.Categorical(['SLE']*len(a),categories=['Parse','SLE']);a.obs['scanvi_label']=pd.Categorical(a.obs.cell_type.astype(str),categories=sorted(a.obs.cell_type.astype(str).unique())+['Unknown']);a.layers['counts']=a.X
model=scvi.model.SCANVI.load(REF/'scanvi_model',adata=a,accelerator='gpu')
print(time.ctime(),'encode all states with frozen model',flush=True)
z=model.get_latent_representation(adata=a,batch_size=2048).astype('float32');assert np.isfinite(z).all()
old=pd.read_csv(REF/'sle_healthy_metadata.tsv.gz',sep='\t',index_col=0);idx=a.obs_names.get_indexer(old.index);assert (idx>=0).all();cached=np.load(REF/'sle_healthy_latent_scanvi.npy');err=float(abs(z[idx]-cached).max());assert err<.01,err
np.save(R/'sle_latent.npy',z);a.obs.to_csv(R/'sle_metadata.tsv.gz',sep='\t');(R/'ENCODING_COMPLETE.json').write_text(json.dumps({'n_cells':len(a),'latent_dim':128,'cached_healthy_max_abs_error':err,'no_training':True,'reference':str(REF)},indent=2));print(time.ctime(),'ENCODING COMPLETE',err,flush=True)
