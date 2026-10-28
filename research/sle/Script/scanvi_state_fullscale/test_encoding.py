"""CPU cached-sample test of gene ordering and frozen registry transfer."""
import numpy as np,pandas as pd,anndata as ad,scvi
from common import *
scvi.settings.seed=42
src=ad.read_h5ad(BASE/'scanvi_gene_space_ablation_20260924/data/balanced6000/parse_response_retention.h5ad',backed='r')
ids=np.sort([np.flatnonzero(src.obs.cell_type.astype(str).eq(c))[0] for c in TYPES]);a=ad.AnnData(src.X[ids],obs=src.obs.iloc[ids].copy(),var=src.var.copy())
def prepare(a):
 a.layers['counts']=a.X;a.obs['reference_batch']=pd.Categorical(['Parse']*len(a),categories=['Parse','SLE']);a.obs['scanvi_label']=pd.Categorical(a.obs.cell_type.astype(str),categories=TYPES+['Unknown']);return a
m=scvi.model.SCANVI.load(REF/'scanvi_model',adata=prepare(a),accelerator='cpu')
q=ad.AnnData(src.X[:128],obs=src.obs.iloc[:128].copy(),var=src.var.copy());src.file.close();v=m.get_latent_representation(adata=prepare(q),batch_size=64)
old=pd.read_csv(REF/'parse_metadata.tsv.gz',sep='\t',index_col=0);ids=old.index.get_indexer(q.obs_names);assert (ids>=0).all();z=np.load(REF/'parse_latent_scanvi.npy',mmap_mode='r');err=float(np.max(abs(v-z[ids])));assert err<.01,err
print('PASS frozen encoding cache agreement',err)
