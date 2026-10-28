"""SYNTHETIC engineering test ONLY; never evidence for biological performance."""
import tempfile
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,scvi
from scipy import sparse
import reference as r
scvi.settings.seed=42
root=Path(tempfile.mkdtemp(prefix='alltypes_engineering_'));r.ROOT=root;(root/'reference').mkdir()
n=800
obs=pd.DataFrame({'reference_batch':pd.Categorical(['Parse','SLE']*(n//2)),'scanvi_label':pd.Categorical([str(i%18) if i%5 else 'Unknown' for i in range(n)])},index=[str(i) for i in range(n)])
a=ad.AnnData(sparse.csr_matrix(np.random.default_rng(42).poisson(1,(n,128)).astype('float32')),obs=obs);path=root/'toy.h5ad';a.write_h5ad(path);a=ad.read_h5ad(path,backed='r')
scvi.model.SCVI.setup_anndata(a,batch_key='reference_batch',labels_key='scanvi_label')
v=scvi.model.SCVI(a,n_latent=8,n_hidden=32,n_layers=1,gene_likelihood='nb')
split=[np.arange(640),np.arange(640,800),np.array([],dtype='int64')]
v=r.fit_stage(v,'scvi',1,split,64)
s=scvi.model.SCANVI.from_scvi_model(v,labels_key='scanvi_label',unlabeled_category='Unknown');s=r.fit_stage(s,'scanvi',1,split,64)
z=s.get_latent_representation(batch_size=64);assert z.shape==(800,8) and np.isfinite(z).all()
print('PASS synthetic backed CSR, scVI/scANVI full-label training, checkpoint restore, encoding; NOT SCIENTIFIC RESULTS',root)
