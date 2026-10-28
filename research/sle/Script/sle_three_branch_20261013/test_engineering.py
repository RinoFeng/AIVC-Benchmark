"""Synthetic interface tests ONLY, not a reduced scientific experiment."""
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,scvi,torch
from scipy import sparse
from reference_branches import fit,split
from common import js
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013/checks')
R.mkdir(exist_ok=True)
def main():
 scvi.settings.seed=42;r=np.random.default_rng(42)
 a=ad.AnnData(sparse.csr_matrix(r.poisson(2,(400,64)).astype('float32')),obs=pd.DataFrame({'reference_batch':['Parse']*400,'scanvi_label':['A','B']*200,'donor':['D1']*200+['D2']*200,'cell_type':['A','B']*200,'cytokine':['PBS']*400},index=[f'x{i}' for i in range(400)]))
 a.obs.scanvi_label=pd.Categorical(a.obs.scanvi_label,categories=['A','B','Unknown'])
 eligible=np.arange(400)<300;ix=split(a,eligible);assert len(np.intersect1d(ix[0],ix[1]))==0 and max(np.r_[ix[0],ix[1]])<300
 q=a[300:].copy();a=a[:300].copy();ix=split(a,np.ones(len(a),dtype=bool))
 scvi.model.SCVI.setup_anndata(a,batch_key='reference_batch',labels_key='scanvi_label')
 v=scvi.model.SCVI(a,n_hidden=32,n_latent=8,n_layers=2,gene_likelihood='nb');v=fit(v,R/'scvi',1,ix,False)
 m=scvi.model.SCANVI.from_scvi_model(v,labels_key='scanvi_label',unlabeled_category='Unknown');m=fit(m,R/'scanvi',1,ix,True)
 q.obs['reference_batch']='SLE';scvi.model.SCANVI.prepare_query_anndata(q,m)
 mq=scvi.model.SCANVI.load_query_data(q,m,accelerator='gpu',freeze_expression=False,freeze_classifier=True,freeze_batchnorm_encoder=True,freeze_batchnorm_decoder=True,freeze_dropout=True)
 mq.is_trained_=True;before=mq.get_latent_representation(q);mq.is_trained_=False;mq=fit(mq,R/'query',1,split(q,np.ones(len(q),bool)),True,True);after=mq.get_latent_representation(q)
 assert np.isfinite(after).all() and np.max(abs(after-before))>1e-7
 # Check saved registry admits Parse as well as query and tiny model loader.
 mini=q[:2].copy();mini.write_h5ad(R/'loading.h5ad');ml=scvi.model.SCANVI.load(R/'query/model',adata=ad.read_h5ad(R/'loading.h5ad'),accelerator='gpu');assert ml.get_latent_representation(a[:20].copy()).shape==(20,8)
 js(R/'ENGINEERING_PASS.json',{'synthetic_only':True,'query_max_shift':float(np.max(abs(after-before))),'external_indices_exclude_query':True,'query_registry_load_and_parse_reencode':True})
 print('SYNTHETIC REFERENCE/MAPPING INTERFACE PASS',flush=True)
if __name__=='__main__':main()
