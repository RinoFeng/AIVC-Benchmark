"""Kang raw-count reconstruction and frozen shared-encoder validation."""
import os,json,gzip,time
from pathlib import Path
import anndata as ad
import numpy as np,pandas as pd,scvi,torch
from scipy import io,sparse
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831')
REF=BASE/'scanvi_joint_reference_allpert_20260928/models/latent_128'
DATA=BASE/'scanvi_gene_space_ablation_20260924/data/balanced6000'
OUT=BASE/'scanvi_state_kang_20261008';OUT.mkdir(exist_ok=True)
K=Path('/data/zyfeng/State/results/kang_ifnb_transfer_20261008');raw=K/'raw'
scvi.settings.seed=42
ref=ad.read_h5ad(DATA/'parse_response_retention.h5ad',backed='r');genes=ref.var_names.copy();ref.file.close()
gf=pd.read_csv(raw/'GSE96583_batch2.genes.tsv.gz',sep='\t',header=None,names=['ensembl','symbol']);lookup={g:i for i,g in enumerate(genes)}
rows=np.array([i for i,g in enumerate(gf.symbol) if g in lookup]);cols=np.array([lookup[gf.symbol.iloc[i]] for i in rows]);proj=sparse.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(gf),len(genes)),dtype='float32');observed=np.asarray(proj.sum(0)).ravel()>0
meta=ad.read_h5ad(K/'prepared/primary_protein.h5ad',backed='r');o=meta.obs.copy();meta.file.close();pieces=[]
for gsm,matrix,cond in [('GSM2560248','2.1','ctrl'),('GSM2560249','2.2','stim')]:
    with gzip.open(raw/f'{gsm}_{matrix}.mtx.gz') as f:x=io.mmread(f).T.tocsr().astype('float32')
    bc=pd.read_csv(raw/f'{gsm}_barcodes.tsv.gz',header=None)[0].astype(str);cross=pd.read_csv(K/f'prepared/{cond}_barcode_crosswalk.csv').set_index('annotation_barcode');sel=o[o.stim.eq(cond)].copy();ix=bc.to_numpy()[cross.loc[sel.index,'matrix_row'].to_numpy()];assert np.array_equal(ix,cross.loc[sel.index,'source_barcode'].to_numpy())
    xx=x[cross.loc[sel.index,'matrix_row'].to_numpy()]@proj;assert (np.asarray(xx.sum(1)).ravel()>0).all();pieces.append(ad.AnnData(xx,obs=sel,var=pd.DataFrame({'observed':observed},index=genes)))
a=ad.concat(pieces,merge='same');assert a.n_obs==8977 and a.obs_names.is_unique;a=a[o.index].copy();assert np.all(a.X.data==np.floor(a.X.data));a.layers['counts']=a.X
cts=['B Naive','CD14 Mono','CD16 Mono','CD4 Memory','CD4 Naive','NK'];a.obs['scanvi_label']=pd.Categorical(a.obs.cell_type.astype(str),categories=cts+['Unknown']);a.obs['reference_batch']=pd.Categorical(['SLE']*len(a),categories=['Parse','SLE']);a.write_h5ad(OUT/'kang_counts6000.h5ad',compression='lzf');pd.DataFrame({'gene':genes,'observed':observed}).to_csv(OUT/'gene_coverage.csv',index=False)
from frozen_reference import load_reference
m=load_reference();out={}
for domain in ['SLE','Parse']:
    q=ad.AnnData(a.X.copy(),obs=a.obs.copy(),var=a.var.copy());q.obs['reference_batch']=pd.Categorical([domain]*len(q),categories=['Parse','SLE']);q.layers['counts']=q.X;z=m.get_latent_representation(adata=q,batch_size=1024).astype('float32');assert np.isfinite(z).all();out[domain]=z
np.savez_compressed(OUT/'kang_latents.npz',**out);a.obs.to_csv(OUT/'metadata.tsv.gz',sep='\t')
(OUT/'ENCODING_COMPLETE.json').write_text(json.dumps({'n_cells':len(a),'n_input_genes':len(genes),'n_observed_genes':int(observed.sum()),'primary_batch':'SLE','sensitivity_batch':'Parse','no_query_training':True,'missing_genes':'zero-filled counts; observed genes only evaluation','reference':str(REF)},indent=2));print('KANG ENCODING COMPLETE',observed.sum(),flush=True)
