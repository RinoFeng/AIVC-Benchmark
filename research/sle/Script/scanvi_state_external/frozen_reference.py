"""Load the six-label checkpoint with a six-label reference, not a 3-type query."""
from pathlib import Path
import anndata as ad,numpy as np,pandas as pd,scvi
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831')
REF=BASE/'scanvi_joint_reference_allpert_20260928/models/latent_128'
DATA=BASE/'scanvi_gene_space_ablation_20260924/data/balanced6000'
def load_reference():
    src=ad.read_h5ad(DATA/'sle_query.h5ad',backed='r');cts=sorted(src.obs.cell_type.astype(str).unique());idx=np.sort([np.flatnonzero(src.obs.cell_type.astype(str).eq(c))[0] for c in cts]);a=ad.AnnData(src.X[idx],obs=src.obs.iloc[idx].copy(),var=src.var.copy());src.file.close()
    a.obs['reference_batch']=pd.Categorical(['SLE']*len(a),categories=['Parse','SLE']);a.obs['scanvi_label']=pd.Categorical(a.obs.cell_type.astype(str),categories=cts+['Unknown']);a.layers['counts']=a.X
    return scvi.model.SCANVI.load(REF/'scanvi_model',adata=a,accelerator='gpu')
