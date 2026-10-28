import json
import numpy as np
import pandas as pd
from common import ROOT

class FrozenPCA:
    def __init__(self,path):
        p=np.load(path);self.components=p['components'];self.mean=p['mean']
    def inverse_transform(self,z):return np.asarray(z)@self.components+self.mean
    def transform(self,x):return np.asarray(x)@self.components.T-self.mean@self.components.T

def load_study(study):
    import anndata as ad
    shared=ROOT/'studies'/study;c=json.loads((shared/'READY.json').read_text())
    small=ad.read_h5ad(c['pca_data']);obs=small.obs
    if study!='early':
        base=np.load(shared/'singles/indices.npz')['train']
        keys=obs.cell_type.astype(str)+'|'+obs.day.astype(str)
        vocab=sorted(keys.iloc[base].unique())
        reps={}
        for ctx,g in obs.groupby('context',observed=True):
            key=keys.loc[g.index[0]]
            if key in vocab:reps[str(ctx)]=np.eye(len(vocab),dtype='float32')[vocab.index(key)]
        small.uns['context_reps']=reps
    return shared,c,small,np.load(c['expression'],mmap_mode='r'),FrozenPCA(c['pca_arrays'])

def build(a,seed):
    import optax
    from cellflow.model import CellFlow
    from cellflow.utils import match_linear
    cf=CellFlow(a,solver='otfm')
    cf.prepare_data(sample_rep='X',control_key='is_control',perturbation_covariates={'cytokine_treatment':('factor1','factor2')},perturbation_covariate_reps={'cytokine_treatment':'factor_reps'},sample_covariates=['context'],sample_covariate_reps={'context':'context_reps'},split_covariates=['context'],max_combination_length=2,null_value=0.)
    cf.prepare_model(condition_mode='deterministic',pooling='attention_token',layers_before_pool={'cytokine_treatment':{'layer_type':'mlp','dims':[1024,1024],'dropout_rate':.5},'context':{'layer_type':'mlp','dims':[256,256],'dropout_rate':0.}},layers_after_pool={'layer_type':'mlp','dims':[1024,1024],'dropout_rate':0.},condition_embedding_dim=256,cond_output_dropout=.9,time_freqs=1024,time_encoder_dims=[1024]*3,hidden_dims=[2048]*3,decoder_dims=[4096]*3,probability_path={'constant_noise':.5},match_fn=lambda x,y:match_linear(x,y,epsilon=.5,tau_a=1.,tau_b=1.),optimizer=optax.MultiSteps(optax.adam(5e-5),20),seed=seed)
    return cf
