"""Freeze early-budget/multiseed and leave-donor-out contracts before formal training."""
import argparse
import json
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA
from common import ROOT,V2,RESOURCES,log,seed_for,sha,write_json

p=argparse.ArgumentParser();p.add_argument('--study',required=True,choices=['early','known_type_day','donor_H1','donor_H2','donor_H3']);a=p.parse_args()
out=ROOT/'studies'/a.study;out.mkdir(parents=True,exist_ok=True)
if (out/'READY.json').exists():log('Already frozen');raise SystemExit(0)
old=V2/'PBMC/shared';c0=json.loads((old/'READY.json').read_text());obs=pd.read_csv(old/'obs.tsv',sep='\t',index_col=0)
held=a.study.removeprefix('donor_') if a.study.startswith('donor_') else None
c=dict(study=a.study,heldout=held,folds=c0['folds'],pairs=c0['pairs'],factors=c0['factors'],n_genes=2000,
       seeds=[42,123,2026] if a.study=='early' else [42],cellflow_steps=[10000,20000,30000,50000,75000,100000],
       validation='same frozen independent cells; mean-condition mean-context RMSE; no target-donor treated cells in validation',
       codex_max_epochs=1000,codex_validation_every_epochs=25,codex_patience_checks=8,codex_min_epochs=100,
       prediction_cells_cap=500,context_encoding='donor_day_type onehot' if a.study=='early' else 'type_day onehot (no donor identity)',
       model_mean_primary='CODEX conditional means for response and interaction; Gaussian draws separately retained, not pooled into mean-capability scores',
       caveat='Exploratory follow-up after historical test inspection; no confirmatory p-value claim',parent_sha256=sha(old/'READY.json'))
test_pairs={}
for fold in c['folds']:
    z=np.load(old/fold/'indices.npz');tr=z['train'];va=z['validation'];te=z['test']
    if held:
        tr=tr[obs.iloc[tr].donor!=held];va=va[obs.iloc[va].donor!=held];te=te[obs.iloc[te].donor==held]
        source=np.flatnonzero((obs.donor==held)&obs.is_control)
    else:source=tr[obs.iloc[tr].is_control]
    assert not set(tr)&set(va) and not set(tr)&set(te) and not set(va)&set(te)
    if held:assert not obs.iloc[np.r_[tr,va]].donor.eq(held).any()
    d=out/fold;d.mkdir(exist_ok=True)
    np.savez(d/'indices.npz',train=tr,validation=va,test=te,source=source)
    test_pairs[fold]=c0['test_pairs'][fold]
    groups=json.loads((old/fold/'validation_groups.json').read_text())
    groups=[g for g in groups if set(g['control_rows'])<=set(va) and set(g['target_rows'])<=set(va)]
    assert groups
    write_json(d/'validation_groups.json',groups)
    if held:
        queues={v:sorted([g for g in groups if g['condition']==v],key=lambda g:seed_for(g['context'],v)) for v in sorted({g['condition'] for g in groups})}
        chosen=[]
        while len(chosen)<min(36,len(groups)):
            for queue in queues.values():
                if queue and len(chosen)<36:chosen.append(queue.pop(0))
    else:chosen=json.loads((old/fold/'cellflow_validation_groups.json').read_text())
    write_json(d/'cellflow_validation_groups.json',chosen)
    log(f'{a.study}/{fold} train={len(tr)} val={len(va)} test={len(te)} source_control={len(source)}')
c['test_pairs']=test_pairs
if held:
    base=np.load(out/'singles/indices.npz')['train']
    assert not obs.iloc[base].donor.eq(held).any()
    raw=ad.read_h5ad(RESOURCES.parent/'cytokine_combinations_20261008/raw/Integrated_raw.h5ad')
    X=raw.X.astype('float32').tocsr();lib=np.asarray(X.sum(1)).ravel();assert (lib>0).all()
    norm=(sparse.diags(10000/lib)@X).tocsr();norm.data=np.log1p(norm.data)
    fit=norm[base];var=np.asarray(fit.power(2).mean(0)).ravel()-np.asarray(fit.mean(0)).ravel()**2
    cols=np.sort(np.argsort(var,kind='stable')[-2000:]);Y=norm[:,cols].toarray()
    np.save(out/'expression.npy',Y);np.save(out/'feature_fit_rows.npy',base);np.save(out/'gene_columns.npy',cols)
    genes=raw.var_names[cols].astype(str).tolist();(out/'genes.txt').write_text('\n'.join(genes)+'\n')
    log(f'Fit training-only PCA, no {held} cells')
    pc=PCA(100,svd_solver='randomized',random_state=42).fit(Y[base]);Z=pc.transform(Y).astype('float32')
    np.savez_compressed(out/'pca_arrays.npz',components=pc.components_,mean=pc.mean_,explained_variance=pc.explained_variance_,explained_variance_ratio=pc.explained_variance_ratio_)
    co=obs.copy();co['factor1']=co.condition.map(lambda v:sorted(v.split('+'))[0] if v!='Nostimulation' else 'NONE')
    co['factor2']=co.condition.map(lambda v:sorted(v.split('+'))[1] if '+' in v else 'NONE')
    small=ad.AnnData(Z,obs=co);small.uns['factor_reps']={f:np.eye(6,dtype='float32')[i] for i,f in enumerate(c['factors'])};small.uns['factor_reps']['NONE']=np.zeros(6,dtype='float32')
    small.write_h5ad(out/'pca_data.h5ad')
    c.update(expression=str(out/'expression.npy'),pca_arrays=str(out/'pca_arrays.npz'),pca_data=str(out/'pca_data.h5ad'),genes=str(out/'genes.txt'),
        gene_hash=sha(out/'genes.txt'),feature_fit='non-heldout donors TRAIN PBS+singles only; different fold gene spaces; report within-fold paired gains')
else:
    c.update(expression=str(old/'expression.npy'),pca_arrays=str(V2/'audit/pca_portable_arrays.npz'),pca_data=str(old/'pca_data.h5ad'),genes=str(old/'genes.txt'),gene_hash=c0['gene_hash'],feature_fit='unchanged v2 training-only features')
c['baseline']='same-context TRAIN singles' if not held else 'equal TRAIN-donor single-factor deltas at matched day/type, added to query PBS; heldout singles are evaluation truth only'
c['target_control']='heldout donor PBS allowed at inference only, no fitting/gradient updates' if held else 'TRAIN PBS inference source'
c['input_hashes']={str(f.relative_to(out)):sha(f) for f in out.rglob('*') if f.is_file() and f.name!='READY.json'}
for key in ['expression','pca_arrays','pca_data','genes']:c['input_hashes'][c[key]]=sha(c[key])
write_json(out/'READY.json',c);log('READY')
