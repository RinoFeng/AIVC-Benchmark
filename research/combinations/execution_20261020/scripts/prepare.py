"""Freeze group-level combination splits before gene selection or model fitting."""
from pathlib import Path
import argparse,json,hashlib,time,shutil
import numpy as np,pandas as pd,anndata as ad,joblib
import fcntl
from scipy import sparse
from sklearn.decomposition import PCA
from scipy.spatial.distance import pdist
ROOT=Path(__file__).resolve().parents[1];R=ROOT.parent
p=argparse.ArgumentParser();p.add_argument('--dataset',choices=['Norman','ComboSciPlex'],required=True);a=p.parse_args();O=ROOT/a.dataset;S=O/'shared';S.mkdir(parents=True,exist_ok=True)
prepare_lock=(O/'prepare.lock').open('a')
fcntl.flock(prepare_lock,fcntl.LOCK_EX)
def log(s): print(time.strftime('%F %T'),s,flush=True)
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
if (S/'READY.json').exists():log('Frozen prepared data already present');raise SystemExit(0)
assert shutil.disk_usage(ROOT).free>10*2**30,'Stop: disk free below 10GiB'
source=R/'data'/a.dataset/('norman_samsvae.h5ad' if a.dataset=='Norman' else 'combosciplex.h5ad')
log('Read '+str(source));d=ad.read_h5ad(source);x=d.layers['counts'].astype('float32').tocsr();assert np.isfinite(x.data).all() and (x.data>=0).all() and np.allclose(x.data,np.round(x.data))
if a.dataset=='Norman':
 names=d.obs.perturbation_name.astype(str).to_numpy();ctx='GEM'+d.obs.gemgroup.astype(str).to_numpy()
else:
 names=(d.obs.Drug1.astype(str)+'+'+d.obs.Drug2.astype(str)).to_numpy();ctx=np.repeat('A549',len(d))
def canonical(v):
 parts=sorted(set(i for i in v.split('+') if i.lower() not in ['control','ctrl','nostimulation']))
 assert len(parts)<=2;return '+'.join(parts) if parts else 'Nostimulation'
condition=np.array([canonical(v) for v in names]);obs=pd.DataFrame({'source_row':np.arange(len(d)),'source_id':d.obs_names.astype(str),'condition':condition,'context':ctx});obs.index=['row_'+str(i) for i in range(len(d))];obs['is_control']=obs.condition.eq('Nostimulation')
allconds=set(condition);factors=sorted(v for v in allconds if v!='Nostimulation' and '+' not in v);allpairs=sorted(v for v in allconds if '+' in v);pairs=[v for v in allpairs if all(f in factors for f in v.split('+'))]
assert (len(factors),len(pairs))==((105,131) if a.dataset=='Norman' else (6,7))
base=(obs.is_control|obs.condition.isin(factors)).to_numpy();eligible=(base|obs.condition.isin(pairs)).to_numpy();rng=np.random.default_rng(42);valbase=[]
for ids in obs.loc[base].groupby(['context','condition'],sort=True).groups.values():
 ix=obs.index.get_indexer(ids);n=min(len(ix)-1,max(1,round(.05*len(ix)))) if len(ix)>1 else 0
 if n:valbase.extend(rng.choice(ix,n,False))
valbase=np.sort(valbase);basefit=base.copy();basefit[valbase]=False
assert set(obs.loc[basefit,'condition'])==set(factors+['Nostimulation'])
folds={'singles':{'test_pairs':pairs,'validation_pairs':[]}}
order=np.random.default_rng(42).permutation(pairs).tolist()
if a.dataset=='Norman':
 groups=[list(v) for v in np.array_split(order,5)]
 for i,g in enumerate(groups):folds[f'pair_fold_{i+1}']={'test_pairs':g,'validation_pairs':groups[(i+1)%5]}
else:
 for i,g in enumerate(order):folds[f'loco_{i+1}']={'test_pairs':[g],'validation_pairs':[order[(i+1)%len(order)]]}
for fold,spec in folds.items():
 te=obs.condition.isin(spec['test_pairs']).to_numpy();vc=obs.condition.isin(spec['validation_pairs']).to_numpy();va=np.zeros(len(obs),bool);va[valbase]=True;va|=vc
 tr=basefit.copy() if fold=='singles' else eligible&~te&~va
 assert not (tr&te).any() and not (tr&va).any() and not (te&va).any()
 assert not set(obs.loc[tr,'condition'])&set(spec['test_pairs']+spec['validation_pairs'])
 dest=S/fold;dest.mkdir(exist_ok=True);np.savez(dest/'indices.npz',train=np.flatnonzero(tr),validation=np.flatnonzero(va),test=np.flatnonzero(te))
 spec.update(train_cells=int(tr.sum()),validation_cells=int(va.sum()),test_cells=int(te.sum()));log(f'{fold}: {spec["train_cells"]}/{spec["validation_cells"]}/{spec["test_cells"]}')
(S/'frozen_splits.json').write_text(json.dumps(folds,indent=2));pd.DataFrame({'pair':allpairs,'complete_four_arms':[v in pairs for v in allpairs]}).to_csv(S/'pair_coverage.csv',index=False)
obs.to_csv(S/'obs.tsv',sep='\t');np.save(S/'base_fit_rows.npy',np.flatnonzero(basefit));lib=np.asarray(x.sum(1)).ravel();assert (lib>0).all()
y=(sparse.diags(10000/lib)@x).tocsr();y.data=np.log1p(y.data);u=y[basefit];v=np.asarray(u.power(2).mean(0)).ravel()-np.asarray(u.mean(0)).ravel()**2
cols=np.sort(np.argsort(v,kind='stable')[-2000:]);genes=d.var_names[cols].astype(str).tolist();assert len(set(genes))==2000
(S/'genes.txt').write_text('\n'.join(genes)+'\n');np.save(S/'gene_columns.npy',cols);np.save(S/'library_full.npy',lib);X=x[:,cols];assert (np.asarray(X.sum(1)).ravel()>0).all();sparse.save_npz(S/'counts.npz',X)
Y=y[:,cols].toarray();np.save(S/'expression.npy',Y);log('Fit PCA only on training controls/singles');pc=PCA(100,svd_solver='randomized',random_state=42).fit(Y[basefit]);joblib.dump(pc,S/'pca.joblib');Z=pc.transform(Y);ids=np.random.default_rng(42).choice(np.flatnonzero(basefit),min(1000,int(basefit.sum())),False);dd=pdist(Z[ids],'sqeuclidean');gamma=float(1/(2*np.median(dd[dd>0])))
c={'version':'combination_execution_v1','dataset':a.dataset,'seed':42,'n_cells':len(obs),'n_genes':2000,'factors':factors,'pairs':pairs,'test_pairs':{f:s['test_pairs'] for f,s in folds.items()},'folds':list(folds),'gene_hash':hashlib.sha256('\n'.join(genes).encode()).hexdigest(),'gamma':gamma,'sams_steps':30000,'codex_epochs':1000,'prediction_cells_cap':128,'selection':'2000 largest variance log1p total10000 genes using basefit only; PCA100 same basefit; no validation/test fitting','checkpoint_selection':'fixed final budget; validation reserved, not used for hyperparameter selection in this first seed','baselines':'measured A/B and control from training rows only, no test AB in predictor','source':str(source),'source_size':source.stat().st_size,'source_mtime_ns':source.stat().st_mtime_ns,'scale':'raw counts for SAMS; full-library total10000 log1p for CODEX and evaluation','drug_dose_time_verified':False if a.dataset=='ComboSciPlex' else None,'scope':'same cell background; contexts are technical GEM groups (Norman) or A549 (ComboSciPlex); no new-donor claim'}
c['input_hashes']={str(f.relative_to(S)):sha(f) for f in sorted(S.rglob('*')) if f.is_file()};(S/'READY.json').write_text(json.dumps(c,indent=2));log('READY')
