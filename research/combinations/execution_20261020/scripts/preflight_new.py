from pathlib import Path
import sys,json,hashlib,numpy as np,pandas as pd
from scipy import sparse
O=Path(__file__).resolve().parents[1]/sys.argv[1];S=O/'shared';c=json.loads((S/'READY.json').read_text());obs=pd.read_csv(S/'obs.tsv',sep='\t',index_col=0)
for name,h0 in c['input_hashes'].items():
 h=hashlib.sha256()
 with (S/name).open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 assert h.hexdigest()==h0,name
base=np.load(S/'base_fit_rows.npy');assert not obs.iloc[base].condition.str.contains('+',regex=False).any()
for fold in c['folds']:
 z=np.load(S/fold/'indices.npz');tr,va,te=z['train'],z['validation'],z['test'];assert not np.intersect1d(tr,te).size and not np.intersect1d(tr,va).size and not np.intersect1d(va,te).size
 assert not obs.iloc[tr].condition.isin(c['test_pairs'][fold]).any();assert obs.iloc[te].condition.isin(c['test_pairs'][fold]).all()
 for pair in c['test_pairs'][fold]:assert set(pair.split('+')).issubset(set(obs.iloc[tr].condition))
outer=[p for f in c['folds'] if f!='singles' for p in c['test_pairs'][f]];assert len(outer)==len(set(outer))==len(c['pairs'])
X=sparse.load_npz(S/'counts.npz');Y=np.load(S/'expression.npy',mmap_mode='r');lib=np.load(S/'library_full.npy');ids=np.random.default_rng(42).choice(len(obs),50,False)
np.testing.assert_allclose(Y[ids],np.log1p(X[ids].toarray()*10000/lib[ids,None]),atol=2e-6,rtol=2e-6)
assert (X.data>=0).all() and np.isfinite(X.data).all() and np.allclose(X.data,np.round(X.data))
(O/'PREFLIGHT_PASS.json').write_text(json.dumps({'input_hashes':True,'no_test_validation_leakage':True,'both_components_seen':True,'counts_scale':True,'outer_test_coverage':len(outer),'contract_hash':hashlib.sha256((S/'READY.json').read_bytes()).hexdigest()},indent=2));print('PREFLIGHT PASS',sys.argv[1],flush=True)
