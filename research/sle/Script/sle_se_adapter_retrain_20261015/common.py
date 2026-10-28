import os,json,time,hashlib,sys
from pathlib import Path
import numpy as np,pandas as pd
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/se_adapter_retrain_20261015')
BRANCH=os.environ.get('BRANCH','diagonal');assert BRANCH in ['diagonal','unadapted']
ROOT=R/BRANCH/'state'
OLD=R.parent/'multicohort_full_se_20260907'
AUDIT=R.parent/'sle_three_branch_20261013/joint/audit'
PARSE=Path('/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad')
TRAIN={'Donor2','Donor5','Donor7','Donor8','Donor9','Donor10','Donor11','Donor12'}
TEST={'Donor3','Donor4','Donor6'}
ORIGINAL=Path('/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k/config.yaml')
DIM=2058
sys.path.insert(0,'/data/zyfeng/State/Script/sle_external_validation')
def log(s):print(time.strftime('%F %T'),s,flush=True)
def js(p,v):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(v,indent=2,ensure_ascii=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)));t.replace(p)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for a in iter(lambda:f.read(4*1024**2),b''):h.update(a)
 return h.hexdigest()
def transform(x,types,adapter=None):
 a=adapter if adapter is not None else np.load(R/'adapter.npz',allow_pickle=False)
 out=np.asarray(x,dtype='float32').copy();lookup={c:i for i,c in enumerate(a['cell_types'])};types=np.asarray(types)
 for ct in np.unique(types):
  if ct not in lookup:raise ValueError('No adapter for '+ct)
  i=lookup[ct];rows=np.flatnonzero(types==ct);v=out[rows,:2048]
  out[rows,:2048]=v+.25*((a['target_mean'][i]-a['source_mean'][i])+(v-a['source_mean'][i])*(a['scale'][i]-1))
 assert np.isfinite(out).all();return out
