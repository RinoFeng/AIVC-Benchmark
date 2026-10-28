"""Validate a branch's real artifacts, independently of shared plotting completion."""
import json,os
from pathlib import Path
import numpy as np
from common import js,sha
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013')
BASE=R.parent/'scanvi_state_alltypes_20261008'
def validate(branch):
 if branch not in ('unadapted','mapping','joint'):raise ValueError(branch)
 b=R/branch;model=b/'reference/scanvi/model/model.pt';assert (b/'reference/scanvi/COMPLETE.json').exists()
 h=sha(model);source=BASE if branch=='joint' else b
 if branch=='joint':
  qc=json.loads((BASE/'qc/ENGINEERING_PASS.json').read_text());assert qc['reference_hash']==h and qc['metadata_splits_checked']
 else:
  assert (R/'comparison/COMPLETE.json').exists(),'Wait for joint three-branch QC'
  qc=json.loads((b/'qc/ENGINEERING_PASS.json').read_text());assert qc['reference_hash']==h
 result={'reference':h,'protocol':sha(R/'experiment_contract.json'),'branch':branch,'scientific_gate_pass':False,'basis':'existing joint QC plus new input validation' if branch=='joint' else 'new matched QC plus input validation'}
 for domain in ('parse','sle'):
  marker=json.loads((source/f'encoded/{domain}_COMPLETE.json').read_text());assert marker.get('reference_hash')==h
  x=np.load(b/f'encoded/{domain}_latent.npy',mmap_mode='r');assert x.dtype==np.float32 and x.ndim==2 and x.shape[1]==128
  assert len(x)==marker.get('n_cells',marker.get('cells'))
  for start in range(0,len(x),65536):assert np.isfinite(x[start:start+65536]).all(),f'{domain} nonfinite latent'
  assert (b/f'audit/{domain}_metadata.tsv.gz').resolve()==(BASE/f'audit/{domain}_metadata.tsv.gz').resolve()
  result[domain+'_shape']=list(x.shape)
 js(b/'state/INPUT_READY.json',result);print(json.dumps(result),flush=True)
if __name__=='__main__':validate(os.environ['BRANCH'])
