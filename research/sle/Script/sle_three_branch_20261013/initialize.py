"""Freeze scopes and resource contract; never fit to disease or overwrite old runs."""
import json,shutil,hashlib
from pathlib import Path
import pandas as pd
from common import js,sha
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008')
ROOT=BASE.parent/'sle_three_branch_20261013'

def link(src,dst):
 dst.parent.mkdir(parents=True,exist_ok=True)
 if dst.is_symlink():assert dst.resolve()==src.resolve()
 elif dst.exists():raise FileExistsError(dst)
 else:dst.symlink_to(src)

def main():
 ROOT.mkdir(exist_ok=True);(ROOT/'logs').mkdir(exist_ok=True)
 prior=ROOT/'preflight.json';contract_file=ROOT/'experiment_contract.json'
 if prior.exists() and contract_file.exists():
  saved=json.loads(prior.read_text())
  paths=[ROOT/b/f'audit/{d}_metadata.tsv.gz' for b in ['unadapted','mapping','joint'] for d in ['parse','sle']]
  if saved['contract_sha256']==sha(contract_file) and all(p.exists() for p in paths) and saved['joint_model_sha256']==sha(BASE/'reference/scanvi/model/model.pt'):
   print('Reuse previously validated initialization; immutable contract/model hash matched',flush=True);return
 print('Reading Parse metadata (9.7M rows)',flush=True)
 po=pd.read_csv(BASE/'audit/parse_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False,dtype={'donor':str,'cohort':str})
 print('Reading SLE metadata (1.26M rows)',flush=True)
 so=pd.read_csv(BASE/'audit/sle_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False,dtype={'donor':str,'cohort':str})
 # reference_eligible is already globally purged of C4 identities and ambiguous IDs.
 fit=so.reference_eligible
 assert so.loc[fit,'analysis_state'].eq('Healthy').all() and not so.loc[fit,'cohort'].eq('4').any()
 assert not set(so.loc[fit,'donor']) & set(so.loc[so.cohort.eq('4'),'donor'])
 c=json.loads((BASE/'audit/contract.json').read_text());assert c['n_genes']==17517
 config={'version':1,'scope':'FORMAL_ALL_TYPES_NOT_SIX_TYPE_PILOT','genes':17517,'latent':128,'state_steps':150000,'seed':42,'reference_parse_cells':int(po.reference_eligible.sum()),'reference_healthy_cells':int(fit.sum()),'state_healthy_cells':int((fit & so.cell_type.ne('Unknown')).sum()),'healthy_auxiliary':'same-donor/cohort/type independent sets, PBS energy reconstruction; natural full-cell epoch weighting','reference_validation':'5% cells within fit strata; not donor-independent','state_selection':'Parse Donor1 only, no Flare','reference_query':'Healthy-only scArches with first encoder expression weights trainable; classifier frozen; re-encode Parse as well','prediction':'all supported Healthy; mark fit-seen vs held-out and exclude ICC_control','ranking':'C3 donor-macro Flare-Healthy; per cell type; branch-native standardized latent sensitivity, not cross-branch comparable absolute score','gene_space_ranking':'not implemented: do not present latent ranks as common-expression accuracy','qc':'same IDs across branches; source and type panels; separately fit UMAP same parameters; C4 held-out domain classification','joint_reference':'reuse frozen alltypes reference; not a same-walltime retraining ablation','free_disk_floor_GiB':80,'max_reference_RAM_GiB':200}
 path=ROOT/'experiment_contract.json'
 if path.exists():assert json.loads(path.read_text())==config
 else:js(path,config)
 for branch in ['unadapted','mapping','joint']:
  b=ROOT/branch;b.mkdir(exist_ok=True)
  for f in (BASE/'audit').iterdir():
   if f.is_file():link(f,b/'audit'/f.name)
  for sub in ['reference','encoded','qc','state','logs']:(b/sub).mkdir(exist_ok=True)
 if not (ROOT/'joint/reference/scanvi').exists():
  for f in ['scanvi','loading_reference.h5ad','training_contract.json']:link(BASE/'reference'/f,ROOT/'joint/reference'/f)
 for f in ['parse_latent.npy','sle_latent.npy']:link(BASE/'encoded'/f,ROOT/'joint/encoded'/f)
 so.assign(auxiliary_state_train=fit & so.cell_type.ne('Unknown'),comparison_C3=so.cohort.eq('3')).groupby(['cohort','analysis_state','cell_type','auxiliary_state_train'],observed=True).agg(cells=('donor','size'),donors=('donor','nunique')).to_csv(ROOT/'scope_counts.csv')
 js(ROOT/'preflight.json',{'disk_free_GiB':shutil.disk_usage(ROOT).free/2**30,'joint_model_sha256':sha(BASE/'reference/scanvi/model/model.pt'),'contract_sha256':sha(path),'status':'scope initialized; no training or prediction completed'})
 print(json.dumps(config,indent=2),flush=True)
if __name__=='__main__':main()
