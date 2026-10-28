"""Formal all-type experiment contract. No cell downsampling in data preparation."""
import os,json,hashlib,time,sys
from pathlib import Path
ROOT=Path(os.environ.get('ALLTYPE_ROOT','/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013/unadapted'))
PARSE=Path('/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad')
SLE=Path('/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad')
TRAIN={'Donor2','Donor5','Donor7','Donor8','Donor9','Donor10','Donor11','Donor12'}
TEST={'Donor3','Donor4','Donor6'}
ORIGINAL=Path('/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k/config.yaml')
def log(s):print(time.strftime('%F %T'),s,flush=True)
def json_default(value):
 import numpy as np
 if isinstance(value,np.generic):return value.item()
 if isinstance(value,np.ndarray):return value.tolist()
 if isinstance(value,Path):return str(value)
 raise TypeError(f'Unsupported JSON value: {type(value).__name__}')
def js(path,value):
 path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,ensure_ascii=False,indent=2,default=json_default));tmp.replace(path)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def contract():return json.loads((ROOT/'audit/contract.json').read_text())
def metadata(domain):
 import pandas as pd
 return pd.read_csv(ROOT/f'audit/{domain}_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False,dtype={'donor':str,'cohort':str})
def mapping(broad,fine):
 """Use compatible broad AND fine annotations; retain all ambiguous cells as Unknown."""
 fine_rules={
 'B_naive':('B cell','B Naive'),'B_mem':('B cell','B Intermediate/Memory'),
 'T4_naive':('CD4-positive, alpha-beta T cell','CD4 Naive'),
 'T4_em':('CD4-positive, alpha-beta T cell','CD4 Memory'),
 'T4_reg':('CD4-positive, alpha-beta T cell','Treg'),
 'T8_naive':('CD8-positive, alpha-beta T cell','CD8 Naive'),
 'T_mait':('CD8-positive, alpha-beta T cell','MAIT'),
 'NK_dim':('natural killer cell','NK'),'NK_bright':('natural killer cell','NK CD56bright')}
 broad_rules={'classical monocyte':'CD14 Mono','non-classical monocyte':'CD16 Mono','conventional dendritic cell':'cDC','plasmacytoid dendritic cell':'pDC','plasmablast':'Plasmablast'}
 if broad in broad_rules and fine in ('NA','B_plasma','na',''):
  return broad_rules[broad],'broad_compatible',broad_rules[broad]
 if fine in fine_rules and broad==fine_rules[fine][0]:return fine_rules[fine][1],'fine_broad_compatible',fine_rules[fine][1]
 if broad=='progenitor cell' and fine in ('Progen','NA'):return 'Unknown','provisional_HSPC','HSPC'
 if broad=='CD8-positive, alpha-beta T cell' and fine in ('CytoT_GZMH+','CytoT_GZMK+'):return 'Unknown','provisional_CD8_Memory','CD8 Memory'
 if fine in ('NA','na',''):return 'Unknown','insufficient_subtype',''
 return 'Unknown','ambiguous_or_conflicting_annotations',''
