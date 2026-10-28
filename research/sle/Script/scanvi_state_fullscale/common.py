import os, sys, json, hashlib, time
from pathlib import Path
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831')
ROOT=Path(os.environ.get('STATE_RUN',str(BASE/'scanvi_state_fullscale_20261008')))
REF=BASE/'scanvi_joint_reference_allpert_20260928/models/latent_128'
SOURCE=Path('/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad')
ORIGINAL=Path('/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k/config.yaml')
TYPES=['B Naive','CD14 Mono','CD16 Mono','CD4 Memory','CD4 Naive','NK']
TRAIN={'Donor2','Donor5','Donor7','Donor8','Donor9','Donor10','Donor11','Donor12'}
TEST={'Donor3','Donor4','Donor6'}
def log(s): print(time.strftime('%F %T'),s,flush=True)
def write_json(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2));tmp.replace(path)
def digest(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def load_data():
    import pandas as pd, numpy as np
    assert (ROOT/'data/COMPLETE.json').exists(), 'Run encoding first'
    o=pd.read_csv(ROOT/'data/metadata.tsv.gz',sep='\t',index_col=0).reset_index(drop=True)
    z=np.load(ROOT/'data/latent.npy',mmap_mode='r');assert len(o)==len(z)
    return o,z
