"""Verify prepared-file checksums and condition-level exclusion before launch."""
import json
import numpy as np
import pandas as pd
from common import ROOT,RESOURCES,sha,write_json,log

records=[]
for dataset,version in [('Norman','execution_20261020'),('ComboSciPlex','benchmark_v2_20261021')]:
    s=RESOURCES/version/dataset/'shared'
    c=json.loads((s/'READY.json').read_text())
    for name,expected in c['input_hashes'].items():
        assert sha(s/name)==expected, f'Changed frozen input: {dataset}/{name}'
    obs=pd.read_csv(s/'obs.tsv',sep='\t',index_col=0)
    for fold in c['folds']:
        z=np.load(s/fold/'indices.npz');tr,va,te=(z[k] for k in ['train','validation','test'])
        assert not(set(tr)&set(va) or set(tr)&set(te) or set(va)&set(te))
        tc=set(obs.iloc[te].condition)
        assert all('+' in x for x in tc)
        assert not tc & (set(obs.iloc[tr].condition)|set(obs.iloc[va].condition))
        if fold=='singles':assert not any('+' in x for x in obs.iloc[tr].condition)
        for pair in tc:
            assert set(pair.split('+'))<=set(obs.iloc[tr].condition)
        records.append(dict(dataset=dataset,fold=fold,train=len(tr),validation=len(va),test=len(te),test_pairs=len(tc)))
    log(f'{dataset}: input hashes and combination exclusion passed')
pd.DataFrame(records).to_csv(ROOT/'audit/frozen_split_counts.csv',index=False)
write_json(ROOT/'audit/FROZEN_INPUTS_VERIFIED.json',dict(status='pass',folds=records))
