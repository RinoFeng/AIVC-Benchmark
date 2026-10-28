"""Fail closed on leakage, unsupported query contexts, or modified frozen inputs."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from common import ROOT,V2,sha,write_json
from model_utils import load_study
records=[];baseline_records=[]
for study in ['early','known_type_day','donor_H1','donor_H2','donor_H3']:
    shared,c,small,Y,pc=load_study(study);obs=small.obs
    for path,digest in c['input_hashes'].items():
        f=Path(path) if Path(path).is_absolute() else shared/path
        assert sha(f)==digest,f
    if c['heldout']:
        fit=np.load(shared/'feature_fit_rows.npy')
        assert not obs.iloc[fit].donor.eq(c['heldout']).any()
        np.testing.assert_allclose(pc.mean,np.asarray(Y[fit]).mean(0),rtol=2e-4,atol=1e-5)
    for fold in c['folds']:
        z=np.load(shared/fold/'indices.npz');tr=z['train'];va=z['validation'];te=z['test'];src=z['source']
        assert not set(tr)&set(va) and not set(tr)&set(te) and not set(va)&set(te)
        assert not obs.iloc[tr].condition.isin(c['test_pairs'][fold]).any()
        assert obs.iloc[src].is_control.all()
        if c['heldout']:
            assert not obs.iloc[np.r_[tr,va]].donor.eq(c['heldout']).any()
            assert obs.iloc[np.r_[te,src]].donor.eq(c['heldout']).all()
        for kind in ['validation_groups.json','cellflow_validation_groups.json']:
            for g in json.loads((shared/fold/kind).read_text()):
                assert set(g['control_rows'])|set(g['target_rows'])<=set(va)
        contexts=obs.iloc[te].context.unique()
        assert set(contexts)<=set(obs.iloc[src].context)
        assert set(contexts)<=set(small.uns['context_reps'])
        # A label has no trainable donor-specific dimension in leave-donor-out runs.
        if c['heldout']:
            for ctx in contexts:
                vec=small.uns['context_reps'][ctx]
                assert any(np.array_equal(vec,small.uns['context_reps'][str(t)]) for t in obs.iloc[tr].context.unique())
        for (ctx,pair),group in obs.iloc[te].groupby(['context','condition'],observed=True):
            m=group.iloc[0];B=next(v for v in pair.split('+') if v!='IFNb')
            train=obs.iloc[tr];train=train[(train.day==m.day)&(train.cell_type==m.cell_type)]
            if not c['heldout']:train=train[train.donor==m.donor]
            donors=[str(d) for d,g in train.groupby('donor',observed=True) if {'Nostimulation','IFNb',B}<=set(g.condition)]
            assert not c['heldout'] or c['heldout'] not in donors
            baseline_records.append(dict(study=study,fold=fold,context=ctx,pair=pair,train_donors=';'.join(donors),
                                         supported=bool(donors),unsupported_action='retain prediction, NaN baseline, exclude paired main'))
        records.append(dict(study=study,fold=fold,train=len(tr),validation=len(va),test=len(te),query_control=len(src)))
pd.DataFrame(records).to_csv(ROOT/'audit/contracts.csv',index=False)
pd.DataFrame(baseline_records).to_csv(ROOT/'audit/baseline_support.csv',index=False)
write_json(ROOT/'audit/CONTRACT_AUDIT_PASS.json',dict(folds=len(records),hashes_verified=True,no_heldout_fit=True,query_contexts_supported=True))
print('PASS: all frozen input hashes, partitions, training-only features and query representations',flush=True)
