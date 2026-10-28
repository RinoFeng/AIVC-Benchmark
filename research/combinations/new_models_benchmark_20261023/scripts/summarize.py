"""Summarize complete runs, keeping single-to-combo and pair holdout separate."""
import argparse
import json
import subprocess
import sys
import numpy as np
import pandas as pd
from common import ROOT,RESOURCES,write_json,sha,require_contract

p=argparse.ArgumentParser();p.add_argument('--dataset',choices=['Norman','ComboSciPlex'],required=True);a=p.parse_args()
model='PerturbNet' if a.dataset=='Norman' else 'scBalFlow'
base=ROOT/'runs'/model
shared=RESOURCES/('execution_20261020' if a.dataset=='Norman' else 'benchmark_v2_20261021')/a.dataset/'shared'
c=json.loads((shared/'READY.json').read_text())
allrows=[]
for fold in c['folds']:
    run=base/fold
    assert (run/'EVAL_COMPLETE.json').exists(),f'Incomplete fold {fold}'
    df=pd.read_csv(run/'metrics.csv')
    df['fold']=fold;df['task']='single_to_combination' if fold=='singles' else 'combination_holdout'
    allrows.append(df)
df=pd.concat(allrows,ignore_index=True)
out=ROOT/'reports'/a.dataset;out.mkdir(parents=True,exist_ok=True)
df.to_csv(out/'all_conditions.csv',index=False)
measures=['delta_rmse','delta_cosine','additive_rmse','A_only_rmse','B_only_rmse','identity_rmse',
    'gain_vs_additive','interaction_model_intrinsic_rmse','zero_interaction_rmse','gain_vs_zero_interaction',
    'signed_effect_recovery_at_100','signed_effect_recovery_at_500','energy_pca_biased','deg_precision','deg_recall']
rows=[]
for task,t in df.groupby('task'):
    for scope,sub in [('all',t),('four_arms_ge20',t[t.coverage=='four_arms_ge20'])]:
        # GEM groups are technical contexts, not independent donor replicates.
        pair=sub.groupby('pair')[measures].mean()
        row=dict(model=model,task=task,scope=scope,n_pairs=len(pair),n_groups=len(sub))
        row.update(pair.mean().to_dict())
        for metric in ['gain_vs_additive','gain_vs_zero_interaction']:
            v=pair[metric].dropna().to_numpy()
            if len(v):
                rng=np.random.default_rng(42)
                boot=np.mean(rng.choice(v,(2000,len(v)),replace=True),axis=1)
                row[metric+'_pair_bootstrap_lo'],row[metric+'_pair_bootstrap_hi']=np.quantile(boot,[.025,.975])
        rows.append(row)
pd.DataFrame(rows).to_csv(out/'summary.csv',index=False)
comparator='SAMS_VAE' if a.dataset=='Norman' else 'CODEX'
historical=RESOURCES/('execution_20261020' if a.dataset=='Norman' else 'benchmark_v2_20261021')/a.dataset/'runs'/comparator
oldrows=[]
for fold in c['folds']:
    source=historical/fold
    target=ROOT/'comparators'/comparator/fold
    target.mkdir(parents=True,exist_ok=True)
    require_contract(target/'source_contract.json',dict(source=str(source),manifest_sha=sha(source/'prediction_manifest.csv')))
    manifest=pd.read_csv(source/'prediction_manifest.csv')
    for name in ['prediction_manifest.csv','PREDICT_COMPLETE.json',*manifest.file.tolist()]:
        link=target/name
        link.parent.mkdir(parents=True,exist_ok=True)
        if not link.exists():link.symlink_to(source/name)
    # Re-evaluate saved predictions, not retrain: original reports stay untouched.
    subprocess.run([sys.executable,str(ROOT/'scripts/evaluate.py'),'--dataset',a.dataset,
        '--fold',fold,'--run',str(target),'--shared',str(shared)],check=True)
    t=pd.read_csv(target/'metrics.csv');t['fold']=fold
    t['task']='single_to_combination' if fold=='singles' else 'combination_holdout'
    oldrows.append(t)
old=pd.concat(oldrows,ignore_index=True)
df['model']=model;old['model']=comparator
combined=pd.concat([df,old],ignore_index=True)
combined.to_csv(out/'all_models_conditions.csv',index=False)
eligible=combined[combined.coverage=='four_arms_ge20']
comparison=eligible.groupby(['model','task','pair'])[measures].mean().groupby(['model','task']).mean()
comparison.to_csv(out/'model_comparison.csv')
paired=df.merge(old,on=['fold','pair','context'],suffixes=('_new','_existing'),validate='one_to_one')
for key in ['delta_rmse','delta_cosine','gain_vs_additive','gain_vs_zero_interaction']:
    paired['new_minus_existing_'+key]=paired[key+'_new']-paired[key+'_existing']
paired.to_csv(out/'paired_new_minus_existing.csv',index=False)
write_json(out/'SUMMARY_COMPLETE.json',dict(model=model,dataset=a.dataset,folds=c['folds'],
    interpretation='Pair-macro summaries; pair bootstrap NOT donor population CI; one training seed; DE auxiliary.',
    comparator=comparator,comparator_source=str(historical),
    pbmc='Not modified. CellFlow/CODEX remain primary PBMC models.'))
print(pd.DataFrame(rows).to_string(index=False),flush=True)
