"""Response, second-factor increment and interaction; no test-derived baselines."""
import argparse
import json
import numpy as np
import pandas as pd
from common import ROOT, V2, cosine, mean_rmse, write_json
from model_utils import load_study

p=argparse.ArgumentParser()
p.add_argument('--study',required=True)
p.add_argument('--fold',required=True)
p.add_argument('--model',choices=['CODEX','CellFlow'],required=True)
p.add_argument('--seed',type=int,default=42)
p.add_argument('--audit-v2',action='store_true')
a=p.parse_args()
shared,c,small,Y,pc=load_study(a.study)
obs=small.obs
z=np.load(shared/a.fold/'indices.npz');tr=z['train'];test=z['test'];source=z['source']
root=ROOT/'runs'/a.study/a.model/f'seed_{a.seed}'/a.fold
outputs=['budget100k','selected100k'] if a.model=='CellFlow' else ['.']
destination=root
if a.audit_v2:
    assert a.study=='early'
    root=V2/'PBMC/runs'/a.model/a.fold
    outputs=['budget100k','selected500k'] if a.model=='CellFlow' else ['.']
    destination=ROOT/'audit/evaluator_v2'/a.model/a.fold
destination.mkdir(parents=True,exist_ok=True)
rows=[]

def ids_for(ids,ctx,condition):
    sub=obs.iloc[ids]
    return ids[(sub.context==ctx)&(sub.condition==condition)]

def mean(ids):
    return np.asarray(Y[ids],dtype='float64').mean(0)

for output in outputs:
    out=root/output
    assert (out/'PREDICT_COMPLETE.json').exists(), out
    manifest=pd.read_csv(out/'prediction_manifest.csv')
    assert not manifest.duplicated(['pair','context']).any()
    expected={(str(r.condition),str(r.context)) for r in obs.iloc[test].itertuples()}
    assert set(zip(manifest.pair,manifest.context))==expected
    for entry in manifest.itertuples():
        pair,ctx=entry.pair,entry.context
        A='IFNb';B=next(v for v in pair.split('+') if v!=A)
        sub=obs[obs.context==ctx];meta=sub.iloc[0]
        truth_ids=np.flatnonzero(obs.context==ctx) if c['heldout'] else tr
        cc=ids_for(source,ctx,'Nostimulation');aa=ids_for(truth_ids,ctx,A);bb=ids_for(truth_ids,ctx,B)
        ab=ids_for(test,ctx,pair)
        n=[len(v) for v in [cc,aa,bb,ab]]
        if min(n)==0:
            rows.append(dict(study=a.study,heldout=c['heldout'],model=a.model,seed=a.seed,fold=a.fold,
                        task='singles' if a.fold=='singles' else 'LOCO',checkpoint=output,
                        representation='missing_arm',pair=pair,context=ctx,donor=meta.donor,day=meta.day,
                        cell_type=meta.cell_type,n_control=n[0],n_A=n[1],n_B=n[2],n_AB=n[3],main=False,
                        coverage='missing_real_arm; no invented interaction or baseline'))
            continue
        ctrl,ma,mb,mab=map(mean,[cc,aa,bb,ab])
        delta=mab-ctrl;inc=mab-ma;interaction=mab-ma-mb+ctrl
        baseline_donors=[];da=[];db=[];baseline_min=[]
        for donor in sorted(obs.iloc[tr].donor.unique()):
            if not c['heldout'] and donor!=meta.donor:continue
            tt=tr[(obs.iloc[tr].donor==donor)&(obs.iloc[tr].day.astype(str)==str(meta.day))&(obs.iloc[tr].cell_type==meta.cell_type)]
            g=obs.iloc[tt]
            arms=[tt[g.condition==v] for v in ['Nostimulation',A,B]]
            if min(map(len,arms))==0:continue
            pbs=mean(arms[0]);da.append(mean(arms[1])-pbs);db.append(mean(arms[2])-pbs)
            baseline_donors.append(str(donor));baseline_min.append(min(map(len,arms)))
        assert not c['heldout'] or c['heldout'] not in baseline_donors
        baseline_supported=bool(baseline_donors)
        da=np.mean(da,0) if baseline_supported else np.full(c['n_genes'],np.nan)
        db=np.mean(db,0) if baseline_supported else np.full(c['n_genes'],np.nan)
        with np.load(out/entry.file) as pred:
            ii=pred['control_rows'];assert set(ii)<=set(cc)
            variants=['conditional_mean','sampled'] if a.model=='CODEX' else ['transport']
            for variant in variants:
                suffix='__conditional_mean' if variant=='conditional_mean' else ''
                arrays=[pred[v+suffix] for v in [A,B,pair]]
                assert all(v.shape==(len(ii),c['n_genes']) and np.isfinite(v).all() for v in arrays)
                pa,pb,pab=[v.astype('float64').mean(0) for v in arrays]
                pinc=pab-pa;pinter=pab-pa-pb+mean(ii)
                rec=dict(study=a.study,heldout=c['heldout'],model=a.model,seed=a.seed,fold=a.fold,
                         task='singles' if a.fold=='singles' else 'LOCO',checkpoint=output,representation=variant,
                         pair=pair,context=ctx,donor=meta.donor,day=meta.day,cell_type=meta.cell_type,
                         n_control=n[0],n_A=n[1],n_B=n[2],n_AB=n[3],n_prediction=len(ii),
                         baseline_donors=';'.join(baseline_donors),baseline_min_cells=min(baseline_min,default=0),
                         baseline_supported=baseline_supported,
                         coverage='complete_arms' if baseline_supported else 'missing_training_baseline_arms',
                         main=min(n)>=20 and min(baseline_min,default=0)>=20,
                         response_rmse=mean_rmse(pab,mab),response_cosine=cosine(pab-ctrl,delta),
                         additive_rmse=mean_rmse(da+db,delta),IFNb_only_rmse=mean_rmse(da,delta),
                         B_only_rmse=mean_rmse(db,delta),identity_rmse=mean_rmse(np.zeros_like(delta),delta),
                         increment_rmse=mean_rmse(pinc,inc),increment_cosine=cosine(pinc,inc),
                         zero_increment_rmse=mean_rmse(np.zeros_like(inc),inc),
                         transferred_B_increment_rmse=mean_rmse(db,inc),
                         interaction_rmse=mean_rmse(pinter,interaction),interaction_cosine=cosine(pinter,interaction),
                         zero_interaction_rmse=mean_rmse(np.zeros_like(interaction),interaction),
                         predicted_increment_norm=float(np.linalg.norm(pinc)),true_increment_norm=float(np.linalg.norm(inc)),
                         negative_fraction=float(np.mean(arrays[-1]<0)),
                         gene_hash=c['gene_hash'],baseline_provenance=c['baseline'])
                rec.update(response_gain_vs_IFNb=rec['IFNb_only_rmse']-rec['response_rmse'],
                           response_gain_vs_additive=rec['additive_rmse']-rec['response_rmse'],
                           increment_gain=rec['zero_increment_rmse']-rec['increment_rmse'],
                           interaction_gain=rec['zero_interaction_rmse']-rec['interaction_rmse'])
                rows.append(rec)
frame=pd.DataFrame(rows)
assert len(frame)>0
frame.to_csv(destination/'metrics.csv',index=False)
write_json(destination/'EVALUATION_COMPLETE.json',dict(rows=len(frame),main_rows=int(frame.main.sum()),
           primary='conditional_mean' if a.model=='CODEX' else 'transport',
           baseline=c['baseline'],features=c['feature_fit'],
           low_cell_rows_retained=True,DE_not_recomputed=True))
print(f'EVALUATED {a.study}/{a.model}/{a.seed}/{a.fold}: {len(frame)} rows',flush=True)
