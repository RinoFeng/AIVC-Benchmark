#!/usr/bin/env python3
"""Validate per-cell combinatorial split manifests, without reading expression data."""
import argparse,csv,json,sys,tempfile
from collections import defaultdict
from pathlib import Path
REQUIRED={'dataset_id','obs_id','source_experiment','context','components','dose_map','time','split'}
def check(rows,mode='combo',heldout_components=(),heldout_context=None):
    errors=[];ids=set();roles=defaultdict(set);seen=defaultdict(set);tests=[];n=0
    if mode=='component' and not heldout_components:errors.append('component mode requires heldout components')
    if mode=='context_combo' and not heldout_context:errors.append('context_combo mode requires heldout context')
    for n,r in enumerate(rows,1):
        if REQUIRED-set(r):errors.append(f'row {n}: missing columns');continue
        if any(not r[k].strip() for k in REQUIRED):errors.append(f'row {n}: empty required field');continue
        role=r['split'];ds=r['dataset_id'];key=(ds,r['obs_id'])
        if role not in {'train','val','test'}:errors.append(f'row {n}: unknown split');continue
        if key in ids:errors.append(f'row {n}: duplicate cell id {key}')
        ids.add(key)
        try:
            c=json.loads(r['components']);dose=json.loads(r['dose_map'])
            if not isinstance(c,list) or any(not isinstance(x,str) or not x.strip() for x in c) or len(c)!=len(set(c)):raise ValueError('components must be unique nonempty strings')
            if not isinstance(dose,dict) or set(dose)!=set(c):raise ValueError('dose keys must match components (use presence_only if no dose known)')
            if any(v is None or v=='' for v in dose.values()):raise ValueError('missing dose value')
            c=tuple(sorted(c))
        except (ValueError,TypeError) as e:errors.append(f'row {n}: {e}');continue
        if len(c)>=2:roles[(ds,c)].add(role)
        if mode=="component" and role in {"train","val"} and set(c)&set(heldout_components):errors.append(f"row {n}: heldout component in training/validation")
        if role=='train':
            seen[ds].update(c)
            if mode=='singles_only' and len(c)>1:errors.append(f'row {n}: combination in singles-only training')
            if mode=='context_combo' and r['context']==heldout_context and c:errors.append(f'row {n}: target-context treated cell in training')
        if role=='test' and len(c)>=2:tests.append((ds,c))
    for key,rs in roles.items():
        if len(rs)>1:errors.append(f'combination crosses splits: {key}: {sorted(rs)}')
    if n==0:errors.append('empty manifest')
    if not tests:errors.append('no test combination')
    levels=[{'dataset_id':d,'components':list(c),'n_components_seen_anywhere_in_train':len(set(c)&seen[d]),'n_components':len(c)} for d,c in sorted(set(tests))]
    return {'passed':not errors,'mode':mode,'n_rows':n,'errors':errors,'test_component_exposure':levels,'limitations':['Checks metadata only; no assurance about encoder/PCA/graph pretraining leakage','Does not certify true experimental replication, dose semantics, four-arm coverage, or cross-database deduplication','context_combo permits target control in training: this is explicitly transductive-control, not fully inductive','Validation exposure is reported via split conflicts; for component-holdout, use separate validation-component sets and freeze test components before tuning']}
def row(i,c,s,ctx='D1'):
    return dict(dataset_id='toy',obs_id=str(i),source_experiment='toy_only',context=ctx,components=json.dumps(c),dose_map=json.dumps({x:'presence_only' for x in c}),time='24h',split=s)
def selftest():
    base=[row(0,[],'train'),row(1,['A'],'train'),row(2,['B'],'train'),row(3,['A','B'],'test')]
    assert check(base)['passed']
    assert not check(base+[row(4,['B','A'],'train')])['passed']
    assert not check(base+[base[1]])['passed']
    assert not check(base+[row(4,['A','C'],'train')],mode='singles_only')['passed']
    assert not check(base,mode='component',heldout_components=['A'])['passed']
    assert not check([row(1,["B"],"train"),row(2,["A"],"val"),row(3,["A","B"],"test")],mode="component",heldout_components=["A"])["passed"]
    assert not check(base,mode='context_combo',heldout_context='D1')['passed']
    assert not check([])['passed']
    assert check(base)['test_component_exposure'][0]['n_components_seen_anywhere_in_train']==2
    print('PASS: 9 contract assertions; synthetic metadata only')
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path);p.add_argument('--output',type=Path);p.add_argument('--mode',choices=['combo','singles_only','component','context_combo'],default='combo');p.add_argument('--heldout-components',nargs='*',default=[]);p.add_argument('--heldout-context');p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test:selftest();return
    if not a.input:p.error('--input is required')
    with a.input.open(newline='') as f:result=check(csv.DictReader(f),a.mode,a.heldout_components,a.heldout_context)
    text=json.dumps(result,indent=2,ensure_ascii=False);print(text)
    if a.output:a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(text+'\n')
    if not result['passed']:sys.exit(1)
if __name__=='__main__':main()
