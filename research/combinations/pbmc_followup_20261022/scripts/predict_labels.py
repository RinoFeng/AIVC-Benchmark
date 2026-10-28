"""Fresh single-to-combination predictions on IDENTICAL control rows for every label."""
import argparse
import hashlib
import json
import sys
import numpy as np
import pandas as pd
from common import ROOT, RESOURCES, V2, log, seed_for, sha, write_json

p=argparse.ArgumentParser();p.add_argument('--model',choices=['CODEX','CellFlow'],required=True);a=p.parse_args()
s=V2/'PBMC/shared';c=json.loads((s/'READY.json').read_text());obs=pd.read_csv(s/'obs.tsv',sep='\t',index_col=0)
Y=np.load(s/'expression.npy',mmap_mode='r');tr=np.load(s/'singles/indices.npz')['train']
out=ROOT/'steps123'/'controlled_labels'/a.model;out.mkdir(parents=True,exist_ok=True)
if (out/'COMPLETE.json').exists(): raise SystemExit(0)
conditions=['IFNb','IL-6','TNFa','IFNg',*c['pairs']]
if a.model=='CellFlow':
    import anndata as ad, cloudpickle, jax, joblib
    sys.path.insert(0,str(RESOURCES.parent/'cytokine_combinations_20261008/scripts'))
    checkpoint=V2/'PBMC/runs/CellFlow/singles/best.pkl'
    with checkpoint.open('rb') as f: model=cloudpickle.load(f)['model']
    small=ad.read_h5ad(s/'pca_data.h5ad');pc=joblib.load(s/'pca.joblib')
    def predict(ids,condition,swap=False):
        fs=sorted(condition.split('+'))
        if swap: fs=fs[::-1]
        cov=pd.DataFrame([dict(context=obs.iloc[ids[0]].context,factor1=fs[0],factor2=fs[1] if len(fs)>1 else 'NONE',is_control=False,condition_id=condition)])
        z=model.predict(small[ids].copy(),cov,condition_id_key='condition_id',rng=jax.random.PRNGKey(42))[condition]
        return pc.inverse_transform(np.asarray(z,dtype='float32')).astype('float32')
else:
    import torch
    sys.path.insert(0,str(RESOURCES/'deployment_20261019/scripts'))
    from check_codex_fix import SafeCODEX
    torch.set_num_threads(8);assert torch.cuda.is_available()
    model=SafeCODEX(2000,[1024,512,256],num_treatments=6,dropout=.2).cuda()
    checkpoint=V2/'PBMC/runs/CODEX/singles/best.pt'
    model.load_state_dict(torch.load(checkpoint,map_location='cpu',weights_only=False)['model']);model.eval()
    def predict(ids,condition,swap=False):
        d=np.asarray([float(f in condition.split('+')) for f in c['factors']],dtype='float32')*np.arange(1,7,dtype='float32')
        with torch.no_grad():
            z=model(torch.tensor(np.array(Y[ids]),device='cuda'),torch.tensor(np.repeat(d[None],len(ids),axis=0),device='cuda'))
        return z[:,:2000].cpu().numpy()
records=[];swap_errors=[]
for ctx in sorted(obs.iloc[tr].loc[obs.iloc[tr].is_control,'context'].unique()):
    ids=tr[(obs.iloc[tr].context==ctx)&obs.iloc[tr].is_control]
    ids=np.sort(np.random.default_rng(seed_for('controlled_labels42',ctx)).choice(ids,min(128,len(ids)),False))
    file=out/(hashlib.sha256(ctx.encode()).hexdigest()[:16]+'.npz')
    if not file.exists():
        values={k:predict(ids,k) for k in conditions}
        assert all(v.shape==(len(ids),2000) and np.isfinite(v).all() for v in values.values())
        if len(ids)>=20:
            swapped=predict(ids,c['pairs'][0],swap=True)
            err=float(np.abs(swapped-values[c['pairs'][0]]).max());swap_errors.append(err)
            assert np.allclose(swapped,values[c['pairs'][0]],rtol=1e-4,atol=1e-4),err
        np.savez_compressed(file,control_rows=ids,**values)
    records.append(dict(context=ctx,file=file.name,n_control=len(ids)))
    log(f'LABELS {a.model} {ctx} n={len(ids)}')
pd.DataFrame(records).to_csv(out/'manifest.csv',index=False)
write_json(out/'COMPLETE.json',dict(model=a.model,n_contexts=len(records),checkpoint=str(checkpoint),checkpoint_sha256=sha(checkpoint),
    mode='single-to-combination frozen model; identical source controls; CODEX conditional means; CellFlow fixed common RNG42',
    conditions=conditions,max_swap_error=max(swap_errors,default=None),source='TRAIN PBS only',runner_sha256=sha(__file__)))
