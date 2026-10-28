"""scBalFlow modules on frozen ComboSciPlex splits; no test-based routing.

Benchmark adapter, not a claim of identical author preprocessing/reproduction.
"""
import argparse
import copy
import json
import sys
import time
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import r2_score
from sklearn.mixture import GaussianMixture
from common import ROOT, RESOURCES, log, sha, require_contract, write_json, seed_for

RUNTIME = RESOURCES/'acquisition_20261022/deployment_20261023/runtime/scBalFlow'
sys.path.insert(0, str(RUNTIME))
from response_predictor.model import ResidualMLP
from response_predictor.loss import GAILossMD
from FM.denoiser import Denoiser


def save(path, value):
    tmp = path.with_suffix('.partial.pt')
    torch.save(value,tmp); tmp.replace(path)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--fold', required=True)
    p.add_argument('--smoke', action='store_true')
    args = p.parse_args()
    shared = RESOURCES/'benchmark_v2_20261021/ComboSciPlex/shared'
    out = ROOT/('engineering_bf16' if args.smoke else 'runs')/'scBalFlow'/args.fold
    out.mkdir(parents=True,exist_ok=True)
    feature_file = ROOT/'audit/drug_features/pubchem881.npz'
    cfg = dict(model='scBalFlow',dataset='ComboSciPlex',fold=args.fold,seed=42,
        stage1_epochs=2 if args.smoke else 200, flow_epochs=2 if args.smoke else 200,
        hidden=[1024,512,256], stage1_batch=4, stage1_lr=2e-5, noise_lr=5e-4,
        gmm_components=5, threshold=.9, flow_batch=16, flow_lr=5e-4*16/256,
        dim=256,refiner_layers=4,n_heads=6,ema=.9999,ode_steps=50,flow_precision='bf16 autocast, FP32 optimizer',
        stage1_validation='macro MSE of independent validation condition R2 labels',
        flow_validation='minimum independent validation macro expression RMSE; predicted R2 routing; EMA',
        feature_encoding='canonical A/B slots; single A -> A,A as author combo loader; fixed 1762 dimensions',
        dosage='constant dummy value 1; not a measured dose; NO dose generalization claim',
        negative_outputs='not silently clipped; report negative fraction',
        formal_scope='benchmark-specific data adapter, official network/loss; not exact paper reproduction',
        smoke=args.smoke,ready_sha=sha(shared/'READY.json'),split_sha=sha(shared/args.fold/'indices.npz'),
        code_sha=sha(__file__),fingerprint_sha=sha(feature_file),
        runtime_hashes={f:sha(RUNTIME/f) for f in ['FM/model.py','FM/denoiser.py','response_predictor/model.py','response_predictor/loss.py']})
    require_contract(out/'contract.json',cfg)
    if (out/'PREDICT_COMPLETE.json').exists():
        log('Already predicted'); return
    assert torch.cuda.is_available()
    device = torch.device('cuda')
    torch.set_num_threads(8); torch.manual_seed(42)
    obs = pd.read_csv(shared/'obs.tsv',sep='\t',index_col=0)
    Y = np.load(shared/'expression.npy',mmap_mode='r')
    split = np.load(shared/args.fold/'indices.npz')
    tr,va,te = (split[k] for k in ['train','validation','test'])
    assert not(set(tr)&set(va) or set(tr)&set(te) or set(va)&set(te))
    assert obs.context.nunique()==1, 'This adapter expects A549 only'
    ctr = tr[obs.iloc[tr].condition=='Nostimulation']
    assert len(ctr)>0
    ctrlmean = np.asarray(Y[ctr]).mean(0)
    conditions = sorted(obs.iloc[np.concatenate([tr,va,te])].condition.unique())
    condition_ids = {s:i for i,s in enumerate(conditions)}
    ci = obs.condition.map(condition_ids).fillna(-1).to_numpy(dtype='int64')
    f = np.load(feature_file)
    fps = dict(zip(f['names'],f['fingerprints']))
    def encoding(s):
        if s=='Nostimulation': return np.zeros(1762,dtype='float32')
        parts = s.split('+')
        if len(parts)==1: parts*=2
        assert len(parts)==2
        return np.concatenate([fps[k] for k in sorted(parts)])
    drug = torch.tensor(np.stack([encoding(s) for s in conditions]),device=device)
    cellmean = torch.tensor(ctrlmean,device=device)
    stage1_input = torch.cat([drug,cellmean.expand(len(conditions),-1),torch.ones((len(conditions),1),device=device)],1)
    def group_targets(ids):
        result = {}
        for s, sub in obs.iloc[ids].groupby('condition'):
            if s=='Nostimulation': continue
            ii = ids[(obs.iloc[ids].condition==s).to_numpy()]
            result[s] = dict(n=len(ii),r2=float(r2_score(ctrlmean,Y[ii].mean(0))),mean=Y[ii].mean(0))
        return result
    train_groups, val_groups = group_targets(tr), group_targets(va)
    assert train_groups and val_groups
    audit = [dict(split=splitname,condition=s,n=x['n'],r2=x['r2'])
        for splitname,g in [('train',train_groups),('validation',val_groups)] for s,x in g.items()]
    pd.DataFrame(audit).to_csv(out/'response_labels.csv',index=False)
    # Training labels depend on train cells only, including the control mean.
    target = {s:np.clip(x['r2'],0,1) for s,x in train_groups.items()}
    train_rows = tr[(obs.iloc[tr].condition!='Nostimulation').to_numpy()]
    if args.smoke: train_rows=train_rows[:32]
    ytr = np.array([target[s] for s in obs.iloc[train_rows].condition],dtype='float32')
    gmm = GaussianMixture(n_components=min(5,len(train_groups)),random_state=42,reg_covar=1e-5).fit(ytr[:,None])
    lossfn = GAILossMD(1.,dict(means=gmm.means_,weights=gmm.weights_,variances=gmm.covariances_)).to(device)
    stage1 = ResidualMLP(3763,1,[1024,512,256],dropout=.1).to(device)
    opt = torch.optim.Adam([dict(params=stage1.parameters(),lr=2e-5),dict(params=lossfn.parameters(),lr=5e-4)])
    last,best = out/'stage1_last.pt',float('inf')
    start=1
    if last.exists():
        ck=torch.load(last,map_location=device,weights_only=False)
        stage1.load_state_dict(ck['model']);lossfn.load_state_dict(ck['loss']);opt.load_state_dict(ck['optimizer'])
        start,best=ck['epoch']+1,ck['best']
    for epoch in range(start,cfg['stage1_epochs']+1):
        torch.manual_seed(seed_for('stage1',epoch))
        order=np.random.default_rng(seed_for('stage1',epoch)).permutation(len(train_rows))
        stage1.train(); total=0.
        for k in range(0,len(order),4):
            ix=order[k:k+4]
            x=stage1_input[ci[train_rows[ix]]]
            y=torch.tensor(ytr[ix,None],device=device)
            loss=lossfn(stage1(x),y)
            assert torch.isfinite(loss)
            opt.zero_grad();loss.backward();torch.nn.utils.clip_grad_norm_(stage1.parameters(),5);opt.step()
            total+=loss.item()*len(ix)
        stage1.eval()
        with torch.no_grad():
            scores=stage1(stage1_input).flatten().cpu().numpy()
        vl=float(np.mean([(scores[condition_ids[s]]-np.clip(v['r2'],0,1))**2 for s,v in val_groups.items()]))
        if vl<best:
            best=vl;save(out/'stage1_best.pt',dict(model=stage1.state_dict(),epoch=epoch,val=vl))
        save(last,dict(model=stage1.state_dict(),loss=lossfn.state_dict(),optimizer=opt.state_dict(),epoch=epoch,best=best))
        log(f'STAGE1 epoch={epoch} train={total/len(order):.6g} val_macro_MSE={vl:.6g}')
    stage1.load_state_dict(torch.load(out/'stage1_best.pt',map_location=device,weights_only=False)['model']);stage1.eval()
    with torch.no_grad():
        predicted_r2=stage1(stage1_input).flatten().cpu().numpy()
    pd.DataFrame(dict(condition=conditions,predicted_r2=predicted_r2,generate=predicted_r2<=.9)).to_csv(out/'routing.csv',index=False)
    strong = tr[np.array([s in train_groups and train_groups[s]['r2']<.9 for s in obs.iloc[tr].condition])]
    assert len(strong)>0, 'No training strong response; do not manufacture an FM fit'
    if args.smoke: strong=strong[:32]
    den_args=SimpleNamespace(num_genes=2000,drug_emb_dim=1762,label_drop_prob=.1,
        P_mean=-.8,P_std=.8,t_eps=.05,noise_scale=1.,ema_decay1=.9999,ema_decay2=.9996,
        sampling_method='heun',num_sampling_steps=50,cfg=1.,interval_min=0.,interval_max=1.)
    den=Denoiser(den_args).to(device)
    ema=copy.deepcopy(den).eval()
    opt=torch.optim.AdamW(den.parameters(),lr=cfg['flow_lr'],weight_decay=0.)
    X=torch.tensor(np.asarray(Y[strong]),device=device)
    def labels(ids):
        n=len(ids)
        return dict(drug_emb=drug[ids],cell_emb=cellmean.expand(n,-1),dose=torch.ones(n,device=device),device=device,bsz=n,l=2000)
    @torch.no_grad()
    def generate(s, source_ids, seed):
        if predicted_r2[condition_ids[s]]>.9:
            return np.asarray(Y[source_ids]).copy()
        torch.manual_seed(seed)
        outputs=[]
        for i in range(0,len(source_ids),16):
            n=min(16,len(source_ids)-i)
            with torch.autocast(device_type='cuda',dtype=torch.bfloat16):
                outputs.append(ema.generate(labels([condition_ids[s]]*n)).float().cpu().numpy())
        pred=np.concatenate(outputs)
        assert np.isfinite(pred).all()
        return pred
    last,best,start=out/'flow_last.pt',float('inf'),1
    if last.exists():
        ck=torch.load(last,map_location=device,weights_only=False)
        den.load_state_dict(ck['model']);ema.load_state_dict(ck['ema']);opt.load_state_dict(ck['optimizer'])
        best,start=ck['best'],ck['epoch']+1
    for epoch in range(start,cfg['flow_epochs']+1):
        begin=time.time();torch.manual_seed(seed_for('flow',epoch))
        order=np.random.default_rng(seed_for('flow',epoch)).permutation(len(strong))
        den.train();total=0.
        # Original base-LR scaling, with five-epoch warm-up.
        opt.param_groups[0]['lr']=cfg['flow_lr']*min(epoch/5,1)
        for k in range(0,len(order),16):
            ix=order[k:k+16]
            with torch.autocast(device_type='cuda',dtype=torch.bfloat16):
                loss=den(X[ix],labels(ci[strong[ix]]))
            assert torch.isfinite(loss)
            opt.zero_grad();loss.backward();opt.step()
            with torch.no_grad():
                for ep,mp in zip(ema.parameters(),den.parameters()): ep.lerp_(mp,1-.9999)
            total+=loss.item()*len(ix)
        vl=None
        if epoch%5==0 or epoch==cfg['flow_epochs'] or args.smoke:
            scores=[]
            for s,v in val_groups.items():
                src=np.random.default_rng(seed_for('val_source',s)).choice(ctr,min(64,len(ctr)),False)
                pred=generate(s,src,seed_for('val_pred',s))
                scores.append(np.sqrt(np.mean((pred.mean(0)-v['mean'])**2)))
            vl=float(np.mean(scores))
            if vl<best:
                best=vl;save(out/'flow_best.pt',dict(ema=ema.state_dict(),epoch=epoch,val=vl))
        save(last,dict(model=den.state_dict(),ema=ema.state_dict(),optimizer=opt.state_dict(),epoch=epoch,best=best))
        record=dict(stage='flow',epoch=epoch,train=total/len(order),val=vl,best=best,seconds=time.time()-begin)
        with (out/'history.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
        log(json.dumps(record))
    ema.load_state_dict(torch.load(out/'flow_best.pt',map_location=device,weights_only=False)['ema']);ema.eval()
    if args.smoke:
        pred=generate(next(iter(train_groups)),ctr[:8],42)
        write_json(out/'SMOKE_COMPLETE.json',dict(shape=list(pred.shape),scope='two epochs only; NOT scientific results'))
        return
    write_json(out/'TRAIN_COMPLETE.json',dict(contract_sha=sha(out/'contract.json'),n_strong_train=len(strong)))
    ready=json.loads((shared/'READY.json').read_text());manifest=[]
    for (pair,ctx),sub in obs.iloc[te].groupby(['condition','context']):
        src=np.random.default_rng(seed_for('test_source',pair,ctx)).choice(ctr,min(len(ctr),ready['prediction_cells_cap']),False)
        preds={'control_rows':src}
        for arm in [*pair.split('+'),pair]:preds[arm]=generate(arm,src,seed_for('prediction',pair,ctx))
        fn=f'pred_{len(manifest):04d}.npz';tmp=out/(fn+'.partial.npz')
        np.savez_compressed(tmp,**preds);tmp.replace(out/fn)
        manifest.append(dict(pair=pair,context=ctx,file=fn));log(f'PREDICT {pair} {ctx}')
    pd.DataFrame(manifest).to_csv(out/'prediction_manifest.csv',index=False)
    write_json(out/'PREDICT_COMPLETE.json',dict(groups=len(manifest),contract_sha=sha(out/'contract.json')))


if __name__=='__main__': main()
