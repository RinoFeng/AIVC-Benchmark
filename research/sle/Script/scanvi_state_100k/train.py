"""100k frozen-scANVI State experiment with full validation and exact resume."""
import os,json,time,hashlib,copy
from pathlib import Path
import numpy as np,pandas as pd,torch
import pilot_core as p
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_100k_20261008');p.R=R
TOTAL=100000

def save(obj,path):
    temp=path.with_suffix(path.suffix+'.tmp');torch.save(obj,temp);os.replace(temp,path)

def main():
    assert (R/'PREFLIGHT_PASS.json').is_file(),'External test and engineering audit must complete before launch'
    if (R/'TRAIN_COMPLETE.json').exists():p.log('Training already completed; skip');return
    o,z=p.data();tr=o.split.eq('train').to_numpy();mu=z[tr].mean(0);sd=np.maximum(z[tr].std(0),1e-3);x=(z-mu)/sd;np.savez(R/'scaler.npz',mean=mu,scale=sd)
    cl=sorted(o.cell_type.unique());pl=sorted(o.cytokine.unique());assert len(pl)==91 and len(cl)==6;g=p.groups(o)
    def usable(k):return len(g[k])>=32 and (k[0],k[1],'PBS') in g and len(g[(k[0],k[1],'PBS')])>=32
    keys=[k for k in g if o.iloc[g[k][0]].split=='train' and usable(k)];vk=[k for k in g if o.iloc[g[k][0]].split=='val' and usable(k)]
    assert set(k[0] for k in keys)=={'Donor2','Donor5','Donor7','Donor8','Donor9','Donor10','Donor11','Donor12'};assert set(k[0] for k in vk)=={'Donor1'};assert set(k[2] for k in keys)==set(pl)
    cfg=p.config();m=p.model(copy.deepcopy(cfg));opt=torch.optim.AdamW(m.parameters(),lr=3e-4,weight_decay=5e-4);rng=np.random.default_rng(42)
    def get(ks,r):
        src=np.stack([x[r.choice(g[(d,c,'PBS')],32,replace=False)] for d,c,q in ks]);tgt=np.stack([x[r.choice(g[k],32,replace=False)] for k in ks]);return p.batch(src,[k[1] for k in ks],[k[2] for k in ks],cl,pl),torch.tensor(tgt,device='cuda')
    # ALL eligible Donor1 groups, fixed cells; correctly weight partial batches.
    vb=[get(vk[i:i+8],np.random.default_rng(100+i)) for i in range(0,len(vk),8)]
    contract=dict(reference=str(p.REF),config=cfg,cell_types=cl,cytokines=pl,max_steps=TOTAL,seed=42,n_train_cells=int(tr.sum()),n_train_groups=len(keys),validation_groups=len(vk),selection='all eligible Parse Donor1 groups; minimum energy; no Kang/SLE selection',validation_every=1000,checkpoint_every=1000,training_lr=3e-4,previous_3k='separate run; new training from seed42',architecture='same compact4layer256hidden32set architecture; NOT original large ST+SE architecture',exploratory_override_failed_domain_gate=True,fit_disease=False,signed_latent_fix='Identity instead of native no-decoder ReLU')
    (R/'contract.json').write_text(json.dumps(contract,indent=2));pd.DataFrame(keys,columns=['donor','cell_type','cytokine']).to_csv(R/'training_groups.csv',index=False);pd.DataFrame(vk,columns=['donor','cell_type','cytokine']).to_csv(R/'validation_groups.csv',index=False)
    start_step=0;best=float('inf');hist=[];elapsed=0
    if (R/'last.pt').exists():
        s=torch.load(R/'last.pt',map_location='cpu',weights_only=False);assert s['config']==cfg;m.load_state_dict(s['state_dict']);opt.load_state_dict(s['optimizer']);rng.bit_generator.state=s['numpy_rng'];torch.set_rng_state(s['torch_rng']);torch.cuda.set_rng_state_all(s['cuda_rng']);start_step=s['step'];best=s['best_validation'];hist=s['history'];elapsed=s['elapsed_seconds'];p.log(f'Resume {start_step}')
    start=time.time()
    for step in range(start_step+1,TOTAL+1):
        m.train();ks=[keys[i] for i in rng.integers(len(keys),size=8)];b,t=get(ks,rng);opt.zero_grad(set_to_none=True);v=m(b).reshape(-1,32,128);loss=m._compute_distribution_loss(v,t).mean();assert torch.isfinite(loss);loss.backward();grad=torch.nn.utils.clip_grad_norm_(m.parameters(),10);assert torch.isfinite(grad);opt.step()
        if step%100==0:p.log(f'step={step}/{TOTAL} loss={loss.item():.6f} elapsed={elapsed+time.time()-start:.1f}s')
        if step==1 or step%1000==0:
            m.eval()
            with torch.inference_mode():val=sum(m._compute_distribution_loss(m(b).reshape(-1,32,128),t).mean().item()*len(t) for b,t in vb)/len(vk)
            assert np.isfinite(val);hist.append(dict(step=step,train_loss=loss.item(),validation_energy=val,elapsed_seconds=elapsed+time.time()-start));pd.DataFrame(hist).to_csv(R/'training_history.csv',index=False)
            payload=dict(state_dict=m.state_dict(),config=cfg,cell_types=cl,cytokines=pl,step=step,validation_loss=val)
            if val<best:best=val;save(payload,R/'best.pt')
            payload.update(optimizer=opt.state_dict(),numpy_rng=rng.bit_generator.state,torch_rng=torch.get_rng_state(),cuda_rng=torch.cuda.get_rng_state_all(),best_validation=best,history=hist,elapsed_seconds=elapsed+time.time()-start);save(payload,R/'last.pt');p.log(f'validation={val:.6f} best={best:.6f}; resume saved')
    (R/'TRAIN_COMPLETE.json').write_text(json.dumps({'steps':TOTAL,'best_validation':best,'elapsed_seconds':elapsed+time.time()-start},indent=2));p.log('TRAIN COMPLETE')
if __name__=='__main__':main()
