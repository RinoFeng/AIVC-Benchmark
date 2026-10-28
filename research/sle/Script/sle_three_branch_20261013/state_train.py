"""Original-size State trunk, frozen scANVI, exhaustive shuffled target-cell epochs."""
import copy, json, os
import numpy as np,pandas as pd,torch,yaml
from state_common import *

import pilot_core as p

def configuration():
    src=yaml.safe_load(ORIGINAL.read_text());cfg=copy.deepcopy(src['model']['kwargs']);cfg.pop('lora',None)
    cfg.update(input_dim=128,output_dim=128,gene_dim=128,pert_dim=91,batch_dim=len(TYPES),embed_key='X_scanvi',output_space='embedding',gene_decoder_bool=False,lr=src['training']['lr'])
    return cfg,src

class EpochSampler:
    def __init__(self,groups,keys,n=512): self.groups=groups;self.keys=keys;self.n=n;self.epoch=0;self.pos=0;self.build()
    def build(self):
        r=np.random.default_rng(42000+self.epoch);self.chunks=[]
        for k in self.keys:
            ids=r.permutation(self.groups[k])
            for s in range(0,len(ids),self.n):
                v=ids[s:s+self.n]
                if len(v)<self.n:v=np.concatenate([v,r.choice(self.groups[k],self.n-len(v),replace=True)])
                self.chunks.append((k,v))
        r.shuffle(self.chunks)
    def next(self):
        if self.pos==len(self.chunks):self.epoch+=1;self.pos=0;self.build();log(f'begin target epoch {self.epoch+1}; all usable targets visited in previous epoch')
        item=self.chunks[self.pos];self.pos+=1;return item

def atomic_save(payload,path):
    tmp=path.with_suffix('.tmp');torch.save(payload,tmp);tmp.replace(path)

def main():
    ROOT.mkdir(parents=True,exist_ok=True);cfg,original=configuration();total=int(os.environ.get('STEPS','150000'));micro=int(os.environ.get('MICRO_BATCH','1'));effective=32
    assert micro>0 and effective%micro==0 and total>0
    freq=int(os.environ.get('VAL_EVERY','5000'));assert freq>0
    bf16=os.environ.get('BF16','1')=='1';assert not bf16 or torch.cuda.is_bf16_supported()
    contract=dict(config=cfg,original_config=str(ORIGINAL),original_sha256=digest(ORIGINAL),data_contract_sha256=digest(ROOT/'data/contract.json'),steps=total,micro_batch=micro,effective_batch=effective,precision='bf16-mixed' if bf16 else 'float32',validation_every=freq,seed=42,validation='all Donor1 groups, deterministic <=512 cells per arm; group macro',sampler='full target-cell epochs, shuffle within groups; pad short sets with replacement; dynamic same-donor/type PBS',encoder='branch-specific frozen 17517-gene reference; see reference contract',optimizer='native configure_optimizers',no_disease_selection=True)
    cp=ROOT/'contract.json'
    if cp.exists():assert json.loads(cp.read_text())==contract,'Contract changed; choose a new STATE_RUN'
    else:write_json(cp,contract)
    if (ROOT/'TRAIN_COMPLETE.json').exists():log('TRAIN COMPLETE exists; skip');return
    o,z=load_data(preload=os.environ.get('STATE_PRELOAD_LATENT','1')=='1');write_json(ROOT/'io_runtime.json',{'mode':'memory' if not isinstance(z,np.memmap) else 'mmap','latent_shape':list(z.shape),'latent_bytes':int(z.nbytes),'source_order_preserved':True,'sampler_unchanged':True});tr=o.split.eq('train').to_numpy()
    assert set(o.loc[tr & o.source_domain.eq('Parse').to_numpy(),'donor'])==TRAIN
    assert set(o.loc[o.split.eq('val'),'donor'])=={'Donor1'}
    assert o.loc[o.source_domain.eq('SLE'),'cytokine'].eq('PBS').all()
    # Streaming moments avoid a second full-size training array.
    s=np.zeros(128);ss=np.zeros(128);count=0;scaler_mask=tr & o.source_domain.eq('Parse').to_numpy()
    for start in range(0,len(z),65536):
        b=np.asarray(z[start:start+65536])[scaler_mask[start:start+65536]].astype('float64');s+=b.sum(0);ss+=(b*b).sum(0);count+=len(b)
    mu=(s/count).astype('float32');sd=np.sqrt(np.maximum(ss/count-(s/count)**2,1e-6)).astype('float32');np.savez(ROOT/'scaler.npz',mean=mu,scale=sd)
    cl=TYPES;pl=sorted(o.cytokine.unique());g=p.groups(o);keys=[];vk=[];excluded=[]
    for k,ix in g.items():
        split=o.iloc[ix[0]].split
        if (k[0],k[1],'PBS') not in g:excluded.append((*k,len(ix),'missing matched PBS'));continue
        if split=='train':keys.append(k)
        elif split=='val':vk.append(k)
    assert keys and vk and len(pl)==91
    pd.DataFrame(excluded,columns=['donor','cell_type','cytokine','n_cells','reason']).to_csv(ROOT/'excluded_groups.csv',index=False)
    n_parse_scaler=count;count=int(tr.sum());write_json(ROOT/'healthy_auxiliary_contract.json',{'n_parse_scaler_cells':n_parse_scaler,'n_target_train_cells':count,'n_sle_healthy_targets':int((tr & o.source_domain.eq('SLE').to_numpy()).sum()),'objective':'same energy loss; independently sampled same-cohort/donor/type Healthy -> Healthy under PBS; natural target-cell epoch weighting','disease_used':False});sampler=EpochSampler(g,keys);rng=np.random.default_rng(42);seen=np.zeros(len(o),dtype=bool)
    torch.manual_seed(42);m=p.model(copy.deepcopy(cfg));opt=m.configure_optimizers()
    log(f'parameters={sum(v.numel() for v in m.parameters()):,}; training cells={count:,}; groups={len(keys)}; sets/epoch={len(sampler.chunks)}; optimizer={opt}')
    write_json(ROOT/'architecture.json',{'parameters':sum(v.numel() for v in m.parameters()),'n_train_cells':count,'n_train_groups':len(keys),'sets_per_epoch':len(sampler.chunks),'optimizer':str(opt),'original_training':original['training'],'note':'same trunk scale, changed latent input/output and frozen decoder; not an exact original ST+SE reproduction'})
    step0=0;best=float('inf');history=[];elapsed=0
    if (ROOT/'last.pt').exists():
        ck=torch.load(ROOT/'last.pt',map_location='cpu',weights_only=False);assert ck['config']==cfg
        m.load_state_dict(ck['state_dict']);opt.load_state_dict(ck['optimizer']);rng.bit_generator.state=ck['numpy_rng'];torch.set_rng_state(ck['torch_rng']);torch.cuda.set_rng_state_all(ck['cuda_rng']);sampler.epoch=ck['epoch'];sampler.pos=ck['position'];sampler.build();seen=ck['seen'];step0=ck['step'];best=ck['best'];history=ck['history'];elapsed=ck['elapsed'];log(f'Resume step={step0}')
    def norm(ids):return (np.asarray(z[ids])-mu)/sd
    def evaluate():
        m.eval();vals=[]
        with torch.inference_mode():
            for j,k in enumerate(vk):
                r=np.random.default_rng(17000+j);ids=r.choice(g[k],min(512,len(g[k])),replace=False);ctrl=g[(k[0],k[1],'PBS')];n=min(len(ids),len(ctrl));ids=ids[:n];ci=r.choice(ctrl,n,replace=False);m.cell_sentence_len=n
                b=p.batch(norm(ci)[None],[k[1]],[k[2]],cl,pl);t=torch.as_tensor(norm(ids)[None],device='cuda')
                with torch.autocast('cuda',dtype=torch.bfloat16,enabled=bf16):v=m(b).reshape(1,n,128)
                val=m._compute_distribution_loss(v.float(),t).mean().item();assert np.isfinite(val);vals.append(val)
                if (j+1)%50==0:log(f"validation groups={j+1}/{len(vk)}")
        m.cell_sentence_len=512;return float(np.mean(vals))
    start=time.time()
    for step in range(step0+1,total+1):
        m.train();m.cell_sentence_len=512;opt.zero_grad(set_to_none=True);running=0
        for _ in range(effective//micro):
            items=[sampler.next() for j in range(micro)];ks=[k for k,ids in items];ti=np.stack([ids for k,ids in items]);seen[ti.ravel()]=True
            ci=np.stack([rng.choice(g[(k[0],k[1],'PBS')],512,replace=len(g[(k[0],k[1],'PBS')])<512) for k in ks])
            b=p.batch(norm(ci),[k[1] for k in ks],[k[2] for k in ks],cl,pl);t=torch.as_tensor(norm(ti),device='cuda')
            with torch.autocast('cuda',dtype=torch.bfloat16,enabled=bf16):v=m(b).reshape(micro,512,128)
            loss=m._compute_distribution_loss(v.float(),t).mean();assert torch.isfinite(loss)
            (loss/(effective//micro)).backward();running+=loss.item()/(effective//micro)
        grad=torch.nn.utils.clip_grad_norm_(m.parameters(),10);assert torch.isfinite(grad);opt.step()
        if step==1 or step%10==0:log(f'step={step}/{total} loss={running:.6f} epoch={sampler.epoch+1} elapsed={elapsed+time.time()-start:.1f}s peak_gpu_GiB={torch.cuda.max_memory_allocated()/2**30:.2f}')
        if step==1 or step%freq==0 or step==total:
            val=evaluate();history.append(dict(step=step,train_loss=running,validation_energy=val,epoch=sampler.epoch+1,target_unique_seen=int(seen.sum()),elapsed_seconds=elapsed+time.time()-start));pd.DataFrame(history).to_csv(ROOT/'training_history.csv',index=False)
            payload=dict(state_dict=m.state_dict(),config=cfg,cell_types=cl,cytokines=pl,step=step,validation_loss=val)
            if val<best:best=val;atomic_save(payload,ROOT/'best.pt')
            payload.update(optimizer=opt.state_dict(),numpy_rng=rng.bit_generator.state,torch_rng=torch.get_rng_state(),cuda_rng=torch.cuda.get_rng_state_all(),epoch=sampler.epoch,position=sampler.pos,seen=seen,best=best,history=history,elapsed=elapsed+time.time()-start);atomic_save(payload,ROOT/'last.pt')
            log(f'validation={val:.6f} best={best:.6f} target_unique_seen={seen.sum():,}/{count:,}; checkpoint saved')
    write_json(ROOT/'TRAIN_COMPLETE.json',{'steps':total,'best_validation':best,'target_unique_seen':int(seen.sum()),'n_train_cells':count,'target_coverage_fraction':float(seen.sum()/count)});log('TRAIN COMPLETE')
if __name__=='__main__':main()
