"""Frozen first-seed PBMC experiment. Engineering outputs are isolated."""
from pathlib import Path
import os,sys,json,argparse,hashlib,time,math,shutil
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT.parent;B=R.parent/'cytokine_combinations_20261008'
p=argparse.ArgumentParser();p.add_argument('--dataset',choices=['Norman','ComboSciPlex'],required=True);p.add_argument('--model',choices=['SAMS_VAE','CODEX'],required=True);p.add_argument('--fold',required=True);p.add_argument('--smoke',action='store_true');args=p.parse_args();O=ROOT/args.dataset
c=json.loads((O/'shared/READY.json').read_text());out=O/('engineering' if args.smoke else 'runs')/args.model/args.fold;out.mkdir(parents=True,exist_ok=True)
manifest=dict(model=args.model,fold=args.fold,engineering=args.smoke,contract_hash=hashlib.sha256((O/'shared/READY.json').read_bytes()).hexdigest())
if not args.smoke:manifest['runner_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
if (out/'contract.json').exists():assert json.loads((out/'contract.json').read_text())==manifest
else:(out/'contract.json').write_text(json.dumps(manifest,indent=2))
def mark(name,value):
 f=out/name;t=f.with_suffix('.partial');t.write_text(json.dumps(value,indent=2));t.replace(f)
def log(s):print(time.strftime('%F %T'),s,flush=True)
obs=pd.read_csv(O/'shared/obs.tsv',sep='\t',index_col=0);trainids=np.load(O/'shared'/args.fold/'indices.npz')['train'];Y=np.load(O/'shared/expression.npy',mmap_mode='r');rng=np.random.default_rng(42)
pairs=c['test_pairs'][args.fold];factors=c['factors'];conds=obs.condition.to_numpy();controls=obs.is_control.to_numpy() & np.isin(np.arange(len(obs)),trainids);ctx=obs.context.to_numpy()
assert not np.isin(conds[trainids],pairs).any()
log(f'{args.model} {args.fold} n_train={len(trainids)} engineering={args.smoke}')
if args.model=='CellFlow':
 import anndata as ad,jax,cloudpickle,joblib
 sys.path.insert(0,str(B/'scripts'));from train_combo import build,atomic_pickle
 from cellflow.data._dataloader import TrainSampler
 small=ad.read_h5ad(O/'shared/pca_data.h5ad');pca=joblib.load(O/'shared/pca.joblib');last=out/'last.pkl';step0=0;losses=[];key=jax.random.PRNGKey(42)
 if last.exists():
  with last.open('rb') as f:ck=cloudpickle.load(f)
  model=ck['model'];step0=ck['step'];losses=ck['losses'];key=ck['key'];rng.bit_generator.state=ck['rng']
 else:model=build(small[trainids].copy())
 sampler=TrainSampler(model.train_data,batch_size=1024);steps=4 if args.smoke else c['cellflow_iterations']
 for step in range(step0+1,steps+1):
  key,sub=jax.random.split(key);loss=float(model.solver.step_fn(sub,sampler.sample(rng)));assert np.isfinite(loss);losses.append(loss)
  if step<=4 or step%100==0:log(f'step={step}/{steps} loss={loss}')
  if step%5000==0 or step==steps:
   model.solver.is_trained=True;atomic_pickle(last,dict(model=model,step=step,key=key,rng=rng.bit_generator.state,losses=losses));pd.DataFrame({'loss':losses}).to_csv(out/'loss.csv',index=False)
 def predict(ids,condition):
  fs=sorted(condition.split('+'));cov=pd.DataFrame([dict(context=ctx[ids[0]],factor1=fs[0],factor2=fs[1] if len(fs)>1 else 'NONE',is_control=False,condition_id=condition)])
  pred=np.asarray(model.predict(small[ids].copy(),cov,condition_id_key='condition_id')[condition],dtype='float32');return pca.inverse_transform(pred).astype('float32')
else:
 import torch
 from scipy import sparse
 torch.set_num_threads(8);torch.manual_seed(42);torch.cuda.manual_seed_all(42);device=torch.device('cuda' if torch.cuda.is_available() else 'cpu');assert args.smoke or device.type=='cuda','Formal training requires GPU'
 X=sparse.load_npz(O/'shared/counts.npz');library=np.load(O/'shared/library_full.npy');D=np.array([[float(f in str(v).split('+')) for f in factors] for v in conds],dtype='float32')
 if args.model=='SAMS_VAE':
  sys.path.insert(0,str(R/'models/SAMS_VAE'))
  from sams_vae.models.sams_vae.model import SAMSVAEModel
  from sams_vae.models.sams_vae.guides.correlated_normal_guide import SAMSVAECorrelatedNormalGuide
  from sams_vae.models.sams_vae.loss_module import SAMSVAE_ELBOLossModule
  from sams_vae.data.utils.perturbation_datamodule import ObservationNormalizationStatistics
  lx=X[trainids].copy();lx.data=np.log1p(lx.data);mean=np.asarray(lx.mean(0)).ravel();std=np.sqrt(np.maximum(np.asarray(lx.power(2).mean(0)).ravel()-mean**2,0)).clip(.01)
  stats=ObservationNormalizationStatistics(log_x_mean=torch.tensor(mean),log_x_std=torch.tensor(std))
  m=SAMSVAEModel(200,len(factors),2000,.01,1,'library_nb',2,400);guide=SAMSVAECorrelatedNormalGuide(200,len(factors),2000,2,400,'log_standardize',4,400,stats);model=SAMSVAE_ELBOLossModule(m,guide).to(device);opt=torch.optim.Adam(model.parameters(),lr=3e-4);batch=512;steps=c['sams_steps'];counts=torch.tensor(D[trainids].sum(0),device=device)
 else:
  sys.path.insert(0,str(R/'deployment_20261019/scripts'));from check_codex_fix import SafeCODEX
  model=SafeCODEX(2000,[1024,512,256],num_treatments=len(factors),dropout=.2).to(device);opt=torch.optim.Adam(model.parameters(),lr=.001,weight_decay=1e-7);batch=1024;steps=math.ceil(len(trainids)/batch)*c['codex_epochs']
 if args.smoke:steps=4
 last=out/'last.pt';step0=0;losses=[]
 if last.exists():
  ck=torch.load(last,map_location='cpu',weights_only=False);model.load_state_dict(ck['model']);opt.load_state_dict(ck['optimizer']);step0=ck['step'];losses=ck['losses'];rng.bit_generator.state=ck['numpy_rng'];torch.set_rng_state(ck['torch_rng']);
  if device.type=='cuda':torch.cuda.set_rng_state_all(ck['cuda_rng'])
 mark('architecture.json',dict(parameters=sum(p.numel() for p in model.parameters()),batch=batch,steps=steps,device=str(device),architecture=str(model)))
 # Shuffled complete passes rather than permanently restricting training to a subset.
 order=np.array([],dtype=int);cursor=0
 if last.exists():order=ck['order'];cursor=ck['cursor']
 for step in range(step0+1,steps+1):
  if cursor>=len(order):order=rng.permutation(trainids);cursor=0
  ids=order[cursor:cursor+batch];cursor+=len(ids)
  if args.model=='SAMS_VAE':
   x=torch.tensor(X[ids].toarray(),device=device);d=torch.tensor(D[ids],device=device);loss,_=model.loss(x,d,counts,{'library_size':x.sum(1)},n_particles=5)
  else:
   y=torch.tensor(np.array(Y[ids]),device=device);t=torch.tensor(D[ids]*np.arange(1,len(factors)+1),device=device);v=model(y,t);loss=torch.nn.functional.gaussian_nll_loss(v[:,:2000],y,v[:,2000:])
  assert torch.isfinite(loss),f'nonfinite loss step {step}';opt.zero_grad();loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),100);opt.step();losses.append(float(loss.detach()))
  if step<=4 or step%100==0:log(f'step={step}/{steps} loss={losses[-1]}')
  if step%1000==0 or step==steps:
   tmp=out/'last.partial';torch.save(dict(model=model.state_dict(),optimizer=opt.state_dict(),step=step,losses=losses,numpy_rng=rng.bit_generator.state,torch_rng=torch.get_rng_state(),cuda_rng=torch.cuda.get_rng_state_all() if device.type=='cuda' else [],order=order,cursor=cursor),tmp);tmp.replace(last);pd.DataFrame({'loss':losses}).to_csv(out/'loss.csv',index=False)
 model.eval()
 def predict(ids,condition):
  result=[];d=np.array([float(f in condition.split('+')) for f in factors],dtype='float32')
  with torch.no_grad():
   for start in range(0,len(ids),128):
    ii=ids[start:start+128];dd=torch.tensor(np.repeat(d[None],len(ii),axis=0),device=device)
    if args.model=='SAMS_VAE':
     x=torch.tensor(X[ii].toarray(),device=device);_,latent=guide(x,torch.zeros_like(dd),n_particles=1);latent['library_size']=x.sum(1);_,sample=m(dd,latent);raw=sample['x'][0].cpu().numpy();pred=np.log1p(raw*(10000/library[ii,None]))
    else:
     v=model(torch.tensor(np.array(Y[ii]),device=device),dd*torch.arange(1,len(factors)+1,device=device));pred=(v[:,:2000]+torch.randn_like(v[:,:2000])*v[:,2000:].sqrt()).cpu().numpy()
    result.append(pred.astype('float32'))
  return np.concatenate(result)
mark('TRAIN_COMPLETE.json',manifest)
# Freeze source rows identically across models; inference never uses treated cells.
rng=np.random.default_rng(2026);pred_dir=out/'predictions';pred_dir.mkdir(exist_ok=True);records=[]
for pair in pairs:
 for context in sorted(set(ctx[(conds==pair)]),key=(lambda v: -int(((ctx==v)&controls).sum())) if args.smoke else None):
  ids=np.flatnonzero((ctx==context)&controls)
  if not len(ids):continue
  rng=np.random.default_rng(int(hashlib.sha256((pair+'|'+context).encode()).hexdigest()[:8],16));ids=np.sort(rng.choice(ids,min(c['prediction_cells_cap'],len(ids)),replace=False));name=hashlib.sha256((pair+'|'+context).encode()).hexdigest()[:16];dest=pred_dir/(name+'.npz')
  if not dest.exists():
   assert shutil.disk_usage(out).free>6*2**30,"Prediction stopped below 6GiB disk floor"
   seed=int(hashlib.sha256((pair+'|'+context).encode()).hexdigest()[:8],16)
   torch.manual_seed(seed)
   if torch.cuda.is_available():torch.cuda.manual_seed_all(seed)
   vals={}
   for arm in [*pair.split('+'),pair]:
    vals[arm]=predict(ids,arm);assert vals[arm].shape==(len(ids),2000) and np.isfinite(vals[arm]).all()
   tmp=dest.with_suffix('.partial.npz');np.savez_compressed(tmp,control_rows=ids,**vals);tmp.replace(dest)
  records.append(dict(pair=pair,context=context,file=str(dest.relative_to(out))))
  log(f'PREDICTED {pair} {context} n={len(ids)}')
  if args.smoke:break
 if args.smoke:break
pd.DataFrame(records).to_csv(out/'prediction_manifest.csv',index=False);mark('PREDICT_COMPLETE.json',dict(n_groups=len(records),**manifest));log('DONE')
