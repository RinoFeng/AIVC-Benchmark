"""Full-pool scVI -> scANVI; no per-stratum cap and no disease/C4 fitting."""
import numpy as np,pandas as pd,anndata as ad,scvi,torch
from lightning.pytorch.callbacks import ModelCheckpoint,Callback
from lightning.pytorch.loggers import CSVLogger
from common import *
from csr_loading import normalize_csr_indices
class NumericSafety(Callback):
 def on_train_start(self,trainer,pl_module):
  for optimizer in trainer.optimizers:
   for group in optimizer.param_groups:group['lr']=1e-4
  log('scANVI recovery: restored optimizer LR overridden to 0.0001; gradient norm clip=10')
 def on_train_batch_start(self,trainer,pl_module,batch,batch_idx):
  def check(x,path='batch'):
   if torch.is_tensor(x) and x.is_floating_point():
    if not torch.isfinite(x).all():raise FloatingPointError(f'Nonfinite input {path}; epoch={trainer.current_epoch} batch={batch_idx}')
   elif isinstance(x,dict):
    for k,v in x.items():check(v,path+'/'+str(k))
   elif isinstance(x,(list,tuple)):
    for i,v in enumerate(x):check(v,path+'/'+str(i))
  check(batch)
 def on_before_backward(self,trainer,pl_module,loss):
  if not torch.isfinite(loss).all():raise FloatingPointError(f'Nonfinite loss at step {trainer.global_step}')
 def on_before_optimizer_step(self,trainer,pl_module,optimizer):
  for name,p in pl_module.named_parameters():
   if p.grad is not None and not torch.isfinite(p.grad).all():
    raise FloatingPointError(f'Nonfinite gradient {name} at step {trainer.global_step}; optimizer update prevented')

class Progress(Callback):
 def on_train_start(self,trainer,pl_module):log(f'reference training started: {trainer.num_training_batches} batches/epoch')
 def on_train_batch_start(self,trainer,pl_module,batch,batch_idx):
  if batch_idx==0:log(f'reference epoch={trainer.current_epoch+1} first batch loaded')
 def on_train_epoch_end(self,trainer,pl_module):log(f'reference epoch={trainer.current_epoch+1} step={trainer.global_step}')
 def on_train_batch_end(self,trainer,pl_module,outputs,batch,batch_idx):
  if trainer.global_step in (1,10) or trainer.global_step%100==0:log(f'reference epoch={trainer.current_epoch+1} step={trainer.global_step}')
def open_fit():
 path=ROOT/'reference/fit.h5ad';a=ad.read_h5ad(path,backed='r');info=json.loads((ROOT/'reference/PREPARED.json').read_text());need=max(info.get('csr_memory_bytes',1e30)*1.7,info.get('csr_memory_bytes',1e30)+info.get('nnz',0)*8)+8*2**30
 limit=float(os.environ.get('MAX_REFERENCE_RAM_GIB','200'))*2**30
 avail=int(next(line.split()[1] for line in Path('/proc/meminfo').read_text().splitlines() if line.startswith('MemAvailable:')))*1024
 mode=os.environ.get('REFERENCE_LOAD','auto');assert mode in ['auto','memory','backed']
 if mode=='memory' or (mode=='auto' and need<limit and need<avail*.6):
  assert need<limit and need<avail*.6,'Requested memory preload exceeds safety budget';log(f'Preload CSR estimated peak {need/2**30:.1f}GiB');b=a.to_memory();a.file.close();a=b
  log(f'CSR loaded: indices={a.X.indices.dtype}, indptr={a.X.indptr.dtype}; normalize once start')
  normalize_csr_indices(a.X)
  log(f'CSR normalized: indices={a.X.indices.dtype}, indptr={a.X.indptr.dtype}')
 else:log(f'Backed CSR loading; preload estimate {need/2**30:.1f}GiB exceeds budget or explicitly disabled')
 return a

def fit_stage(model,stage,epochs,split,batch):
 out=ROOT/'reference'/stage;out.mkdir(exist_ok=True);last=out/'checkpoints/last.ckpt'
 callback=ModelCheckpoint(dirpath=out/'checkpoints',monitor='elbo_validation',mode='min',save_top_k=1,save_last=True,filename='best-{epoch:03d}',every_n_epochs=1)
 kw=dict(max_epochs=epochs,batch_size=batch,accelerator='gpu',devices=1,train_size=.95,validation_size=.05,datasplitter_kwargs={'external_indexing':split,'num_workers':0},check_val_every_n_epoch=1,early_stopping=True,early_stopping_patience=15,early_stopping_monitor='elbo_validation',enable_progress_bar=False,enable_checkpointing=True,callbacks=[callback,Progress()],logger=CSVLogger(str(out),name='metrics'),log_every_n_steps=100)
 if stage=='scanvi':
  kw['n_samples_per_label']=None
  kw['plan_kwargs']={'lr':1e-4}
  kw['gradient_clip_val']=10.0
  kw['gradient_clip_algorithm']='norm'
  kw['precision']='32-true'
  kw['callbacks'] += [NumericSafety(), ModelCheckpoint(dirpath=out/'recovery_checkpoints',save_top_k=-1,save_last=True,every_n_epochs=1,filename='epoch-{epoch:03d}')]
  recovery=out/'recovery_checkpoints/last.ckpt'
  if recovery.exists():last=recovery
  record=out/'NUMERICAL_RECOVERY_20261009.json'
  if not record.exists():js(record,{'reason':'encoder mean NaN at epoch9 step~105700; exact origin undetermined; checkpoint weights and Adam finite','resume_from':str(last),'source_sha256':sha(last) if last.exists() else None,'lr_before':.001,'lr_after':.0001,'clip_norm':10.0,'precision':'32-true','scope_unchanged':True,'new_checkpoint':'every epoch independent of validation improvement','guard':'finite inputs/loss/gradients, no nan replacement or skipping batches'})
 if last.exists():kw['ckpt_path']=str(last);log(f'Resume reference {stage}: {last}')
 model.train(**kw)
 assert callback.best_model_path,'No best reference checkpoint'
 ck=torch.load(callback.best_model_path,map_location='cpu',weights_only=False)
 state={k.removeprefix('module.'):v for k,v in ck['state_dict'].items() if k.startswith('module.')};assert state;model.module.load_state_dict(state,strict=True)
 model.save(out/'model',overwrite=True,save_anndata=False)
 js(out/'COMPLETE.json',{'best':callback.best_model_path,'epoch':ck['epoch'],'global_step':ck['global_step'],'n_cells_in_pool':model.adata.n_obs,'no_label_subsampling':True})
 return model

def main():
 c=contract();ref=ROOT/'reference';assert (ref/'PREPARED.json').exists();scvi.settings.seed=42;torch.set_float32_matmul_precision('high')
 config=dict(latent_dim=128,n_hidden=256,n_layers=2,scvi_epochs=int(os.environ.get('SCVI_EPOCHS','100')),scanvi_epochs=int(os.environ.get('SCANVI_EPOCHS','30')),batch_size=int(os.environ.get('REF_BATCH','512')),audit_sha256=sha(ROOT/'audit/contract.json'),unlabeled='Unknown',reference_validation='fixed seed, 5% within each domain/donor/type/cytokine stratum; not an independent-donor test',input_gene_count=c['n_genes'],label_subsampling=None,precision='float32',domain_balance='natural counts, no silent domain downsampling; Parse dominates, assess domain-specific QC')
 f=ref/'training_contract.json'
 if f.exists():assert json.loads(f.read_text())==config,'Reference contract changed; use a new ALLTYPE_ROOT'
 else:js(f,config)
 if (ref/'scanvi/COMPLETE.json').exists():log('REFERENCE TRAINING COMPLETE exists');return
 a=open_fit();log('Reference data ready; constructing fixed splits');assert set(a.obs.reference_batch)=={'Parse','SLE'}
 r=np.random.default_rng(42);val=[]
 for ids in a.obs.groupby(['reference_batch','donor','cell_type','cytokine'],observed=True).indices.values():
  if len(ids)>1:val.extend(r.choice(ids,min(len(ids)-1,max(1,int(round(.05*len(ids))))),replace=False))
 val=np.sort(np.asarray(val,dtype='int64'));mask=np.ones(a.n_obs,dtype=bool);mask[val]=False;split=[np.flatnonzero(mask),val,np.array([],dtype='int64')];np.savez(ref/'train_validation_indices.npz',train=split[0],validation=val)
 scvi.model.SCVI.setup_anndata(a,batch_key='reference_batch',labels_key='scanvi_label')
 # Save a tiny registered loading reference. It is never a training subsample.
 ix=np.sort([v[0] for v in a.obs.groupby(['reference_batch','scanvi_label'],observed=True).indices.values()]);mini=a[ix].to_memory() if a.isbacked else a[ix].copy();mini.write_h5ad(ref/'loading_reference.h5ad')
 if (ref/'scvi/COMPLETE.json').exists():vae=scvi.model.SCVI.load(ref/'scvi/model',adata=a,accelerator='gpu')
 else:
  vae=scvi.model.SCVI(a,n_hidden=256,n_latent=128,n_layers=2,gene_likelihood='nb',dispersion='gene',use_observed_lib_size=True)
  vae=fit_stage(vae,'scvi',config['scvi_epochs'],split,config['batch_size'])
 scanvi=scvi.model.SCANVI.from_scvi_model(vae,labels_key='scanvi_label',unlabeled_category='Unknown')
 fit_stage(scanvi,'scanvi',config['scanvi_epochs'],split,config['batch_size']);log('FORMAL REFERENCE TRAINING COMPLETE')
if __name__=='__main__':main()
