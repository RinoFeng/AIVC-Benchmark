"""Full-scope Parse reference and Healthy-only query adaptation; shared existing counts."""
import os,json,gc,time,shutil
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,scvi,torch
from lightning.pytorch.callbacks import Callback,ModelCheckpoint
from lightning.pytorch.loggers import CSVLogger
from common import js,sha,log
from csr_loading import normalize_csr_indices
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008')
R=BASE.parent/'sle_three_branch_20261013'
class Safety(Callback):
 def on_before_backward(self,trainer,module,loss):
  if not torch.isfinite(loss).all():raise FloatingPointError('nonfinite reference loss')
 def on_before_optimizer_step(self,trainer,module,optimizer):
  for name,p in module.named_parameters():
   if p.grad is not None and not torch.isfinite(p.grad).all():raise FloatingPointError(name)
 def on_train_batch_end(self,trainer,module,outputs,batch,batch_idx):
  if trainer.global_step==1 or trainer.global_step%100==0:log(f'reference epoch={trainer.current_epoch+1} step={trainer.global_step}')
def split(a,eligible):
 val=[];r=np.random.default_rng(42);eligible_ids=np.flatnonzero(eligible)
 for ids in a.obs.loc[eligible].groupby(['donor','cell_type','cytokine'],observed=True).indices.values():
  ids=eligible_ids[ids]
  if len(ids)>1:val.extend(r.choice(ids,min(len(ids)-1,max(1,round(.05*len(ids)))),replace=False))
 v=np.sort(np.asarray(val,dtype=int));t=np.flatnonzero(eligible & ~np.isin(np.arange(len(a)),v));return [t,v,np.array([],dtype=int)]
def fit(m,out,epochs,indices,is_scanvi,query=False):
 out.mkdir(parents=True,exist_ok=True)
 cp=ModelCheckpoint(dirpath=out/'checkpoints',monitor='elbo_validation',save_top_k=1,save_last=True,filename='best-{epoch:03d}')
 kw=dict(max_epochs=epochs,batch_size=512,accelerator='gpu',devices=1,train_size=.95,validation_size=.05,datasplitter_kwargs={'external_indexing':indices,'num_workers':0},early_stopping=True,early_stopping_patience=15,early_stopping_monitor='elbo_validation',check_val_every_n_epoch=1,enable_progress_bar=False,enable_checkpointing=True,callbacks=[cp,Safety()],logger=CSVLogger(str(out),name='metrics'),gradient_clip_val=10.,precision='32-true',plan_kwargs={'lr':1e-4 if is_scanvi else 1e-3})
 if is_scanvi:
  labels=m.adata.obs['_scvi_labels'].to_numpy()
  known=m.adata.obs['scanvi_label'].astype(str).ne('Unknown').to_numpy()
  assert labels[known].min()>=0 and labels[known].max()<m.n_labels, 'Invalid supervised label codes'
  log(f'Label preflight passed: classes={m.n_labels} supervised_max={labels[known].max()}')
  kw['n_samples_per_label']=None
 if (out/'checkpoints/last.ckpt').exists():kw['ckpt_path']=str(out/'checkpoints/last.ckpt')
 m.train(**kw);assert cp.best_model_path
 state=torch.load(cp.best_model_path,map_location='cpu',weights_only=False)['state_dict']
 m.module.load_state_dict({k.removeprefix('module.'):v for k,v in state.items() if k.startswith('module.')},strict=True)
 assert all(torch.isfinite(v).all() for v in m.module.state_dict().values())
 m.save(out/'model',overwrite=True,save_anndata=False);js(out/'COMPLETE.json',{'best':cp.best_model_path,'train_n':len(indices[0]),'validation_n':len(indices[1]),'query':query});return m

def contiguous_subset(a,mask):
 # Preserve mixed CSR index dtypes and avoid duplicating 80GiB data arrays.
 # The prepared file has contiguous Parse then SLE blocks. Refuse other layouts.
 from scipy import sparse
 ids=np.flatnonzero(mask);assert len(ids) and ids[-1]-ids[0]+1==len(ids)
 left,right=int(ids[0]),int(ids[-1])+1;start,end=int(a.X.indptr[left]),int(a.X.indptr[right])
 x=sparse.csr_matrix((right-left,a.n_vars),dtype=np.float32)
 x.data=a.X.data[start:end];x.indices=a.X.indices[start:end];x.indptr=a.X.indptr[left:right+1].astype(np.int64)-start
 assert x.indptr[-1]==len(x.data)
 return ad.AnnData(x,obs=a.obs.iloc[left:right].copy(),var=a.var.copy())

def main():
 scvi.settings.seed=42;torch.set_float32_matmul_precision('high')
 if (R/'mapping/reference/scanvi/COMPLETE.json').exists():log('Both references already completed');return
 assert shutil.disk_usage(R).free>80*2**30,'Disk below 80GiB safety floor'
 info=json.loads((BASE/'reference/PREPARED.json').read_text());estimated=info['csr_memory_bytes']*2.2+12*2**30
 available=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
 assert estimated<200*2**30 and estimated<available*.6,f'CSR memory budget rejected: {estimated/2**30:.1f}GiB'
 log(f'Loading shared 49GiB fit CSR once, estimated peak {estimated/2**30:.1f}GiB; no new expression file')
 a=ad.read_h5ad(BASE/'reference/fit.h5ad');normalize_csr_indices(a.X)
 parse=a.obs.reference_batch.astype(str).eq('Parse').to_numpy();sle=~parse
 assert a.obs.loc[sle,'analysis_state'].astype(str).eq('Healthy').all()
 assert not a.obs.loc[sle,'cohort'].astype(str).eq('4').any()
 q=contiguous_subset(a,sle);a=contiguous_subset(a,parse);gc.collect()
 parse=np.ones(len(a),dtype=bool);sle=np.zeros(len(a),dtype=bool)
 ref=R/'unadapted/reference';a.obs['reference_batch']='Parse'
 config={'genes':17517,'latent':128,'hidden':256,'layers':2,'scvi_epochs':100,'scanvi_epochs':30,'seed':42,'fit_indices':'Parse eligible only; physically subset from shared storage before registering training data','scvi_lr':.001,'scanvi_lr':.0001,'protocol_sha256':sha(R/'experiment_contract.json')}
 js(ref/'training_contract.json',config)
 scvi.model.SCVI.setup_anndata(a,batch_key='reference_batch',labels_key='scanvi_label')
 ix=split(a,parse);assert not sle[np.r_[ix[0],ix[1]]].any();np.savez(ref/'indices.npz',train=ix[0],validation=ix[1])
 mini=a[np.flatnonzero(parse)[:2]].copy();mini.write_h5ad(ref/'loading_reference.h5ad')
 if (ref/'scanvi/COMPLETE.json').exists():m=scvi.model.SCANVI.load(ref/'scanvi/model',adata=a,accelerator='gpu')
 else:
  if (ref/'scvi/COMPLETE.json').exists():v=scvi.model.SCVI.load(ref/'scvi/model',adata=a,accelerator='gpu')
  else:
   v=scvi.model.SCVI(a,n_hidden=256,n_latent=128,n_layers=2,gene_likelihood='nb',dispersion='gene',use_observed_lib_size=True)
   v=fit(v,ref/'scvi',100,ix,False)
  # scvi-tools leaves an unused Unknown category in its original position.
  # Place it last before SCANVI registers labels; SCVI weights use gene dispersion.
  cats=[x for x in a.obs['scanvi_label'].cat.categories if x!='Unknown']+['Unknown']
  a.obs['scanvi_label']=a.obs['scanvi_label'].cat.reorder_categories(cats)
  m=scvi.model.SCANVI.from_scvi_model(v,labels_key='scanvi_label',unlabeled_category='Unknown')
  js(ref/'scanvi_label_contract.json',{'categories':cats,'reason':'Unused Unknown must be last; preserve all 18 biological labels','reuse_scvi':True})
  m=fit(m,ref/'scanvi',30,ix,True)
 q.obs['reference_batch']='SLE';del a;gc.collect()
 mapped=R/'mapping/reference'
 scvi.model.SCANVI.prepare_query_anndata(q,m)
 mq=scvi.model.SCANVI.load_query_data(q,m,accelerator='gpu',freeze_expression=False,freeze_classifier=True,freeze_batchnorm_encoder=True,freeze_batchnorm_decoder=True,freeze_dropout=True)
 trainable=[name for name,p in mq.module.named_parameters() if p.requires_grad]
 assert any('z_encoder' in s for s in trainable),'No encoder parameters trainable'
 js(mapped/'training_contract.json',{'reference_sha256':sha(ref/'scanvi/model/model.pt'),'healthy_query_cells':len(q),'epochs':15,'lr':.0001,'freeze_expression':False,'trainable':trainable,'shared_encoder_updated':True,'must_reencode_Parse':True,'no_Disease_or_C4_fitting':True})
 mq=fit(mq,mapped/'scanvi',15,split(q,np.ones(len(q),dtype=bool)),True,True)
 q[:2].copy().write_h5ad(mapped/'loading_reference.h5ad');log('PARSE REFERENCE AND MAPPING COMPLETE')
if __name__=='__main__':main()
