"""Small real-data engineering checks, not performance estimates or formal training."""
from pathlib import Path
import os,sys,json,traceback,time
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',CUDA_VISIBLE_DEVICES='',WANDB_MODE='disabled')
import numpy as np,pandas as pd,torch,anndata as ad
R=Path(__file__).resolve().parents[2];O=R/'deployment_20261019';B=R.parent/'cytokine_combinations_20261008'
torch.set_num_threads(2);torch.manual_seed(42);rng=np.random.default_rng(42)
name=sys.argv[1]
def save(d):
 d.update(scope='engineering only: one PBMC context, 128 cells/arm cap, 512 train-selected genes; not performance',model=name)
 (O/'results'/f'{name}_pbmc_smoke.json').write_text(json.dumps(d,indent=2,default=str))
try:
 cache=O/'results/pbmc_engineering_input.npz'
 if not cache.exists():
  meta=pd.read_csv(B/'audit/full_validated/canonical_metadata.tsv.gz',sep='\t',index_col=0)
  meta['context']=meta.batch.astype(str)+'|'+meta.cell_type.astype(str)
  arms=['Nostimulation','IFNb','IL-6'];counts=meta.groupby(['context','condition']).size().unstack(fill_value=0)
  context=counts[arms].min(axis=1).idxmax();rows=[]
  for arm in arms:
   ix=np.flatnonzero(meta.context.eq(context)&meta.condition.eq(arm));rows.extend(rng.choice(ix,min(128,len(ix)),replace=False))
  rows=np.array(sorted(rows));a=ad.read_h5ad(B/'raw/Integrated_raw.h5ad',backed='r');x=a.X[rows].toarray().astype('float32');a.file.close()
  assert np.isfinite(x).all() and x.min()>=0 and np.allclose(x,np.round(x))
  xx=np.log1p(10000*x/x.sum(1,keepdims=True));genes=np.argsort(xx.var(0))[-512:];x=x[:,genes];xx=xx[:,genes];cond=meta.iloc[rows].condition.to_numpy()
  d=np.stack([cond=='IFNb',cond=='IL-6'],1).astype('float32');np.savez_compressed(cache,counts=x,normalized=xx,D=d,source_rows=rows,gene_columns=genes)
  (O/'results/pbmc_input_contract.json').write_text(json.dumps({'context':context,'arms':arms,'heldout_combination':'IFNb+IL-6','cells':len(rows),'genes':512,'selection':'variance of train-only log-normalized subset; engineering only','seed':42},indent=2))
 z=np.load(cache);x=torch.tensor(z['counts']);y=torch.tensor(z['normalized']);d=torch.tensor(z['D']);ctrl=np.flatnonzero(z['D'].sum(1)==0)[:16]
 model_dir={'SAMS_VAE':'SAMS_VAE','scDisInFact':'scDisInFact','CODEX':'CODEX'}[name];sys.path.insert(0,str(R/'models'/model_dir));losses=[];checks={}
 if name=='SAMS_VAE':
  from sams_vae.models.sams_vae.model import SAMSVAEModel
  from sams_vae.models.sams_vae.guides.correlated_normal_guide import SAMSVAECorrelatedNormalGuide
  from sams_vae.models.sams_vae.loss_module import SAMSVAE_ELBOLossModule
  from sams_vae.data.utils.perturbation_datamodule import ObservationNormalizationStatistics
  stats=ObservationNormalizationStatistics(log_x_mean=torch.log1p(x).mean(0),log_x_std=torch.log1p(x).std(0).clamp_min(.01))
  m=SAMSVAEModel(200,2,512,.01,1,'library_nb',2,400)
  guide=SAMSVAECorrelatedNormalGuide(200,2,512,2,400,'log_standardize',4,400,stats)
  lossmod=SAMSVAE_ELBOLossModule(m,guide);opt=torch.optim.Adam(lossmod.parameters(),lr=3e-4)
  before=next(m.parameters()).detach().clone()
  for step in range(5):
   ix=torch.randperm(len(x))[:64];loss,_=lossmod.loss(x[ix],d[ix],d.sum(0),{'library_size':x[ix].sum(1)},n_particles=2);assert torch.isfinite(loss);opt.zero_grad();loss.backward();torch.nn.utils.clip_grad_norm_(lossmod.parameters(),100);opt.step();losses.append(float(loss.detach()))
  m.eval();guide.eval()
  with torch.no_grad():
   _,latent=guide(x[ctrl],d[ctrl],n_particles=1);latent['library_size']=x[ctrl].sum(1);dist,_=m(torch.ones((len(ctrl),2)),latent);pred=dist['p_x'].mean[0]
  checks['optimizer_changed_decoder']=not torch.equal(before,next(m.parameters()).detach());params=sum(p.numel() for p in lossmod.parameters());torch.save(lossmod.state_dict(),O/'results/SAMS_VAE_engineering_state.pt')
 elif name=='scDisInFact':
  from scDisInFact import create_scdisinfact_dataset,scdisinfact
  meta=pd.DataFrame({'A':np.where(d[:,0].numpy()>0,'on','off'),'B':np.where(d[:,1].numpy()>0,'on','off'),'batch':'one_context'})
  data=create_scdisinfact_dataset(x.numpy(),meta,condition_key=['A','B'],batch_key='batch')
  m=scdisinfact(data,Ks=[8,4,4],batch_size=64,interval=1,lr=5e-4,device=torch.device('cpu'),seed=42)
  before=next(m.parameters()).detach().clone();m.train_model(nepochs=1);m.eval();pred=torch.tensor(m.predict_counts(x[ctrl].numpy(),meta.iloc[ctrl].astype(object).copy(),condition_keys=['A','B'],batch_key='batch',predict_conds=['on','on']))
  checks['optimizer_changed_parameters']=not torch.equal(before,next(m.parameters()).detach());params=sum(p.numel() for p in m.parameters());torch.save(m.state_dict(),O/'results/scDisInFact_engineering_state.pt')
 else:
  from codex.CODEX_reconstruction import CODEXReconstruction
  m=CODEXReconstruction(512,[1024,512,256],num_treatments=2,dropout=.2);opt=torch.optim.Adam(m.parameters(),lr=.001,weight_decay=1e-7)
  t=torch.zeros((len(d),2));t[:,0]=d[:,0];t[:,1]=d[:,1]*2
  before=next(m.parameters()).detach().clone()
  for step in range(5):
   ix=torch.randperm(len(y))[:64];out=m(y[ix],t[ix]);loss=torch.nn.functional.gaussian_nll_loss(out[:,:512],y[ix],out[:,512:]);assert torch.isfinite(loss);opt.zero_grad();loss.backward();opt.step();losses.append(float(loss.detach()))
  m.eval()
  with torch.no_grad():
   treated=torch.tensor([[1.,2.]]).repeat(len(ctrl),1);out=m(y[ctrl],treated);pred=out[:,:512];swap=m(y[ctrl],treated.flip(1));checks['AB_BA_equal']=bool(torch.allclose(out,swap,atol=1e-6));single=m(y[ctrl[:1]],treated[:1]);batched=m(y[ctrl[:1]].repeat(2,1),treated[:1].repeat(2,1))[:1];checks['singleton_batch_invariant']=bool(torch.allclose(single,batched,atol=1e-5))
  checks['optimizer_changed_parameters']=not torch.equal(before,next(m.parameters()).detach());params=sum(p.numel() for p in m.parameters());torch.save(m.state_dict(),O/'results/CODEX_engineering_state.pt')
 assert pred.shape==(16,512) and torch.isfinite(pred).all();assert all(v for k,v in checks.items() if k.startswith('optimizer'))
 np.save(O/'results'/f'{name}_pred_engineering.npy',pred.detach().numpy())
 status='train_predict_passed_with_issue' if False in checks.values() else 'train_predict_passed'
 save(dict(status=status,parameter_count=params,prediction_shape=list(pred.shape),loss=losses,checks=checks,device='cpu'));print(name,status,flush=True)
except Exception:
 save(dict(status='failed',traceback=traceback.format_exc()));raise
