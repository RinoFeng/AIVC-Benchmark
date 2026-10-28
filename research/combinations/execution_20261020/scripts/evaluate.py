"""Same expression/PCA contract for all models; paired per-condition comparisons."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np,pandas as pd,joblib
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr,mannwhitneyu,wasserstein_distance
from statsmodels.stats.multitest import multipletests
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--dataset',required=True);p.add_argument('--run',required=True);a=p.parse_args();out=Path(a.run);O=ROOT/a.dataset
assert (out/'PREDICT_COMPLETE.json').exists()
c=json.loads((O/'shared/READY.json').read_text());Y=np.load(O/'shared/expression.npy',mmap_mode='r');obs=pd.read_csv(O/'shared/obs.tsv',sep='\t',index_col=0);pca=joblib.load(O/'shared/pca.joblib');manifest=pd.read_csv(out/'prediction_manifest.csv');rows=[];trainids=np.load(O/'shared'/out.name/'indices.npz')['train'];trainmask=np.isin(np.arange(len(obs)),trainids)
def cos(a,b):
 n=np.linalg.norm(a)*np.linalg.norm(b);return float(a@b/n) if n>1e-10 else np.nan
def rmse(a,b):return float(np.sqrt(np.mean((a-b)**2)))
def de(t,ctrl):
 p=mannwhitneyu(t,ctrl,axis=0,method='asymptotic').pvalue
 return multipletests(p,method='fdr_bh')[1]<.05
for _,r in manifest.iterrows():
 z=np.load(out/r.file);pair=r.pair;ctx=r.context;arms=['Nostimulation',*pair.split('+'),pair];ix={s:np.flatnonzero((obs.context==ctx)&(obs.condition==s)&(True if s==pair else trainmask)) for s in arms};nr={s:len(i) for s,i in ix.items()};pred=z[pair]
 assert nr[pair]>0 and nr['Nostimulation']>0
 mu={s:np.asarray(Y[i]).mean(0) for s,i in ix.items() if len(i)};ctrl=mu['Nostimulation'];d=mu[pair]-ctrl;dp=pred.mean(0)-ctrl
 rec=dict(pair=pair,context=ctx,n_control=nr['Nostimulation'],n_A=nr[arms[1]],n_B=nr[arms[2]],n_real=nr[pair],n_pred=len(pred),coverage='missing_arm' if min(nr.values())==0 else 'low_cell' if min(nr.values())<20 else 'four_arms_ge20',delta_cosine=cos(dp,d),delta_rmse=rmse(dp,d),delta_spearman=float(spearmanr(dp,d).statistic),real_delta_norm=float(np.linalg.norm(d)),pred_negative_fraction=float((pred<0).mean()),identity_rmse=rmse(d,np.zeros_like(d)))
 for k in [100,500]:
  realtop=np.argsort(-np.abs(d),kind='stable')[:k];ptop=np.argsort(-np.abs(dp),kind='stable')[:k];shared=np.intersect1d(realtop,ptop);rec[f'signed_effect_recovery_at_{k}']=float(np.sum(np.sign(d[shared])==np.sign(dp[shared]))/k)
 if min(nr.values())>0:
  da=mu[arms[1]]-ctrl;db=mu[arms[2]]-ctrl;ir=d-da-db;im=z[pair].mean(0)-z[arms[1]].mean(0)-z[arms[2]].mean(0)+ctrl;io=dp-da-db
  rec.update(additive_rmse=rmse(da+db,d),A_only_rmse=rmse(da,d),B_only_rmse=rmse(db,d),interaction_real_norm=float(np.linalg.norm(ir)),interaction_model_intrinsic_rmse=rmse(im,ir),interaction_model_intrinsic_cosine=cos(im,ir),interaction_oracle_reference_rmse=rmse(io,ir),interaction_oracle_reference_cosine=cos(io,ir),zero_interaction_rmse=rmse(np.zeros_like(ir),ir))
  rec['gain_absolute_vs_additive']=rec['additive_rmse']-rec['delta_rmse'];rec['gain_relative_vs_additive']=1-rec['delta_rmse']/rec['additive_rmse'] if rec['additive_rmse']>1e-8 else np.nan
 seed=int(hashlib.sha256((pair+'|'+ctx).encode()).hexdigest()[:8],16);rng=np.random.default_rng(seed);n=min(500,len(pred),nr[pair]);pr=pred[rng.choice(len(pred),n,False)];rr=np.array(Y[rng.choice(ix[pair],n,False)]);P=pca.transform(pr);Q=pca.transform(rr);pq=cdist(P,Q);pp=cdist(P,P);qq=cdist(Q,Q)
 rec['energy_pca_biased']=float(2*pq.mean()-pp.mean()-qq.mean());g=c['gamma'];rec['mmd_pca_biased']=float(np.exp(-g*pp**2).mean()+np.exp(-g*qq**2).mean()-2*np.exp(-g*pq**2).mean())
 # Directions are identical across models and all groups.
 dirs=np.random.default_rng(42).normal(size=(100,64));dirs/=np.linalg.norm(dirs,axis=0);u=P@dirs;v=Q@dirs;rec['sliced_wasserstein_pca']=float(np.mean([wasserstein_distance(u[:,i],v[:,i]) for i in range(64)]))
 n=min(500,len(pred),nr[pair],nr['Nostimulation']);rec['de_n_per_arm']=n;de_rows=[]
 if n>=20:
  for rep in range(3):
   rng=np.random.default_rng(seed+rep);rc=np.array(Y[rng.choice(ix['Nostimulation'],n,False)]);rt=np.array(Y[rng.choice(ix[pair],n,False)]);pt=pred[rng.choice(len(pred),n,False)];dr=de(rt,rc);dd=de(pt,rc);inter=int((dr&dd).sum());precision=inter/int(dd.sum()) if dd.sum() else np.nan;recall=inter/int(dr.sum()) if dr.sum() else np.nan
   de_rows.append(dict(real_deg=int(dr.sum()),pred_deg=int(dd.sum()),deg_precision=precision,deg_recall=recall,deg_f1=2*inter/(int(dd.sum())+int(dr.sum())) if dd.sum()+dr.sum() else np.nan))
  for key in de_rows[0]:rec[key]=float(np.mean([i[key] for i in de_rows]))
 rows.append(rec);pd.DataFrame(rows).to_csv(out/'metrics.csv',index=False);print(pair,ctx,rec['coverage'],flush=True)
(out/'EVAL_COMPLETE.json').write_text(json.dumps({'groups':len(rows),'gene_hash':c['gene_hash'],'DE':'3 repeated equal-cell Mann-Whitney asymptotic BH FDR0.05; no FC cutoff; n>=20; not native cell-eval','effect_recovery':'absolute mean-log-expression delta ranking, NOT logFC DEG ranking','distribution':'500 balanced cap, biased energy/MMD; shared PCA/gamma;64 fixed SW projections','aggregation':'per context rows; no cell-independent biological inference'},indent=2))
