"""Exploratory full-Healthy-cell 90-cytokine screen; no disease-based selection."""
import numpy as np,pandas as pd,torch
import common as ac
from state_common import *
import runtime as p
from predict_parse import infer

def main():
 assert (ROOT/'PARSE_TEST_COMPLETE.json').exists(),'Complete internal held-out evaluation first'
 out=ROOT/'sle';out.mkdir(exist_ok=True);m,c,mu,sd=p.load();pl=c['cytokines'];cl=c['cell_types'];pbs=pl.index('PBS')
 o=ac.metadata('sle').reset_index(drop=True);z=np.load(ac.ROOT/'encoded/sle_latent.npy',mmap_mode='r')
 assert len(z)==len(o) and len(pl)==91 and len(set(pl))==91
 run_contract={'checkpoint_sha256':ac.sha(ROOT/'best.pt'),'scaler_sha256':ac.sha(ROOT/'scaler.npz'),'reference_sha256':ac.sha(ac.ROOT/'reference/scanvi/model/model.pt'),'metadata_sha256':ac.sha(ac.ROOT/'audit/sle_metadata.tsv.gz'),'checkpoint_step':c['step'],'seed':42,'set_max':512,'healthy_cell_cap':None,'cytokines':pl,'cell_types':cl,'fit_disease':False,'status':'exploratory; inspect newly generated Parse evaluation; no assumed superiority'}
 contract_file=out/'prediction_contract.json'
 if contract_file.exists():assert json.loads(contract_file.read_text())==run_contract,'Prediction cache contract mismatch'
 else:
  assert not list(out.glob('context_*.npz')),'Unversioned cache requires audit'
  js(contract_file,run_contract)
 used=o.cell_type.isin(cl)&o.donor.ne('ICC_control');o.loc[~used].groupby(['cohort','analysis_state','original_cell_type','mapping_status'],observed=True).size().rename('n_cells').to_csv(out/'not_predicted_ambiguous_types.csv')
 # Patient-level means are the independent units in observational disease signatures.
 signatures={};signature_rows=[]
 for (co,ct),g in o.loc[used].groupby(['cohort','cell_type'],observed=True):
  means={}
  for state in ['Healthy','Managed','Flare']:
   v=[(np.asarray(z[h.index],dtype='float64').mean(0)-mu)/sd for _,h in g[g.analysis_state.eq(state)].groupby('donor')]
   if v:means[state]=np.mean(v,axis=0)
  for target in ['Managed','Flare']:
   if 'Healthy' in means and target in means:
    signatures[(co,ct,target)]=means[target]-means['Healthy'];signature_rows.append({'cohort':co,'cell_type':ct,'target':target,'n_healthy_donors':g.loc[g.analysis_state.eq('Healthy'),'donor'].nunique(),'n_target_donors':g.loc[g.analysis_state.eq(target),'donor'].nunique()})
 pd.DataFrame(signature_rows).to_csv(out/'disease_signature_support.csv',index=False)
 rows=[];manifest=[];delta=[]
 for j,((co,d,ct),g) in enumerate(o.loc[used&o.analysis_state.eq('Healthy')].groupby(['cohort','donor','cell_type'],observed=True)):
  cache=out/f'context_{j:04d}.npz'
  if cache.exists():
   saved=np.load(cache);assert list(saved['identity'])==[co,d,ct];v=saved['delta']
  else:
   x=(np.asarray(z[g.index])-mu)/sd;means=infer(m,x,ct,pl,cl);v=means-means[pbs]
   tmp=cache.with_suffix('.tmp.npz');np.savez_compressed(tmp,delta=v,identity=np.asarray([co,d,ct]));tmp.replace(cache)
  assert v.shape==(len(pl),128) and np.isfinite(v).all()
  delta.append(v);manifest.append({'cohort':co,'donor':d,'cell_type':ct,'n_controls':len(g)})
  for target in ['Managed','Flare']:
   key=(co,ct,target)
   if key not in signatures:continue
   for k,q in enumerate(pl):
    if q!='PBS':rows.append({'cohort':co,'donor':d,'cell_type':ct,'target':target,'cytokine':q,**p.scores(signatures[key],v[k])})
  log(f'SLE all-control prediction {j+1}: C{co} {d} {ct} n={len(g)}')
 f=pd.DataFrame(rows);f.to_csv(out/'donor_type_scores.csv',index=False)
 rank=f.groupby(['cohort','target','cytokine','cell_type'])[['cosine','distance_gain','effect_norm']].mean().groupby(['cohort','target','cytokine']).mean().reset_index();rank['disease_mimic_rank']=rank.groupby(['cohort','target']).cosine.rank(ascending=False,method='min');rank.to_csv(out/'rankings.csv',index=False)
 pd.DataFrame(manifest).to_csv(out/'prediction_manifest.csv',index=False);np.savez_compressed(out/'predicted_deltas.npz',delta=np.asarray(delta),cytokines=np.asarray(pl))
 js(out/'COMPLETE.json',{'healthy_cell_cap':None,'ambiguous_types_predicted':False,'checkpoint_step':c['step'],'scientific_status':'exploratory; internal prediction is not independent external perturbation validation','C4_previously_examined':True,'ranking':'cohort-specific target-minus-Healthy latent cosine, donor macro within type then type macro; different cohort type support must be checked'})
if __name__=='__main__':main()
