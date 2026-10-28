"""Full supported C3 Healthy prediction; C3 Flare scoring in frozen SE biological coordinates."""
from common import *
import torch
import runtime as p
from predict_parse import infer

def main():
 out=ROOT/'sle_c3';out.mkdir(exist_ok=True)
 if (out/'COMPLETE.json').exists():return
 assert (ROOT/'PARSE_TEST_COMPLETE.json').exists() and (R/'flare/COMPLETE.json').exists()
 m,c,_,_=p.load();pl=c['cytokines'];cl=c['cell_types'];pbs=pl.index('PBS')
 contract={'checkpoint':sha(ROOT/'best.pt'),'adapter':sha(R/'adapter.npz'),'branch':BRANCH,'input_cell_cap':None,'set_max':512,'seed':42,'scores':'raw frozen SE biological2048; no dataset10 in scores','fit_disease':False}
 if (out/'contract.json').exists():assert json.loads((out/'contract.json').read_text())==contract
 else:js(out/'contract.json',contract)
 o=pd.read_csv(R/'sle_metadata.tsv.gz',sep='\t',dtype={'cohort':str,'donor':str});z=np.load(OLD/'sle_all_healthy_x_state.npy',mmap_mode='r');o=o[o.cohort.eq('3')&o.adapter_supported&o.donor.ne('ICC_control')]
 fo=pd.read_csv(R/'flare/metadata.tsv.gz',sep='\t',dtype={'cohort':str,'donor':str});fz=np.load(R/'flare/latent.npy',mmap_mode='r')
 def values(x,ct):return transform(x,np.repeat(ct,len(x))) if BRANCH=='diagonal' else np.asarray(x)
 sig={};support=[]
 for ct in sorted(o.cell_type.unique()):
  h=[values(z[g.latent_row.to_numpy()],ct)[:,:2048].mean(0,dtype='float64') for _,g in o[o.cell_type.eq(ct)].groupby('donor')]
  f=[values(fz[g.index],ct)[:,:2048].mean(0,dtype='float64') for _,g in fo[fo.cell_type.eq(ct)].groupby('donor')]
  if not f:continue
  sig[ct]=np.mean(f,0)-np.mean(h,0);support.append(dict(cell_type=ct,n_healthy_donors=len(h),n_flare_donors=len(f)))
 pd.DataFrame(support).to_csv(out/'signature_support.csv',index=False)
 rows=[]
 adapter=np.load(R/'adapter.npz');lookup={t:i for i,t in enumerate(adapter['cell_types'])}
 for j,((d,ct),g) in enumerate(o.groupby(['donor','cell_type'],sort=True)):
  if ct not in sig:continue
  dest=out/f'context_{j:04d}.npz'
  if dest.exists():
   q=np.load(dest);assert list(q['identity'])==[d,ct];delta=q['delta']
  else:
   x=values(z[g.latent_row.to_numpy()],ct);v=infer(m,x,ct,pl,cl);delta=(v-v[pbs]).astype('float32');np.savez_compressed(dest,delta=delta.astype('float32'),identity=np.asarray([d,ct]))
  for k,q in enumerate(pl):
   if q=='PBS':continue
   factor=(1+.25*(adapter['scale'][lookup[ct]]-1)) if BRANCH=='diagonal' else np.ones(2048)
   raw_scores=p.scores(sig[ct]/factor,delta[k,:2048]/factor)
   rows.append(dict(donor=d,cell_type=ct,cytokine=q,n_controls=len(g),healthy_fit_seen=bool(g.reference_eligible.any()),**p.scores(sig[ct],delta[k,:2048]),**{key+'_original_SE':val for key,val in raw_scores.items()}))
  log(f'C3 90cytokine prediction {j+1}: {d} {ct} cells={len(g)}')
 f=pd.DataFrame(rows);f.to_csv(out/'donor_type_scores.csv',index=False)
 avg=f.groupby(['cell_type','cytokine'])[['cosine','distance_gain','effect_norm','cosine_original_SE','distance_gain_original_SE','effect_norm_original_SE']].mean().reset_index();avg['rank']=avg.groupby('cell_type').cosine.rank(ascending=False,method='min');avg['rank_original_SE']=avg.groupby('cell_type').cosine_original_SE.rank(ascending=False,method='min');avg.to_csv(out/'rankings.csv',index=False)
 js(out/'COMPLETE.json',{'exploratory':True,'scientific_gate_pass':False,'healthy_all_available_cells':True,'cohort':'C3','supported_types':sorted(sig),'prediction_contexts':len(f[['donor','cell_type']].drop_duplicates()),'ranking_not_gene_expression':True})
if __name__=='__main__':main()
