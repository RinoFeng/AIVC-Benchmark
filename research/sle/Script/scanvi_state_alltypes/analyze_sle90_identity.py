"""Identity sensitivity: exclude control/pool/unknown IDs from BOTH sides of scoring."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008');S=R/'state/sle';A=S/'analysis'
o=pd.read_csv(R/'audit/sle_metadata.tsv.gz',sep='\t',index_col=0,dtype={'donor':str,'cohort':str},keep_default_na=False).reset_index(drop=True)
m=pd.read_csv(S/'prediction_manifest.csv',dtype={'donor':str,'cohort':str});z=np.load(R/'encoded/sle_latent.npy',mmap_mode='r');v=np.load(S/'predicted_deltas.npz');d=v['delta'];pl=list(v['cytokines']);sc=np.load(R/'state/scaler.npz')
def valid(s):return ~s.str.contains('ICC|pool|unknown',case=False,regex=True)&~s.isin(['NA','nan',''])
bad=m[~valid(m.donor)];bad.to_csv(A/'identity_flagged_controls.csv',index=False)
obs=o[valid(o.donor)&o.cell_type.isin(m.cell_type.unique())];rows=[]
for (co,ct),g in obs.groupby(['cohort','cell_type']):
 means={}
 for state in ['Healthy','Managed','Flare']:
  arr=[(np.asarray(z[h.index],dtype='float64').mean(0)-sc['mean'])/sc['scale'] for _,h in g[g.analysis_state.eq(state)].groupby('donor')]
  if arr:means[state]=np.mean(arr,axis=0)
 if 'Healthy' not in means:continue
 for target in ['Managed','Flare']:
  if target not in means:continue
  t=means[target]-means['Healthy'];n=np.linalg.norm(t)
  for j,r in m[valid(m.donor)&m.cohort.eq(co)&m.cell_type.eq(ct)].iterrows():
   for k,q in enumerate(pl):
    if q=='PBS':continue
    p=d[j,k];pn=np.linalg.norm(p)
    rows.append(dict(cohort=co,cell_type=ct,target=target,donor=r.donor,cytokine=q,cosine=t@p/n/pn if n*pn>0 else np.nan,distance_gain=1-np.linalg.norm(t-p)/n if n else np.nan))
f=pd.DataFrame(rows);rank=f.groupby(['cohort','target','cell_type','cytokine'])[['cosine','distance_gain']].mean().groupby(['cohort','target','cytokine']).mean().reset_index();rank.to_csv(A/'rankings_identity_valid_only.csv',index=False)
orig=pd.read_csv(S/'rankings.csv',dtype={'cohort':str});out=[]
for (co,t),g in rank.groupby(['cohort','target']):
 q=g.merge(orig[orig.cohort.eq(co)&orig.target.eq(t)],on='cytokine',suffixes=('_valid','_all'));out.append(dict(cohort=co,target=t,spearman=q.cosine_valid.corr(q.cosine_all,method='spearman'),top3=', '.join(g.nlargest(3,'cosine').cytokine),positive_gain=int((g.distance_gain>0).sum())))
pd.DataFrame(out).to_csv(A/'identity_sensitivity_summary.csv',index=False)
result={'flagged_donor_labels':bad.donor.unique().tolist(),'flagged_cells':int(bad.n_controls.sum()),'flagged_contexts':len(bad),'valid_donor_labels':m[valid(m.donor)].donor.nunique(),'interpretation':'exact normalized IDs, not a complete identity crosswalk','rankings':out};(A/'identity_audit.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps(result,ensure_ascii=False,indent=2))
