"""Same-classifier Parse internal donor-partition reference; descriptive, not a cutoff."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='8'
import numpy as np,pandas as pd
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from validate_multicohort_se_biology import R,O,T,sample
p=pd.read_csv(R/'parse_pbs_manifest.csv');x=np.load(R/'parse_pbs_x_state.npy',mmap_mode='r')
o,z=sample(p[p.mapped_cell_type.isin(T)],x)
rows=[];donors=sorted(o.donor.unique())
for seed in [42,43,44]:
 target=set(np.random.default_rng(seed).permutation(donors)[:4])
 for ct in T:
  mask=o.mapped_cell_type.eq(ct);xx=z[mask];g=o.loc[mask,'donor'].to_numpy();y=np.isin(g,list(target)).astype(int);pred=np.zeros(len(y))
  for tr,te in StratifiedGroupKFold(2,shuffle=True,random_state=42).split(xx,y,g):
   if len(np.unique(y[tr]))<2 or len(np.unique(y[te]))<2:raise ValueError('Single domain in fold')
   pipe=make_pipeline(StandardScaler(),LogisticRegression(C=.1,class_weight='balanced',max_iter=500,solver='liblinear',random_state=42)).fit(xx[tr],y[tr]);pred[te]=pipe.predict_proba(xx[te])[:,1]
  rows.append(dict(seed=seed,cell_type=ct,auc=roc_auc_score(y,pred),target_donors=','.join(sorted(target))))
 pd.DataFrame(rows).to_csv(O/'parse_internal_domain_reference.csv',index=False)
print(pd.DataFrame(rows).groupby('seed').auc.mean())
