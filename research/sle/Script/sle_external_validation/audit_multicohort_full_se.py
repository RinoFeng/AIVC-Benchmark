from pathlib import Path
import json,numpy as np,pandas as pd
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907')
O=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/multicohort_full_se_review_20260909');O.mkdir(exist_ok=True)
s=pd.read_csv(R/'sle_all_healthy_manifest.csv',index_col=0);p=pd.read_csv(R/'parse_pbs_manifest.csv');m=pd.read_csv(R/'umap_fixed_manifest.csv')
checks={}
for name,expected in [('sle_all_healthy_x_state.npy',(len(s),2058)),('parse_pbs_x_state.npy',(len(p),2058))]:
 x=np.load(R/name,mmap_mode='r');assert x.shape==expected
 for a in range(0,len(x),4096):assert np.isfinite(x[a:a+4096]).all()
 checks[name]={'shape':list(x.shape),'all_values_finite':True}
assert s.donor.nunique()==99 and len(s)==486418
assert set(s.disease)=={'normal'}
contract=json.loads((Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/scib_gate_review_20260907')/'multi_cohort_candidate_contract.json').read_text())
cal=set(contract['calibration_donors']);excluded=set(contract['c4_excluded_globally'])|set(contract['c2_tuning_validation_excluded_globally']);assert not cal&excluded
m['cohort']=m.cohort.astype(str)
held=(m.role=='validation')|((m.role=='external')&(m.cohort=='4'))
for branch in ['Unanchored','C2_only','Multi_cohort']:
 for subset,n in [('all_donors',len(m)),('heldout_only',int(held.sum()))]:
  a=np.load(R/f'{branch}_{subset}_umap.npy');assert a.shape==(n,2) and np.isfinite(a).all()
  for ext in ['png','pdf']:assert (R/f'figures/{branch}_{subset}.{ext}').stat().st_size>0
checks['donor_split']='calibration donors disjoint from tuning/validation/C4 IDs'
checks['plot_cells']=len(m);checks['heldout_plot_cells']=int(held.sum())
(O/'integrity_checks.json').write_text(json.dumps(checks,indent=2))
summary=m.groupby(['domain','role','cohort']).agg(cells=('donor','size'),donors=('donor','nunique')).reset_index();summary.to_csv(O/'display_counts.csv',index=False)
fit=pd.read_csv(R/'adapter_fit_counts.csv');fit.to_csv(O/'adapter_fit_counts.csv',index=False)
# Descriptive distances in one frozen Parse-calibration PCA, not UMAP distances or a gate.
rows=[]
for branch in ['Unanchored','C2_only','Multi_cohort']:
 z=np.load(R/f'{branch}_fixed_display_pca.npy')
 for cohort in ['2','4']:
  role='validation' if cohort=='2' else 'external'
  for ct in sorted(m.mapped_cell_type.unique()):
   ref=(m.domain=='Parse PBS')&(m.role=='validation')&(m.mapped_cell_type==ct)
   target=(m.domain=='SLE Healthy')&(m.role==role)&(m.cohort==cohort)&(m.mapped_cell_type==ct)
   def centroid(mask):
    return np.mean([z[g.index].mean(0) for _,g in m.loc[mask].groupby('donor')],axis=0)
   if not target.any() or not ref.any():continue
   rows.append(dict(branch=branch,cohort=cohort,cell_type=ct,n_sle_donors=m.loc[target,'donor'].nunique(),centroid_distance=float(np.linalg.norm(centroid(target)-centroid(ref)))))
dist=pd.DataFrame(rows);dist.to_csv(O/'heldout_centroid_distances_fixed_pca.csv',index=False)
print(json.dumps(checks,indent=2));print(summary.to_string(index=False));print(fit.groupby('branch').n_cells.sum());print(dist.groupby(['branch','cohort']).centroid_distance.median())
