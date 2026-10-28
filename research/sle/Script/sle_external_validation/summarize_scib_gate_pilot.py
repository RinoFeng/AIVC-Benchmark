#!/usr/bin/env python3
"""Verify and summarize stage-one controls; retain descriptive, non-release status."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='8'
os.environ.setdefault('MPLCONFIGDIR','/tmp/sle_scib_mpl')
import argparse,json
from pathlib import Path
import pandas as pd,numpy as np,anndata as ad,joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from validate_scib_gate_design import choose,batch_asw,donor_centroids,domain_auc

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--outdir',type=Path,required=True);args=ap.parse_args();p=args.outdir
 d=pd.read_csv(p/'hvg_sampling_sensitivity.csv'); assert len(d)==27
 baseline=d[d.method=='unanchored'];cols=['batch_asw_scaled','celltype_asw_scaled','domain_auc_donor_centroids','median_profile_pearson']
 assert all(baseline[c].max()-baseline[c].min()<1e-8 for c in cols)
 a=ad.read_h5ad(p/'hvg_calibration_input.h5ad');obs=a.obs
 for dom in ['SLE','Parse']:
  fit=set(obs.loc[(obs.domain==dom)&(obs.split=='calibration'),'donor']);val=set(obs.loc[(obs.domain==dom)&(obs.split=='validation'),'donor']);assert not fit&val
 scaler,pca=joblib.load(p/'fixed_reference_projection.joblib')
 def embed(ids):return pca.transform(scaler.transform(a.X[ids].toarray()))
 left=choose(obs,'calibration',64,999,'Parse');selected=sorted(obs.iloc[left].donor.unique())[:5];left=left[obs.iloc[left].donor.isin(selected).to_numpy()]
 right=choose(obs,'validation',64,999,'Parse');zl=embed(left);zr=embed(right)
 lm=obs.iloc[left];rm=obs.iloc[right];typ=np.r_[lm.cell_type.astype(str),rm.cell_type.astype(str)];dom=np.r_[np.ones(len(left)),np.zeros(len(right))]
 value={'status':'single_split_descriptive_not_threshold','n_source_donors':len(selected),'n_target_donors':rm.donor.nunique(),'n_source_cells':len(left),'n_target_cells':len(right),'domain_auc_same_pipeline':domain_auc(donor_centroids(zl,lm,'donor','cell_type'),donor_centroids(zr,rm,'donor','cell_type')),'batch_asw_same_pipeline':batch_asw(np.vstack([zl,zr]),typ,dom),'source_donors':list(selected),'target_donors':sorted(rm.donor.unique())}
 (p/'parse_internal_same_pipeline.json').write_text(json.dumps(value,indent=2))
 d.groupby(['cap','method']).mean(numeric_only=True).to_csv(p/'sampling_summary_means.csv')
 stats=['batch_asw_scaled','label_transfer_cell_macro_f1','median_profile_pearson','median_norm_ratio','max_clipping','domain_auc_donor_centroids']
 titles=['Within-type batch ASW (higher better)','Cell-type transfer macro F1','Mean-profile Pearson','Expression norm ratio (target 1)','Clipped fraction (lower better)','Donor-held-out domain AUROC']
 fig,axes=plt.subplots(2,3,figsize=(17,9));colors=['#555555','#0072B2','#D55E00']
 for ax,col,title in zip(axes.flat,stats,titles):
  for method,color in zip(['unanchored','mean_shift_025','diagonal_025'],colors):
   part=d[d.method==method];means=[part.loc[part.cap==cap,col].mean() for cap in [64,256,0]]
   ax.plot(range(3),means,'o-',color=color,label=method)
   for i,cap in enumerate([64,256,0]):ax.scatter(np.full(3,i)+np.linspace(-.04,.04,3),part.loc[part.cap==cap,col],color=color,s=20,alpha=.5)
  ax.set_title(title,fontsize=13);ax.set_xticks(range(3),['64','256','All available']);ax.set_xlabel('Calibration cap per donor / cell type');ax.grid(alpha=.2)
  if col=='domain_auc_donor_centroids':
   ax.set_ylim(.5,1.01);ax.set_yticks([.5,.6,.7,.8,.9,1.0])
  if col=='median_norm_ratio':
   ax.axhline(1,color='#888888',linestyle='--');ax.set_ylim(.95,2.15)
 handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='upper center',ncol=3,bbox_to_anchor=(.5,.98),fontsize=12)
 fig.suptitle('Stage 1: fixed donors, fixed validation cells, donor-balanced calibration',fontsize=17,y=1.03);fig.tight_layout(rect=[0,0,1,.93]);fig.savefig(p/'hvg_sampling_sensitivity.png',dpi=180,bbox_inches='tight');fig.savefig(p/'hvg_sampling_sensitivity.pdf',bbox_inches='tight');plt.close(fig)
 (p/'verification.json').write_text(json.dumps({'status':'passed','rows':len(d),'checks':['27 planned method/cap/seed combinations','unanchored invariant across caps and seeds','global calibration-validation donor disjoint in both domains'],'not_done':['multicohort fitting','State prediction','SE full-cell refit','new hard gate threshold calibration']},indent=2))
 print(json.dumps(value,indent=2))
if __name__=='__main__':main()
