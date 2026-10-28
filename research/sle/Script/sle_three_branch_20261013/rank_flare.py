"""Cell-type-specific C3 Flare ranks, fit exposure, and Healthy-donor uncertainty."""
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013')
def main():
 import argparse
 parser=argparse.ArgumentParser();parser.add_argument('--branches',nargs='+',choices=['unadapted','mapping','joint'],default=['unadapted','mapping','joint']);args=parser.parse_args()
 out=R/('flare_comparison' if len(args.branches)==3 else 'flare_partial_'+'_'.join(args.branches));out.mkdir(exist_ok=True);allrows=[]
 so=pd.read_csv(R/'joint/audit/sle_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False,dtype={'cohort':str,'donor':str})
 trained=set(so.loc[so.reference_eligible&so.cell_type.ne('Unknown'),'donor'])
 for branch in args.branches:
  assert (R/branch/'state/sle/COMPLETE.json').exists(), branch
  f=pd.read_csv(R/branch/'state/sle/donor_type_scores.csv',dtype={'cohort':str,'donor':str});f=f[f.cohort.eq('3')&f.target.eq('Flare')&f.donor.ne('ICC_control')].copy();assert len(f)
  f['healthy_exposure']=np.where(f.donor.isin(trained),'fit_seen','heldout_identity');f['branch']=branch;f.to_csv(out/f'{branch}_C3_donor_type.csv',index=False)
  support=so[so.cohort.eq('3')&so.analysis_state.eq('Flare')&so.donor.ne('ICC_control')].groupby('cell_type').donor.nunique()
  for exposure in ['all_healthy','fit_seen','heldout_identity']:
   sub=f if exposure=='all_healthy' else f[f.healthy_exposure.eq(exposure)]
   for ct,g in sub.groupby('cell_type'):
    v=g.pivot(index='donor',columns='cytokine',values='cosine');mean=v.mean();rng=np.random.default_rng(42);boots=[]
    for _ in range(500):boots.append(v.iloc[rng.integers(len(v),size=len(v))].mean().to_numpy())
    lo,hi=np.nanpercentile(boots,[2.5,97.5],axis=0)
    for j,q in enumerate(v.columns):
     h=g[g.cytokine.eq(q)];allrows.append({'branch':branch,'exposure':exposure,'cell_type':ct,'cytokine':q,'cosine':mean[q],'cosine_low':lo[j],'cosine_high':hi[j],'distance_gain':h.distance_gain.mean(),'effect_norm':h.effect_norm.mean(),'n_healthy_donors':len(v),'n_flare_donors':int(support.get(ct,0)),'uncertainty':'Healthy-donor bootstrap only; Flare signature held fixed, not full disease uncertainty'})
 f=pd.DataFrame(allrows);f['rank']=f.groupby(['branch','exposure','cell_type']).cosine.rank(ascending=False,method='min');f.to_csv(out/'C3_Flare_celltype_rankings.csv',index=False)
 # Native latent scores are not comparable across encoders; plot ranks only across branches.
 for ct,g in f[f.exposure.eq('all_healthy')].groupby('cell_type'):
  top=sorted(set(g.loc[g['rank']<=10,'cytokine']));v=g.pivot(index='cytokine',columns='branch',values='rank').reindex(top)
  fig,ax=plt.subplots(figsize=(7,max(5,len(top)*.3)));im=ax.imshow(v,cmap='viridis_r',vmin=1,vmax=90,aspect='auto');ax.set_yticks(range(len(v)),v.index,fontsize=10);ax.set_xticks(range(len(v.columns)),v.columns,fontsize=12);ax.set_title(ct+' | disease-direction ranks\nBranch-native latent sensitivity, not efficacy',fontsize=13);fig.colorbar(im,ax=ax,label='Rank (1 = highest cosine)');fig.tight_layout();fig.savefig(out/('rank_'+ct.replace('/','_').replace(' ','_')+'.png'),dpi=180);plt.close(fig)
 js(out/'COMPLETE.json',{'branches':args.branches,'three_branch_complete':len(args.branches)==3,'exploratory':True,'no_gene_space_comparable_scores':True,'flare_not_used_for_training_or_checkpoint_selection':True,'healthy_train_exposure_reported':True})
if __name__=='__main__':main()
