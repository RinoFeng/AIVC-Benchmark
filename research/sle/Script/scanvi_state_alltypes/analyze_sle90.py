"""Audit frozen all-type SLE predictions; aggregate without model/adapter selection."""
from pathlib import Path
import json, hashlib, datetime
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008')
S=R/'state/sle'; O=S/'analysis'; O.mkdir(exist_ok=True,parents=True)
assert (S/'COMPLETE.json').exists()
F=pd.read_csv(S/'donor_type_scores.csv',dtype={'donor':str,'cohort':str})
M=pd.read_csv(S/'prediction_manifest.csv',dtype={'donor':str,'cohort':str})
SUP=pd.read_csv(S/'disease_signature_support.csv',dtype={'cohort':str})
META=pd.read_csv(R/'audit/sle_metadata.tsv.gz',sep='\t',index_col=0,dtype={'donor':str,'cohort':str},keep_default_na=False).reset_index(drop=True)
C=json.loads((S/'prediction_contract.json').read_text())
Z=np.load(R/'encoded/sle_latent.npy',mmap_mode='r');SC=np.load(R/'state/scaler.npz')
A=np.load(S/'predicted_deltas.npz');D=A['delta'];PERT=list(A['cytokines'])
expected=META[META.analysis_state.eq('Healthy') & META.cell_type.isin(C['cell_types'])]
counts=expected.groupby(['cohort','donor','cell_type']).size()
assert M.set_index(['cohort','donor','cell_type']).n_controls.sort_index().equals(counts.sort_index().rename('n_controls'))
assert D.shape==(len(M),91,128) and np.isfinite(D).all()
assert np.allclose(D[:,PERT.index('PBS')],0)
assert not F.duplicated(['cohort','target','donor','cell_type','cytokine']).any()
assert F.groupby(['cohort','target','donor','cell_type']).cytokine.nunique().eq(90).all()
# Attach the observed norm and reverse-direction gain from the SAME signature.
signatures={}
for (co,ct),g in META[META.cell_type.isin(C['cell_types'])].groupby(['cohort','cell_type']):
 means={}
 for st in ['Healthy','Managed','Flare']:
  vs=[(np.asarray(Z[h.index],dtype=np.float64).mean(0)-SC['mean'])/SC['scale'] for _,h in g[g.analysis_state.eq(st)].groupby('donor')]
  if vs:means[st]=np.mean(vs,axis=0)
 for target in ['Managed','Flare']:
  if target in means and 'Healthy' in means:signatures[(co,ct,target)]=means[target]-means['Healthy']
lookup={(row.cohort,row.donor,row.cell_type):i for i,row in M.iterrows()}
realnorm=[];rev=[]
for row in F.itertuples():
 t=signatures[(row.cohort,row.cell_type,row.target)];v=D[lookup[(row.cohort,row.donor,row.cell_type)],PERT.index(row.cytokine)];n=np.linalg.norm(t)
 realnorm.append(n);rev.append(1-np.linalg.norm(t+v)/n if n>0 else np.nan)
F['disease_norm']=realnorm;F['effect_norm_ratio']=F.effect_norm/F.disease_norm;F['reversal_gain']=rev
F=F.merge(SUP,on=['cohort','cell_type','target'],validate='many_to_one')
F=F.merge(M,on=['cohort','donor','cell_type'],validate='many_to_one')
F['low_support']=(F.n_healthy_donors<3)|(F.n_target_donors<3)
F['low_control_cells']=F.n_controls<20
F.to_csv(O/'scores_with_support.csv',index=False)
metrics=['cosine','distance_gain','effect_norm','effect_norm_ratio','reversal_gain']
def aggregate(frame):
 return frame.groupby(['cohort','target','cytokine','cell_type'])[metrics].mean().groupby(['cohort','target','cytokine']).mean().reset_index()
rank=aggregate(F);rank['rank_cosine']=rank.groupby(['cohort','target']).cosine.rank(ascending=False,method='min');rank['rank_reverse_cosine']=rank.groupby(['cohort','target']).cosine.rank(ascending=True,method='min')
rank.to_csv(O/'rankings_extended.csv',index=False)
orig=pd.read_csv(S/'rankings.csv',dtype={'cohort':str})
check=rank.merge(orig,on=['cohort','target','cytokine'],suffixes=('_new','_orig'))
for col in ['cosine','distance_gain','effect_norm']:assert np.allclose(check[col+'_new'],check[col+'_orig'],equal_nan=True)
# Fixed six-type sensitivity, not a new fit. Ranking comparisons only, not cross-space score differences.
six=['B Naive','CD4 Naive','CD4 Memory','CD14 Mono','CD16 Mono','NK']
strict=aggregate(F[(~F.low_support)&(~F.low_control_cells)]);strict.to_csv(O/'rankings_min3_donors_min20_controls.csv',index=False)
stable=aggregate(F[~F.low_support]);stable.to_csv(O/'rankings_min3_donor_support.csv',index=False)
r6=aggregate(F[F.cell_type.isin(six)]);r6.to_csv(O/'rankings_common_six_types.csv',index=False)
cor=[]
a=F[F.cohort.eq('2')&F.target.eq('Managed')];b=F[F.cohort.eq('4')&F.target.eq('Managed')];common=sorted(set(a.cell_type)&set(b.cell_type))
rcommon=aggregate(F[F.cell_type.isin(common)])
for label,table in [('all_supported',rank),('common_types',rcommon),('common_six',r6)]:
 t=table[table.target.eq('Managed')&table.cohort.isin(['2','4'])].pivot(index='cytokine',columns='cohort',values='cosine').dropna()
 cor.append({'comparison':f'C2_C4_{label}','n_cytokines':len(t),'spearman':t['2'].corr(t['4'],method='spearman')})
for dirname in ['scanvi_state_pilot_20261008','scanvi_state_100k_20261008']:
 old=pd.read_csv(R.parent/dirname/'rankings.csv',dtype={'cohort':str});old=old[old.method.eq('State_scANVI')]
 for co in ['2','4']:
  q=r6[r6.cohort.eq(co)&r6.target.eq('Managed')].merge(old[old.cohort.eq(co)],on='cytokine',suffixes=('_new','_old'))
  cor.append({'comparison':f'C{co}_common6_vs_{dirname}','n_cytokines':len(q),'spearman':q.cosine_new.corr(q.cosine_old,method='spearman')})
# Exclude exactly matching C2 donor IDs from C4 TARGET signatures; identity aliases remain unresolved.
c2target=set(META.loc[META.cohort.eq('2')&META.analysis_state.eq('Managed'),'donor']);rs=[]
for ct,g in META[META.cohort.eq('4')&META.cell_type.isin(common)].groupby('cell_type'):
 controls=g[g.analysis_state.eq('Healthy')];targets=g[g.analysis_state.eq('Managed')&~g.donor.isin(c2target)]
 if targets.donor.nunique()<1:continue
 t=np.mean([(np.asarray(Z[h.index],dtype='float64').mean(0)-SC['mean'])/SC['scale'] for _,h in targets.groupby('donor')],0)-np.mean([(np.asarray(Z[h.index],dtype='float64').mean(0)-SC['mean'])/SC['scale'] for _,h in controls.groupby('donor')],0)
 for _,mr in M[M.cohort.eq('4')&M.cell_type.eq(ct)].iterrows():
  for k,cy in enumerate(PERT):
   if cy=='PBS':continue
   v=D[lookup[('4',mr.donor,ct)],k];n=np.linalg.norm(t);vn=np.linalg.norm(v)
   rs.append(dict(cell_type=ct,donor=mr.donor,cytokine=cy,cosine=t@v/n/vn if n*vn>0 else np.nan,n_target_donors=targets.donor.nunique()))
rind=pd.DataFrame(rs);rind.to_csv(O/'C4_nonoverlap_target_scores.csv',index=False)
ri=rind.groupby(['cell_type','cytokine']).cosine.mean().groupby('cytokine').mean()
rc=rank[rank.cohort.eq('4')&rank.target.eq('Managed')].set_index('cytokine').cosine
cor.append({'comparison':'C4_all_vs_nonoverlap_Managed_signature','n_cytokines':len(ri),'spearman':ri.corr(rc,method='spearman')})
pd.DataFrame(cor).to_csv(O/'ranking_correlations.csv',index=False)
# Healthy-donor consistency: each donor's available-type macro rank. Support varies; not independent disease replication.
donor=F.groupby(['cohort','target','donor','cytokine'])[metrics].mean().reset_index();donor['rank']=donor.groupby(['cohort','target','donor']).cosine.rank(ascending=False,method='min');donor['top10']=donor['rank']<=10;donor['positive_cosine']=donor.cosine>0
cons=donor.groupby(['cohort','target','cytokine']).agg(healthy_donors=('donor','nunique'),top10_fraction=('top10','mean'),positive_cosine_fraction=('positive_cosine','mean'),median_donor_rank=('rank','median')).reset_index();cons.to_csv(O/'healthy_donor_consistency.csv',index=False)
rank=rank.merge(cons,on=['cohort','target','cytokine']);rank.sort_values(['cohort','target','rank_cosine']).to_csv(O/'rankings_with_consistency.csv',index=False)
summary=[]
for (co,target),g in rank.groupby(['cohort','target']):
 sub=F[F.cohort.eq(co)&F.target.eq(target)]
 summary.append(dict(cohort=co,target=target,n_types=sub.cell_type.nunique(),n_healthy_donors=sub.donor.nunique(),n_cytokines=len(g),positive_cosine=int((g.cosine>0).sum()),positive_gain=int((g.distance_gain>0).sum()),positive_reversal_gain=int((g.reversal_gain>0).sum()),median_cosine=g.cosine.median(),median_gain=g.distance_gain.median(),top3=', '.join(g.nsmallest(3,'rank_cosine').cytokine)))
pd.DataFrame(summary).to_csv(O/'cohort_summary.csv',index=False)
# Compare per-type predicted effects across cohorts without using Disease.
stability=[]
from itertools import combinations
for ct in sorted(M.cell_type.unique()):
 vectors={co:D[g.index].mean(axis=0) for co,g in M[M.cell_type.eq(ct)].groupby('cohort')}
 for ca,cb in combinations(sorted(vectors),2):
  for k,q in enumerate(PERT):
   if q=='PBS':continue
   va,vb=vectors[ca][k],vectors[cb][k];den=np.linalg.norm(va)*np.linalg.norm(vb)
   stability.append({'cell_type':ct,'cohort_a':ca,'cohort_b':cb,'cytokine':q,'delta_cosine':va@vb/den if den>0 else np.nan})
pd.DataFrame(stability).to_csv(O/'predicted_delta_cross_cohort_stability.csv',index=False)
# Same-model Parse diagnostics, all types and donor macro.
P=pd.read_csv(R/'state/parse_test_metrics.csv');ct=P.groupby(['method','donor','cell_type'])[['cosine','distance_gain']].mean().reset_index();ct.to_csv(O/'parse_context_metrics.csv',index=False)
plt.rcParams.update({'font.size':12,'axes.titlesize':14})
fig,ax=plt.subplots(1,2,figsize=(13,4.5),layout='constrained');h=pd.read_csv(R/'state/training_history.csv');ax[0].plot(h.step,h.validation_energy);ax[0].axvline(C['checkpoint_step'],ls='--',c='red',label='Selected checkpoint');ax[0].legend();ax[0].set(xlabel='Training step',ylabel='Validation energy',title='Frozen Parse validation selection')
means=ct.groupby('method')[['cosine','distance_gain']].mean().drop('No_change');means.plot.bar(ax=ax[1],rot=0);ax[1].axhline(0,c='gray');ax[1].set_title('Parse test: donor / type macro');fig.savefig(O/'formal_training_parse.png',dpi=170);plt.close(fig)
fig,axs=plt.subplots(2,2,figsize=(14,10),layout='constrained');keys=list(rank.groupby(['cohort','target']).groups);labels=[f'C{co} {ta}' for co,ta in keys];rng=np.random.default_rng(42)
for ax,col in zip(axs[0],['cosine','distance_gain']):
 vals=[rank[rank.cohort.eq(co)&rank.target.eq(ta)][col].values for co,ta in keys];ax.boxplot(vals,tick_labels=labels,showfliers=False)
 for i,v in enumerate(vals):ax.scatter(i+1+rng.uniform(-.13,.13,len(v)),v,s=11,alpha=.6)
 ax.axhline(0,c='gray',ls='--');ax.set_title(f'90 cytokines: {col}');ax.tick_params(axis='x',rotation=20)
t=rcommon[rcommon.target.eq('Managed')&rcommon.cohort.isin(['2','4'])].pivot(index='cytokine',columns='cohort',values='cosine');axs[1,0].scatter(t['2'],t['4'],s=24);axs[1,0].set(xlabel='C2 cosine',ylabel='C4 cosine',title=f'Common-type C2/C4: rho={t["2"].corr(t["4"],method="spearman"):.3f}');axs[1,0].margins(.15)
top=set()
for co in ['2','4']:top.update(rank[rank.cohort.eq(co)&rank.target.eq('Managed')].nsmallest(10,'rank_cosine').cytokine)
top=sorted(top);v=rank[rank.cohort.isin(['2','4'])&rank.target.eq('Managed')&rank.cytokine.isin(top)].pivot(index='cytokine',columns='cohort',values='rank_cosine').loc[top];im=axs[1,1].imshow(v,aspect='auto',vmin=1,vmax=90,cmap='viridis_r');axs[1,1].set_yticks(range(len(v)),v.index);axs[1,1].set_xticks([0,1],['C2','C4']);axs[1,1].set_title('Union of cohort Top-10 (rank)');fig.colorbar(im,ax=axs[1,1],shrink=.8);fig.savefig(O/'formal_sle90_summary.png',dpi=170);plt.close(fig)
# Prediction scope by cohort; patients may recur across cohorts.
scope=M.groupby('cohort').agg(cells=('n_controls','sum'),contexts=('donor','size'),donors=('donor','nunique'),types=('cell_type','nunique')).reset_index();scope.to_csv(O/'prediction_scope.csv',index=False)
summary_json={'generated_at':datetime.datetime.now().isoformat(),'prediction_cells':int(M.n_controls.sum()),'prediction_contexts':len(M),'contexts_below20_controls':int((M.n_controls<20).sum()),'healthy_donors_unique':M.donor.nunique(),'predicted_types':M.cell_type.nunique(),'cytokines':90,'all_cells_verified':True,'finite_deltas':True,'ranking_recomputed_matches':True,'low_support_type_signatures':int(((SUP.n_healthy_donors<3)|(SUP.n_target_donors<3)).sum()),'comparisons':cor,'cohort_summaries':summary}
(O/'analysis_summary.json').write_text(json.dumps(summary_json,ensure_ascii=False,indent=2))
print(json.dumps(summary_json,ensure_ascii=False,indent=2))
