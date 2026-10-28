from analyze import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=R/'evaluation';df=pd.read_csv(out/'all_context_metrics.csv',dtype={'donor':str});v=np.load(out/'delta_vectors.npz');md=pd.read_csv(out/'delta_manifest.csv',dtype={'donor':str});delta=v['delta'];genes=v['genes']
methods=['No_change','Parse_real_transfer']+[m for m in ['ST_HVG','ST_SE'] if m in set(df.method)]
metrics=['cosine','spearman','relative_l2_gain','norm_ratio','signed_top100_recovery']
subs=[]
for label,subset in [('all24_including_low_n',df),('primary23',df[df.eligible]),('strict_monocytes',df[df.cell_type.isin(['CD14 Mono','CD16 Mono'])]),('exclude_three_shared_IDs',df[df.eligible & ~df.donor.isin(['1015','1039','1256'])])]:
    tab=subset[subset.method.isin(methods)].groupby(['method','donor'])[metrics].mean().groupby('method').mean().reset_index();tab['analysis']=label;subs.append(tab)
pd.concat(subs).to_csv(out/'sensitivity_summary.csv',index=False)
df[df.eligible].groupby(['method','cell_type'])[metrics].mean().to_csv(out/'celltype_summary.csv')
df[df.eligible].groupby(['method','donor'])[metrics].mean().groupby('method').mean().to_csv(out/'including_absolute_summary.csv')
# Remove the shared type-specific mean before assessing donor-specific response.
personal=[]
for ct in ['CD14 Mono','CD16 Mono','NK']:
    donors=sorted(df.loc[df.eligible & df.cell_type.eq(ct),'donor'].unique())
    arrays={}
    for m in ['Real']+methods[1:]:
        arrays[m]=np.stack([delta[md.index[(md.cell_type==ct)&(md.method==m)&(md.donor==d)][0]] for d in donors])
    truth=arrays['Real']-arrays['Real'].mean(0)
    for m in methods[1:]:
        pred=arrays[m]-arrays[m].mean(0)
        for d,t,p in zip(donors,truth,pred):
            # The constant baseline is exactly zero after centering.
            if m=='Parse_real_transfer':p=np.zeros_like(p)
            personal.append(dict(donor=d,cell_type=ct,method=m,**score(t,p)))
pd.DataFrame(personal).to_csv(out/'donor_specific_centered_metrics.csv',index=False)
# Three cell types, same plotted scales within each row, gene-wise means across donors.
fig,axes=plt.subplots(3,len(methods)-1,figsize=(5*(len(methods)-1),12),layout='constrained',squeeze=False)
for i,ct in enumerate(['CD14 Mono','CD16 Mono','NK']):
    truth=delta[(md.cell_type==ct)&(md.method=='Real')].mean(0)
    for j,m in enumerate(methods[1:]):
        pred=delta[(md.cell_type==ct)&(md.method==m)].mean(0);ax=axes[i,j];ax.scatter(truth,pred,s=5,alpha=.4)
        lim=max(np.abs(truth).max(),np.abs(pred).max());ax.plot([-lim,lim],[-lim,lim],c='gray',lw=.8);ax.axhline(0,c='gray',lw=.5);ax.axvline(0,c='gray',lw=.5)
        ax.set_title(f'{ct}: {m}\ncosine={score(truth,pred)["cosine"]:.3f}',fontsize=13);ax.set_xlabel('Observed IFNB - control',fontsize=12);ax.set_ylabel('Predicted effect',fontsize=12)
fig.savefig(out/'gene_effect_scatter.png',dpi=180);plt.close(fig)
# Raw control reconstruction and unrestricted baseline clipping risk.
a=ad.read_h5ad(R/'prepared/primary_hvg.h5ad');mask=a.var.observed.to_numpy(bool);base=np.load(R/'prepared/parse_real_delta.npz');risks=[]
for (d,ct),grp in a.obs.groupby(['donor','cell_type'],observed=True):
    ctrl=a[(a.obs.donor==d)&(a.obs.cell_type==ct)&a.obs.stim.eq('ctrl')].X[:,mask];c=np.asarray(ctrl.mean(0)).ravel();p=c+base[ct][mask]
    risks.append(dict(donor=d,cell_type=ct,negative_fraction_parse_unrestricted=float(np.mean(p<0)),min_implied_prediction=float(p.min())))
pd.DataFrame(risks).to_csv(out/'parse_shift_negative_expression_audit.csv',index=False)
print('SUPPLEMENT COMPLETE')
# Feasible expression-shift sensitivity: never claim negative expression is a cell state.
cliprows=[]
for (d,ct),grp in a.obs.groupby(['donor','cell_type'],observed=True):
    cmat=a[(a.obs.donor==d)&(a.obs.cell_type==ct)&a.obs.stim.eq('ctrl')].X[:,mask]
    smat=a[(a.obs.donor==d)&(a.obs.cell_type==ct)&a.obs.stim.eq('stim')].X[:,mask]
    c=np.asarray(cmat.mean(0)).ravel();real=np.asarray(smat.mean(0)).ravel()-c
    pred=np.maximum(c+base[ct][mask],0)-c
    cliprows.append(dict(donor=d,cell_type=ct,eligible=min(cmat.shape[0],smat.shape[0])>=20,**score(real,pred)))
cl=pd.DataFrame(cliprows);cl.to_csv(out/'parse_shift_nonnegative_context_metrics.csv',index=False)
cl[cl.eligible].groupby('donor')[metrics].mean().mean().to_frame('Parse_real_transfer_nonnegative').T.to_csv(out/'parse_shift_nonnegative_summary.csv')
