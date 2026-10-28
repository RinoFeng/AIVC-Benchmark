import itertools
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from common import ROOT,V2,cosine,mean_rmse,write_json

s=V2/'PBMC/shared';c=json.loads((s/'READY.json').read_text());obs=pd.read_csv(s/'obs.tsv',sep='\t',index_col=0)
Y=np.load(s/'expression.npy',mmap_mode='r');tr=np.load(s/'singles/indices.npz')['train'];out=ROOT/'steps123'
rows=[];matrices={}
for model in ['CODEX','CellFlow']:
    d=out/'controlled_labels'/model;assert (d/'COMPLETE.json').exists()
    for r in pd.read_csv(d/'manifest.csv').itertuples(index=False):
        z=np.load(d/r.file);ctx=r.context
        ids={v: (np.arange(len(obs)) if '+' in v else tr)[(obs.iloc[np.arange(len(obs)) if '+' in v else tr].context==ctx)&(obs.iloc[np.arange(len(obs)) if '+' in v else tr].condition==v)]
             for v in ['Nostimulation','IFNb','IL-6','TNFa','IFNg',*c['pairs']]}
        if min(map(len,ids.values()))==0: continue
        realA=Y[ids['IFNb']].mean(0);predA=z['IFNb'].mean(0)
        real=np.stack([Y[ids[p]].mean(0)-realA for p in c['pairs']]);pred=np.stack([z[p].mean(0)-predA for p in c['pairs']])
        sim=np.asarray([[cosine(pi,ri) for ri in real] for pi in pred])
        mse=np.asarray([[mean_rmse(pi,ri) for ri in real] for pi in pred])
        if not np.isfinite(sim).all(): continue
        scores=np.asarray([sum(sim[i,perm[i]] for i in range(3))/3 for perm in itertools.permutations(range(3))])
        ix=ids['IFNb'][0];common=dict(model=model,context=ctx,donor=obs.iloc[ix].donor,day=obs.iloc[ix].day,cell_type=obs.iloc[ix].cell_type,
            coverage='all_arms_ge20' if min(map(len,ids.values()))>=20 else 'low_cell',
            correct_assignment_cosine=float(np.trace(sim)/3),permuted_assignment_mean=float(scores[1:].mean()),
            label_separation_ratio=float(pdist(pred).mean()/pdist(real).mean()) if pdist(real).mean()>1e-8 else np.nan,
            real_between_combo_distance=float(pdist(real).mean()),pred_between_combo_distance=float(pdist(pred).mean()))
        for i,pair in enumerate(c['pairs']):
            other=[j for j in range(3) if j!=i]
            rec=dict(common,pair=pair,increment_cosine=float(sim[i,i]),increment_rmse=float(mse[i,i]),
                zero_increment_rmse=mean_rmse(real[i],np.zeros(2000)),
                cosine_correct_unique=bool(sim[i,i]>max(sim[i,other])+1e-8),
                rmse_correct_unique=bool(mse[i,i]<min(mse[i,other])-1e-8),
                cosine_margin=float(sim[i,i]-max(sim[i,other])))
            rows.append(rec)
        matrices[model+'|'+ctx]=sim
frame=pd.DataFrame(rows);frame.to_csv(out/'controlled_label_metrics.csv',index=False)
main=frame[frame.coverage=='all_arms_ge20'];num=['increment_cosine','increment_rmse','zero_increment_rmse','cosine_correct_unique','rmse_correct_unique','cosine_margin','label_separation_ratio','correct_assignment_cosine','permuted_assignment_mean']
summary=main.groupby(['model','donor','day'])[num].mean().groupby(['model','donor']).mean().groupby('model').mean().reset_index()
summary.to_csv(out/'controlled_label_summary.csv',index=False)
fig,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained')
for ax,model in zip(axes,['CODEX','CellFlow']):
    m=main[main.model==model].drop_duplicates('context')
    donor_mats=[]
    for donor,group in m.groupby('donor'):
        donor_mats.append(np.mean([matrices[model+'|'+ctx] for ctx in group.context],axis=0))
    values=np.mean(donor_mats,axis=0)
    im=ax.imshow(values,cmap='RdBu_r',vmin=-1,vmax=1)
    ax.set_xticks(range(3),c['pairs'],rotation=25,ha='right');ax.set_yticks(range(3),c['pairs'])
    ax.set(title=model,xlabel='Observed increment label',ylabel='Predicted increment label')
    for i in range(3):
        for j in range(3):ax.text(j,i,f'{values[i,j]:.2f}',ha='center',va='center',fontsize=13)
fig.colorbar(im,ax=axes,label='Cosine; diagonal should exceed off-diagonal',shrink=.7)
fig.savefig(out/'controlled_label_heatmap.png',dpi=180);fig.savefig(out/'controlled_label_heatmap.pdf');plt.close(fig)
write_json(out/'STEP3_COMPLETE.json',dict(groups=len(frame),main_groups=len(main),
    caveat='Same source rows and common RNG; frozen singles models only. Cosine retrieval is among three highly related IFNb-containing combinations, not 90-cytokine retrieval; no cell-independent significance claim.',
    ties='ties do not count as correct; theoretical 1/3 only a descriptive three-way reference'))
print(summary.to_string(index=False))
