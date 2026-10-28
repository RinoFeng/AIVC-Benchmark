"""Metadata-only sensitivity: exclude ambiguous control labels and repeated C4 IDs."""
from pilot import R,scores
import numpy as np,pandas as pd,json
from scipy.stats import spearmanr
so=pd.read_csv(R/'sle_metadata.tsv.gz',sep='\t',index_col=0).reset_index(drop=True);so['cohort']=so.Processing_Cohort.astype(str).str.removesuffix('.0');so['donor']=so.donor.astype(str)
sc=np.load(R/'scaler.npz');x=(np.load(R/'sle_latent.npy')-sc['mean'])/sc['scale'];v=dict(np.load(R/'sle_predicted_deltas.npz'));mm=pd.read_csv(R/'sle_prediction_manifest.csv',dtype={'cohort':str,'donor':str});prior=set(so.loc[so.cohort.isin(['1','2','3']),'donor']);amb=so.donor.str.contains('ICC',case=False,regex=False);amb_ids=sorted(so.loc[amb,'donor'].unique());rows=[];counts=[]
for co in ['2','4']:
    mask=so.cohort.eq(co)&~amb
    if co=='4':mask &=~so.donor.isin(prior)
    for ct in sorted(so.cell_type.unique()):
        arms={}
        for state in ['Healthy','Managed']:
            q=so[mask&so.cell_type.eq(ct)&so.analysis_state.eq(state)];parts=[x[g.index].mean(0) for _,g in q.groupby('donor')];assert parts;arms[state]=np.mean(parts,0);counts.append(dict(cohort=co,cell_type=ct,state=state,n_donors=q.donor.nunique(),n_cells=len(q)))
        d=arms['Managed']-arms['Healthy']
        for j,r in mm[mm.cohort.eq(co)&mm.cell_type.eq(ct)].iterrows():
            if r.donor in amb_ids or (co=='4' and r.donor in prior):continue
            for k,p in enumerate(v['cytokines']):
                if p!='PBS':rows.append(dict(cohort=co,cell_type=ct,donor=r.donor,cytokine=p,**scores(d,v['delta'][j,k])))
a=pd.DataFrame(rows);a.to_csv(R/'sle_sensitivity_scores.csv',index=False);rank=a.groupby(['cohort','cytokine','cell_type'])[['cosine','distance_gain']].mean().groupby(['cohort','cytokine']).mean().reset_index();rank['rank']=rank.groupby('cohort').cosine.rank(ascending=False);rank.to_csv(R/'sensitivity_rankings.csv',index=False);pd.DataFrame(counts).to_csv(R/'sensitivity_disease_counts.csv',index=False)
base=pd.read_csv(R/'rankings.csv',dtype={'cohort':str});out=[]
for co in ['2','4']:
    b=base[base.cohort.eq(co)&base.method.eq('State_scANVI')].set_index('cytokine').cosine;t=rank[rank.cohort.eq(co)].set_index('cytokine').cosine;out.append(dict(cohort=co,spearman_vs_primary=float(spearmanr(b.loc[t.index],t).statistic)))
(R/'SENSITIVITY.json').write_text(json.dumps({'ambiguous_labels_excluded':amb_ids,'c4_exclusion':'exact donor IDs seen in C1-C3; not clinical-ID reconciliation','comparison':out},indent=2));print(json.dumps(out,indent=2))
