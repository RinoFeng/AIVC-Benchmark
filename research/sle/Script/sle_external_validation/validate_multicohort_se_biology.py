"""Frozen-adapter biology QC and real Parse latent-response sensitivity, no State inference."""
import os
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']: os.environ[k]='8'
import json, logging, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import joblib,h5py
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import f1_score,roc_auc_score
from sklearn.neighbors import NearestCentroid
from sle_validation_utils import read_column
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907')
O=R/'biology_stress_validation_20260909';O.mkdir(exist_ok=True)
logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',handlers=[logging.FileHandler(O/'validation.log'),logging.StreamHandler()])
T=['B Naive','CD4 Memory','CD4 Naive','CD14 Mono','CD16 Mono','NK']
B=['Unanchored','C2_only','Multi_cohort']
A=joblib.load(R/'frozen_multicohort_adapters.joblib')

def transform(x,ct,b):
    if b=='Unanchored': return x.copy()
    tm,ts,*_=A['parameters'][ct]['target'];sm,ss,*_=A['parameters'][ct][b]
    scale=np.clip(ts/ss,*A['scale_clip'])
    return (x+A['alpha']*((tm-sm)+(x-sm)*(scale-1))).astype('float32')

def cosine(x,y):
    d=np.linalg.norm(x)*np.linalg.norm(y)
    return float(x@y/d) if d>1e-12 else np.nan

def sample(o,x,cap=200):
    ix=[];rng=np.random.default_rng(42)
    for _,g in o.groupby(['donor','mapped_cell_type'],sort=True):ix.extend(rng.choice(g.index,min(cap,len(g)),replace=False))
    ix=np.sort(ix);return o.loc[ix].reset_index(drop=True),np.asarray(x[ix,:2048],dtype='float32')

def main():
    logging.info('START frozen adapter verification; no disease, no State inference')
    m=pd.read_csv(R/'umap_fixed_manifest.csv',low_memory=False);m.cohort=m.cohort.astype(str)
    s=pd.read_csv(R/'sle_all_healthy_manifest.csv',index_col=0,low_memory=False).reset_index(drop=True);s.cohort=pd.to_numeric(s.cohort).astype(int).astype(str)
    p=pd.read_csv(R/'parse_pbs_manifest.csv',low_memory=False)
    sx=np.load(R/'sle_all_healthy_x_state.npy',mmap_mode='r');px=np.load(R/'parse_pbs_x_state.npy',mmap_mode='r')
    pv=set(m.loc[(m.domain=='Parse PBS')&(m.role=='validation'),'donor']);pc=set(p.donor)-pv
    sv=set(m.loc[(m.domain=='SLE Healthy')&(m.role=='validation'),'donor']);ext=set(A['donor_contract']['c4_excluded_globally'])
    assert not set(A['donor_contract']['calibration_donors'])&(sv|ext)
    po,train=sample(p[p.donor.isin(pc)&p.mapped_cell_type.isin(T)],px)
    classifier=NearestCentroid().fit(train,po.mapped_cell_type)
    qo,qx=sample(p[p.donor.isin(pv)&p.mapped_cell_type.isin(T)],px)
    rows=[];donorrows=[];man=[]
    # Parse identity transfer is an internal descriptive baseline, not a fitted acceptance cutoff.
    rows.append(dict(cohort='Parse_internal',branch='Unanchored',label_macro_f1=f1_score(qo.mapped_cell_type,classifier.predict(qx),average='macro'),cells=len(qo)))
    for co,donors in [('2',sv),('4',ext)]:
        so,raw=sample(s[s.donor.isin(donors)&(s.cohort==co)&s.mapped_cell_type.isin(T)],sx)
        assert len(so)>0
        man.append(so.assign(evaluation_cohort=co))
        for b in B:
            z=raw.copy()
            for ct in T:
                mask=so.mapped_cell_type.eq(ct).to_numpy();z[mask]=transform(raw[mask],ct,b)
                # Within-type donor geometry; paired distances are descriptive, not independent tests.
                ids=so.loc[mask].donor.unique()
                u=np.array([raw[so.donor.eq(d)&mask].mean(0) for d in ids]);v=np.array([z[so.donor.eq(d)&mask].mean(0) for d in ids])
                a,c=pdist(u),pdist(v)
                donorrows.append(dict(cohort=co,branch=b,cell_type=ct,donors=len(ids),distance_spearman=float(spearmanr(a,c).statistic) if len(a)>2 else np.nan,median_distance_ratio=float(np.median(c/np.maximum(a,1e-12)))))
            # Domain discrimination is type-stratified and donor-held-out; fit preprocessing inside folds.
            aucs=[]
            for ct in T:
                im=so.mapped_cell_type.eq(ct);jm=qo.mapped_cell_type.eq(ct)
                xx=np.concatenate([qx[jm],z[im]]);yy=np.r_[np.zeros(jm.sum()),np.ones(im.sum())]
                groups=np.r_['parse:'+qo.loc[jm,'donor'].astype(str).to_numpy(),'sle:'+so.loc[im,'donor'].astype(str).to_numpy()]
                pred=np.full(len(yy),np.nan)
                cv=StratifiedGroupKFold(n_splits=2,shuffle=True,random_state=42)
                for tr,te in cv.split(xx,yy,groups):
                    assert not set(groups[tr])&set(groups[te])
                    clf=make_pipeline(StandardScaler(),LogisticRegression(C=.1,class_weight='balanced',max_iter=500,solver='liblinear',random_state=42)).fit(xx[tr],yy[tr]);pred[te]=clf.predict_proba(xx[te])[:,1]
                aucs.append(roc_auc_score(yy,pred))
            rows.append(dict(cohort=co,branch=b,cells=len(so),donors=so.donor.nunique(),label_macro_f1=f1_score(so.mapped_cell_type,classifier.predict(z),average='macro'),domain_auc_type_macro=float(np.mean(aucs))))
            logging.info('QC %s %s %s',co,b,rows[-1])
            pd.DataFrame(rows).to_csv(O/'biology_metrics.csv',index=False);pd.DataFrame(donorrows).to_csv(O/'donor_geometry.csv',index=False)
    pd.concat(man).to_csv(O/'sle_evaluation_manifest.csv',index=False)
    qo.to_csv(O/'parse_validation_manifest.csv',index=False);po.to_csv(O/'parse_calibration_manifest.csv',index=False)
    # Direct application to target-domain real responses tests transformation sensitivity,
    # NOT the inverse-forward identity and NOT a causal simulation of SLE batch effects.
    source=Path(json.loads((R/'parse_reference_contract.json').read_text())['source'])
    cache=O/'parse_stress_latent.npy';obsfile=O/'parse_stress_manifest.csv'
    cond=['PBS','IFN-alpha1','IFN-beta','IFN-omega','IFN-gamma','BAFF','APRIL','IL-6','IL-10','IL-21','TNF-alpha','GM-CSF','EGF']
    if not cache.exists():
        with h5py.File(source,'r') as f:
            ob=pd.DataFrame({k:read_column(f['obs'],k) for k in ['donor','cell_type','cytokine']})
            eligible=ob[ob.donor.isin(pv)&ob.cell_type.isin(T)&ob.cytokine.isin(cond)]
            chosen=[];rng=np.random.default_rng(42)
            for _,g in eligible.groupby(['donor','cell_type','cytokine'],sort=True):chosen.extend(rng.choice(g.index,min(100,len(g)),replace=False))
            ix=np.sort(chosen);o=ob.loc[ix].copy();o['source_row']=ix;o.to_csv(obsfile,index=False)
            ds=f['obsm/X_state'];x=np.empty((len(ix),2048),dtype='float32');block=4096
            for j,bid in enumerate(np.unique(ix//block)):
                lo=np.searchsorted(ix,bid*block);hi=np.searchsorted(ix,(bid+1)*block)
                x[lo:hi]=ds[int(bid*block):min(int((bid+1)*block),len(ds)),:2048][ix[lo:hi]-bid*block]
                if j%100==0:logging.info('Parse stress reading %s/%s rows',hi,len(ix))
            assert np.isfinite(x).all();np.save(cache,x)
    x=np.load(cache);o=pd.read_csv(obsfile);effects=[]
    for (d,ct),g in o.groupby(['donor','cell_type']):
        ctrl=g[g.cytokine=='PBS'].index
        if not len(ctrl):raise ValueError(f'Missing control {d} {ct}')
        for cy,h in g[g.cytokine!='PBS'].groupby('cytokine'):
            delta=x[h.index].mean(0)-x[ctrl].mean(0)
            for b in B:
                dd=transform(x[h.index],ct,b).mean(0)-transform(x[ctrl],ct,b).mean(0)
                effects.append(dict(donor=d,cell_type=ct,cytokine=cy,branch=b,n_pert=len(h),n_control=len(ctrl),real_delta_norm=float(np.linalg.norm(delta)),delta_cosine=cosine(delta,dd),delta_norm_ratio=float(np.linalg.norm(dd)/max(np.linalg.norm(delta),1e-12))))
    pd.DataFrame(effects).to_csv(O/'parse_real_latent_stress.csv',index=False)
    contract=dict(seed=42,evaluation_cap_per_donor_type=200,stress_cap_per_donor_type_condition=100,stress_conditions=cond,parse_validation_donors=sorted(pv),adapter_sha256=hashlib.sha256((R/'frozen_multicohort_adapters.joblib').read_bytes()).hexdigest(),scope='biological latent 2048; not State output stress or prediction gate',stress_design='direct frozen SLE-to-Parse adapter applied to heldout Parse real PBS and real cytokine cells',no_disease_used=True,no_adapter_refit=True)
    (O/'contract.json').write_text(json.dumps(contract,indent=2));(O/'DONE').write_text('QC and latent stress complete; State output stress NOT performed\n');logging.info('COMPLETE %s',O)
if __name__=='__main__':main()
