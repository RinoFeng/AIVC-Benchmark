"""Donor-balanced Healthy-only SE adapters and descriptive UMAP, no prediction."""
import json, logging, os, fcntl
from pathlib import Path
import numpy as np
import pandas as pd
import joblib
from sklearn.decomposition import PCA
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import umap
logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
ROOT=Path('/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907')
OLD=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/scib_gate_review_20260907')
TYPES=['B Naive','CD4 Memory','CD4 Naive','CD14 Mono','CD16 Mono','NK']
ALPHA=.25

def moments(x, obs, mask):
    means=[]; second=[]
    for donor,g in obs.loc[mask].groupby('donor',observed=True):
        # Each person has total weight one; repeated cohort samples do not create extra donors.
        a=np.asarray(x[g.index,:2048],dtype=np.float64)
        means.append(a.mean(0)); second.append(np.square(a).mean(0))
    if len(means)<3: raise ValueError('Fewer than three calibration donors')
    mu=np.mean(means,0); sd=np.sqrt(np.maximum(np.mean(second,0)-mu**2,1e-8))
    return mu,sd,len(means),int(mask.sum())

def main():
    lock = open(ROOT/'fit_umap.lock', 'a')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        logging.info('Another fit/plot worker holds the lock; exiting')
        return
    if (ROOT/'FIT_UMAP.done').exists():
        logging.info('Previously verified fit and plots already complete')
        return
    assert (ROOT/'SE_ENCODED.done').exists() and (ROOT/'PARSE_PREPARED.done').exists()
    s=pd.read_csv(ROOT/'sle_all_healthy_manifest.csv',index_col=0).reset_index(drop=True)
    p=pd.read_csv(ROOT/'parse_pbs_manifest.csv').reset_index(drop=True)
    sx=np.load(ROOT/'sle_all_healthy_x_state.npy',mmap_mode='r'); px=np.load(ROOT/'parse_pbs_x_state.npy',mmap_mode='r')
    assert sx.shape==(len(s),2058) and px.shape==(len(p),2058)
    s['cohort']=pd.to_numeric(s['cohort']).astype(int).astype(str)
    contract=json.loads((OLD/'multi_cohort_candidate_contract.json').read_text())
    calib=set(contract['calibration_donors']); external=set(contract['c4_excluded_globally'])
    split=pd.read_csv(OLD/'frozen_sle_donor_split.tsv',sep='\t')
    val=set(split.loc[split.split=='validation','donor_id']); tuning=set(split.loc[split.split=='tuning','donor_id'])
    assert not calib & (external|val|tuning)
    ps=pd.read_csv(OLD/'frozen_parse_donor_split.csv'); pc=set(ps.loc[ps.split=='calibration','donor'])
    p['role']=np.where(p.donor.isin(pc),'calibration','validation')
    s['role']='unused'; s.loc[s.donor.isin(calib)&s.cohort.isin(['1','2','3']),'role']='calibration'
    s.loc[s.donor.isin(tuning),'role']='tuning'; s.loc[s.donor.isin(val),'role']='validation'
    s.loc[s.donor.isin(external),'role']='external'
    params={}; counts=[]
    for ct in TYPES:
        target=moments(px,p,(p.mapped_cell_type==ct)&(p.role=='calibration'))
        params[ct]={'target':target}
        for branch,mask in [('C2_only',(s.role=='calibration')&(s.cohort=='2')),('Multi_cohort',s.role=='calibration')]:
            source=moments(sx,s,mask&(s.mapped_cell_type==ct))
            params[ct][branch]=source
            counts.append(dict(cell_type=ct,branch=branch,n_donors=source[2],n_cells=source[3],target_donors=target[2],target_cells=target[3]))
        logging.info('Fitted %s: %s',ct,counts[-2:])
    pd.DataFrame(counts).to_csv(ROOT/'adapter_fit_counts.csv',index=False)
    joblib.dump({'parameters':params,'alpha':ALPHA,'scale_clip':[.5,2.],'biological_dims':2048,'donor_contract':contract},ROOT/'frozen_multicohort_adapters.joblib')
    # Full-cell fit above; a fixed per-person display cap is NOT a fitting cap.
    rng=np.random.default_rng(42); manifests=[]; blocks=[]
    for obs,x,domain,cap in [(p,px,'Parse PBS',500),(s,sx,'SLE Healthy',100)]:
        chosen=[]
        for _,g in obs[obs.mapped_cell_type.isin(TYPES)].groupby(['donor','mapped_cell_type','cohort'],observed=True,sort=True):
            chosen.extend(rng.choice(g.index,min(cap,len(g)),replace=False))
        chosen=np.sort(chosen); o=obs.loc[chosen].copy(); o['domain']=domain; o['latent_row']=chosen
        manifests.append(o); blocks.append(np.asarray(x[chosen,:2048],dtype=np.float32))
    obs=pd.concat(manifests,ignore_index=True); raw=np.concatenate(blocks)
    obs.to_csv(ROOT/'umap_fixed_manifest.csv',index=False)
    ref=(obs.domain=='Parse PBS')&(obs.role=='calibration')
    pca=PCA(n_components=30,svd_solver='randomized',random_state=42).fit(raw[ref])
    joblib.dump(pca,ROOT/'parse_reference_pca_visualization_only.joblib')
    # PCA is a visualization coordinate system only, never passed to State.
    figdir=ROOT/'figures'; figdir.mkdir(exist_ok=True)
    for branch in ['Unanchored','C2_only','Multi_cohort']:
        z=raw.copy()
        if branch!='Unanchored':
            for ct in TYPES:
                mask=(obs.domain=='SLE Healthy')&(obs.mapped_cell_type==ct)
                tm,ts,*_=params[ct]['target']; sm,ss,*_=params[ct][branch]
                scale=np.clip(ts/ss,.5,2.)
                z[mask]+=ALPHA*((tm-sm)+(z[mask]-sm)*(scale-1))
        projected=pca.transform(z)
        np.save(ROOT/f'{branch}_fixed_display_pca.npy',projected)
        for subset in ['all_donors','heldout_only']:
            keep=np.ones(len(obs),dtype=bool) if subset=='all_donors' else ((obs.role=='validation')|((obs.role=='external')&(obs.cohort=='4'))).to_numpy()
            o=obs.loc[keep].reset_index(drop=True)
            logging.info('UMAP %s %s n=%d',branch,subset,len(o))
            coords=umap.UMAP(n_neighbors=30,min_dist=.3,random_state=42,n_jobs=1).fit_transform(projected[keep])
            assert np.isfinite(coords).all()
            np.save(ROOT/f'{branch}_{subset}_umap.npy',coords)
            fig,axs=plt.subplots(1,3,figsize=(22,6.5),layout='constrained')
            for ax,col,title in zip(axs,['domain','mapped_cell_type','cohort'],['Dataset','Cell type','Processing cohort']):
                cats=sorted(o[col].astype(str).unique())
                for j,cat in enumerate(cats):
                    m=o[col].astype(str).to_numpy()==cat
                    ax.scatter(coords[m,0],coords[m,1],s=1.5,alpha=.55,label=cat,color=plt.get_cmap('tab10')(j%10),rasterized=True)
                ax.set_title(title,fontsize=17); ax.set_xticks([]); ax.set_yticks([])
                ax.legend(markerscale=6,fontsize=11,loc='upper left',bbox_to_anchor=(1,1),frameon=False)
            fig.suptitle(f'{branch} | {subset} | n={len(o):,} | descriptive integration QC',fontsize=20)
            fig.savefig(figdir/f'{branch}_{subset}.png',dpi=180); fig.savefig(figdir/f'{branch}_{subset}.pdf'); plt.close(fig)
    (ROOT/'FIT_UMAP.done').write_text('No State prediction; no disease data used; alpha fixed, not tuned.')
    logging.info('FIT AND UMAP COMPLETE')
if __name__=='__main__': main()
