#!/usr/bin/env python3
"""scIB-formula diagnostics and fixed-donor HVG sampling sensitivity, not release gates."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']: os.environ[k]='8'
import argparse,json,logging
from pathlib import Path
import numpy as np,pandas as pd,h5py,anndata as ad
from scipy import sparse
from scipy.spatial.distance import pdist
from scipy.sparse.csgraph import connected_components
from sklearn.metrics import silhouette_samples,silhouette_score,f1_score
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import NearestCentroid
from scipy.stats import pearsonr
from sle_validation_utils import read_column,gene_symbols
from prepare_sle_state_hvg_pilot import map_cell_types,build_projection,extract_normalized_rows
from fit_sle_parse_lowdim_adapter import domain_auc,donor_centroids
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831')
DATA=Path('/data/zyfeng/State/Parse_PBMC/data')
TYPES=['B Naive','CD4 Memory','CD4 Naive','CD14 Mono','CD16 Mono','NK']
SLE=Path('/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad')

def batch_asw(z,types,batch):
    scores=[]
    for t in sorted(set(types)):
        ix=np.flatnonzero(types==t)
        if len(set(batch[ix]))<2 or len(ix)<=len(set(batch[ix])): continue
        scores.append(np.mean(1-np.abs(silhouette_samples(z[ix],batch[ix]))))
    return float(np.mean(scores)) if scores else np.nan

def scib_audit(out):
    root=out.parent/'all_donor_umap_20260907';a=ad.read_h5ad(root/'control_pca.h5ad')
    obs=a.obs; manifest=[]; rows=[]
    for seed in [42,43,44]:
        rng=np.random.default_rng(seed);chosen=[]
        for ct in sorted(set(obs.cell_type)-{'Unmatched'}):
            groups=[]
            for dom in ['Parse PBS','SLE Healthy']:
                local=obs[(obs.cell_type==ct)&(obs.domain==dom)]
                ids=[]
                for _,g in local.groupby('donor',observed=True): ids.extend(rng.permutation(obs.index.get_indexer(g.index))[:50])
                groups.append(np.array(ids,dtype=int))
            n=min(map(len,groups))
            if n<3: continue
            for ids in groups: chosen.extend(rng.permutation(ids)[:n])
        chosen=np.array(sorted(chosen));manifest.extend([{'seed':seed,'obs_name':obs.index[i]} for i in chosen])
        for name in ['Uncorrected','Harmony','BBKNN']:
            b=ad.read_h5ad(root/f'{name}_embedding.h5ad'); assert b.obs_names.equals(a.obs_names)
            gc=[]
            for ct in sorted(set(obs.cell_type)-{'Unmatched'}):
                ix=np.flatnonzero((obs.cell_type==ct).to_numpy());g=b.obsp['connectivities'][ix][:,ix]
                _,labels=connected_components(g,directed=True,connection='strong')
                gc.append(np.bincount(labels).max()/len(ix))
            typ=obs.cell_type.astype(str).to_numpy()[chosen];dom=obs.domain.astype(str).to_numpy()[chosen]
            z=b.obsm['X_eval'][chosen]
            rows.append({'method':name,'seed':seed,'n_asw_cells':len(chosen),
                'batch_asw_scaled':batch_asw(z,typ,dom) if name!='BBKNN' else np.nan,
                'celltype_asw_scaled':float((silhouette_score(z,typ)+1)/2) if name!='BBKNN' else np.nan,
                'graph_connectivity_label_macro':float(np.mean(gc)),
                'implementation':'local scIB-formula; ASW balanced subsample; GC full label subgraphs; not scib API'})
            pd.DataFrame(rows).to_csv(out/'scib_formula_metrics.csv',index=False)
            logging.info('scIB formula %s seed %s complete',name,seed)
    pd.DataFrame(manifest).to_csv(out/'asw_sample_manifest.csv',index=False)

def prepare(out):
    if (out/'hvg_calibration_input.h5ad').exists(): return ad.read_h5ad(out/'hvg_calibration_input.h5ad')
    split=pd.read_csv(BASE/'direct_cytokine_screen_20260902/st_hvg/c2_adapter_fit/source_donor_split.tsv',sep='\t')
    smap=dict(zip(split.donor_id.astype(str),split.split));split.to_csv(out/'frozen_sle_donor_split.tsv',sep='\t',index=False)
    with h5py.File(SLE,'r') as f:
        so=pd.DataFrame({k:read_column(f['obs'],k) for k in ['donor_id','cell_type','ct_cov','disease','Processing_Cohort']})
        so['cell_type']=map_cell_types(so.cell_type.to_numpy(),so.ct_cov.to_numpy())
        so=so[(so.disease=='normal')&(so.Processing_Cohort=='2.0')&so.donor_id.isin(smap)&so.cell_type.isin(TYPES)].copy()
        so['source_row']=so.index;so['donor']=so.donor_id;so['split']=so.donor.map(smap);so['domain']='SLE'
        sg=gene_symbols(f,'raw/var')
        with h5py.File(DATA/'processed_data_se_protein_hvg2000_only/train_data.h5ad','r') as p:
            pg=gene_symbols(p);genes=[g for g in pg if g in set(sg)]
            po=pd.DataFrame({k:read_column(p['obs'],k) for k in ['donor','cell_type','cytokine']})
            po=po[(po.cytokine=='PBS')&po.cell_type.isin(TYPES)].copy();po['source_row']=po.index
            donors=sorted(po.donor.unique());shuffled=np.random.default_rng(42).permutation(donors)
            fit=set(shuffled[:8]);po['split']=np.where(po.donor.isin(fit),'calibration','validation');po['domain']='Parse'
            pd.DataFrame({'donor':donors,'split':['calibration' if d in fit else 'validation' for d in donors]}).to_csv(out/'frozen_parse_donor_split.csv',index=False)
            ix=pd.Index(pg).get_indexer(genes);xp=np.empty((len(po),len(genes)),dtype='float32');pr=po.source_row.to_numpy()
            for i in range(0,len(pr),128):
                xp[i:i+128]=p['X'][pr[i:i+128],:][:,ix]
                if i%32768==0:logging.info('Parse all cells %s/%s',i,len(pr))
        with h5py.File(DATA/'raw_se_protein_gene_space/train_data.h5ad','r') as p:universe=set(gene_symbols(p))
        proj,_=build_projection(sg,genes,{})
        lib=np.array([i for i,g in enumerate(sg) if g in universe]);xs=extract_normalized_rows(f,so.source_row.to_numpy(),proj,4096,10000,lib)
    cols=['source_row','donor','cell_type','split','domain']
    obs=pd.concat([po[cols],so[cols]],ignore_index=True);obs.index=obs.domain+'_'+obs.source_row.astype(str)
    obj=ad.AnnData(X=sparse.vstack([sparse.csr_matrix(xp),xs],format='csr'),obs=obs,var=pd.DataFrame(index=genes))
    obj.write_h5ad(out/'hvg_calibration_input.h5ad');obs.to_csv(out/'hvg_full_source_manifest.csv')
    return obj

def choose(obs,split,cap,seed,domain):
    rng=np.random.default_rng(seed);ids=[]
    frame=obs[(obs.split==split)&(obs.domain==domain)]
    for _,g in frame.groupby(['donor','cell_type'],sort=True,observed=True):
        arr=rng.permutation(obs.index.get_indexer(g.index));ids.extend(arr if cap==0 else arr[:cap])
    return np.array(sorted(ids),dtype=int)

def moments(x,obs):
    means=[];second=[]
    for _,g in obs.groupby('donor',observed=True):
        v=x[obs.index.get_indexer(g.index)].astype('float64');means.append(v.mean(0));second.append((v*v).mean(0))
    mean=np.mean(means,axis=0);sd=np.sqrt(np.maximum(np.mean(second,axis=0)-mean*mean,1e-8))
    return mean.astype('float32'),sd.astype('float32')

def pilot(out):
    a=prepare(out);obs=a.obs
    # Evaluation rows stay fixed across training sample sizes and seeds.
    evs=choose(obs,'validation',64,999,'SLE');evp=choose(obs,'validation',64,999,'Parse')
    es=a.X[evs].toarray();ep=a.X[evp].toarray();ms=obs.iloc[evs].copy();mp=obs.iloc[evp].copy()
    if set(obs.loc[(obs.split=='calibration')&(obs.domain=='SLE'),'donor'])&set(ms.donor):raise ValueError('SLE donor leakage')
    pd.concat([ms,mp]).to_csv(out/'fixed_evaluation_manifest.csv')
    refids=choose(obs,'calibration',256,1000,'Parse');ref=a.X[refids].toarray();refmeta=obs.iloc[refids]
    scaler=StandardScaler().fit(ref);pca=PCA(n_components=30,svd_solver='randomized',random_state=42).fit(scaler.transform(ref))
    import joblib
    joblib.dump((scaler,pca),out/'fixed_reference_projection.joblib')
    def embed(x):return pca.transform(scaler.transform(x)).astype('float32')
    zp=embed(ep);zb=embed(es)
    classifier=NearestCentroid().fit(embed(ref),refmeta.cell_type.astype(str))
    rows=[];details=[];sampling=[]
    for seed in [42,43,44]:
        for cap in [64,256,0]:
            si=choose(obs,'calibration',cap,seed,'SLE');pi=choose(obs,'calibration',cap,seed,'Parse')
            sm=obs.iloc[si];pm=obs.iloc[pi];sx=a.X[si].toarray();px=a.X[pi].toarray()
            params={}
            for ct in TYPES:
                m1,s1=moments(sx[sm.cell_type==ct],sm[sm.cell_type==ct]);m2,s2=moments(px[pm.cell_type==ct],pm[pm.cell_type==ct]);params[ct]=(m1,s1,m2,s2)
            for domain,indices in [('SLE',si),('Parse',pi)]:
                for (donor,ct),g in obs.iloc[indices].groupby(['donor','cell_type'],observed=True):sampling.append({'seed':seed,'cap':cap,'domain':domain,'donor':donor,'cell_type':ct,'n':len(g)})
            for method in ['unanchored','mean_shift_025','diagonal_025']:
                mapped=es.copy();clip=[]
                for ct in TYPES:
                    ix=np.flatnonzero((ms.cell_type==ct).to_numpy());m1,s1,m2,s2=params[ct]
                    if method!='unanchored':
                        scale=np.clip(s2/s1,.5,2) if method=='diagonal_025' else np.ones_like(s1)
                        raw=es[ix]+.25*(m2-m1+(es[ix]-m1)*(scale-1));mapped[ix]=np.clip(raw,0,14);clip.append(np.mean(raw!=mapped[ix]))
                    else:clip.append(0.)
                zs=embed(mapped);z=np.vstack([zp,zs]);typ=np.r_[mp.cell_type.astype(str),ms.cell_type.astype(str)];dom=np.r_[np.zeros(len(zp)),np.ones(len(zs))]
                batch=batch_asw(z,typ,dom);bio=(silhouette_score(z,typ)+1)/2
                sc=donor_centroids(zs,ms,'donor','cell_type');pc=donor_centroids(zp,mp,'donor','cell_type');auc=domain_auc(sc,pc)
                geom=[];corr=[];norm=[]
                for ct in TYPES:
                    ix=(ms.cell_type==ct).to_numpy();jx=(mp.cell_type==ct).to_numpy()
                    b=donor_centroids(es[ix],ms.loc[ix],'donor','cell_type');v=donor_centroids(mapped[ix],ms.loc[ix],'donor','cell_type');t=donor_centroids(ep[jx],mp.loc[jx],'donor','cell_type')
                    bg=np.stack(b.vector);vg=np.stack(v.vector);tg=np.stack(t.vector)
                    geometry=pearsonr(pdist(bg),pdist(vg)).statistic
                    profile=pearsonr(vg.mean(0),tg.mean(0)).statistic;ratio=np.linalg.norm(vg.mean(0))/np.linalg.norm(tg.mean(0))
                    geom.append(geometry);corr.append(profile);norm.append(ratio)
                    details.append({'seed':seed,'cap':cap,'method':method,'cell_type':ct,'profile_pearson':profile,'norm_ratio':ratio,'donor_preservation':geometry})
                row={'seed':seed,'cap':cap,'method':method,'n_sle_fit':len(si),'n_parse_fit':len(pi),'batch_asw_scaled':batch,'celltype_asw_scaled':bio,'domain_auc_donor_centroids':auc,'label_transfer_cell_macro_f1':f1_score(ms.cell_type.astype(str),classifier.predict(zs),average='macro'),'median_profile_pearson':np.median(corr),'median_norm_ratio':np.median(norm),'median_donor_preservation':np.median(geom),'max_clipping':max(clip)}
                rows.append(row);pd.DataFrame(rows).to_csv(out/'hvg_sampling_sensitivity.csv',index=False);pd.DataFrame(details).to_csv(out/'hvg_sampling_by_type.csv',index=False)
                logging.info('pilot %s',row)
    pd.DataFrame(sampling).to_csv(out/'calibration_counts.csv',index=False)
    (out/'PILOT_DONE').write_text('complete; exploratory, no automatic gate update or State prediction\n')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--outdir',type=Path,required=True);ap.add_argument('--stage',choices=['scib','pilot'],required=True);args=ap.parse_args();args.outdir.mkdir(parents=True,exist_ok=True)
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
    (scib_audit if args.stage=='scib' else pilot)(args.outdir)
if __name__=='__main__': main()
