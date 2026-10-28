#!/usr/bin/env python3
"""All-donor control integration diagnostics; not State input validation."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ.setdefault(key, '8')
import argparse, json, logging
from pathlib import Path
import h5py, numpy as np, pandas as pd, anndata as ad, scanpy as sc
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sle_validation_utils import read_column, gene_symbols
from prepare_sle_state_hvg_pilot import build_projection, extract_normalized_rows

ROOT=Path('/data/zyfeng/State')
PARSE=ROOT/'Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad'
PROTEIN=ROOT/'Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad'
SLE=Path('/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad')
P_MAP={'B Intermediate/Memory':'B','B Naive':'B','CD4 Memory':'CD4 T','CD4 Naive':'CD4 T','Treg':'CD4 T','CD8 Memory':'CD8 T','CD8 Naive':'CD8 T','CD14 Mono':'Classical mono','CD16 Mono':'Nonclassical mono','NK':'NK','NK CD56bright':'NK','cDC':'cDC','pDC':'pDC','Plasmablast':'Plasmablast','HSPC':'Progenitor'}
S_MAP={'B cell':'B','CD4-positive, alpha-beta T cell':'CD4 T','CD8-positive, alpha-beta T cell':'CD8 T','classical monocyte':'Classical mono','non-classical monocyte':'Nonclassical mono','natural killer cell':'NK','conventional dendritic cell':'cDC','plasmacytoid dendritic cell':'pDC','plasmablast':'Plasmablast','progenitor cell':'Progenitor'}

def sample(path, domain, cap, out):
    with h5py.File(path,'r') as f:
        keys=['donor','cell_type','cytokine'] if domain=='Parse PBS' else ['donor_id','cell_type','disease','Processing_Cohort']
        frame=pd.DataFrame({k:read_column(f['obs'],k) for k in keys})
    keep=frame[keys[2]].eq('PBS' if domain=='Parse PBS' else 'normal')
    frame=frame.loc[keep].rename(columns={keys[0]:'donor','cell_type':'original_cell_type'})
    rng=np.random.default_rng(42); rows=[]; counts=[]
    for (d,c),g in frame.groupby(['donor','original_cell_type'],sort=True,observed=True):
        n=min(cap,len(g)); rows.extend(rng.choice(g.index.to_numpy(),n,replace=False))
        counts.append({'domain':domain,'donor':d,'original_cell_type':c,'available':len(g),'sampled':n})
    selected=frame.loc[sorted(rows)].copy(); selected['source_row']=selected.index
    selected['domain']=domain
    selected['cohort']=selected['Processing_Cohort'] if 'Processing_Cohort' in selected else 'Parse'
    selected['cell_type']=selected.original_cell_type.map(P_MAP if domain=='Parse PBS' else S_MAP).fillna('Unmatched')
    selected.index=[('parse_' if domain=='Parse PBS' else 'sle_')+str(i) for i in selected.index]
    pd.DataFrame(counts).to_csv(out/f'{domain.split()[0]}_stratum_counts.csv',index=False)
    selected.to_csv(out/f'{domain.split()[0]}_sampling_manifest.csv')
    return selected

def prepare(out):
    cache=out/'control_pca.h5ad'
    if cache.exists(): return ad.read_h5ad(cache)
    p=sample(PARSE,'Parse PBS',500,out); s=sample(SLE,'SLE Healthy',100,out)
    with h5py.File(PARSE,'r') as f, h5py.File(SLE,'r') as g, h5py.File(PROTEIN,'r') as prot:
        pg=gene_symbols(f); sg=gene_symbols(g,'raw/var')
        genes=[str(x) for x in pg if x in set(sg)]
        if len(genes)!=len(set(genes)): raise ValueError('Duplicate Parse gene symbols')
        ix=pd.Index(pg).get_indexer(genes)
        np.savetxt(out/'evaluation_genes.txt',genes,fmt='%s')
        xp=np.empty((len(p),len(genes)),dtype='float32'); rows=p.source_row.to_numpy()
        for start in range(0,len(rows),128):
            xp[start:start+128]=f['X'][rows[start:start+128],:][:,ix]
            if start%8192==0: logging.info('Parse extracted %s/%s',start,len(rows))
        projection,mapping=build_projection(sg,genes,{})
        mapping.to_csv(out/'gene_mapping.csv',index=False)
        universe=set(gene_symbols(prot)); lib=np.array([i for i,x in enumerate(sg) if x in universe])
        xs=extract_normalized_rows(g,s.source_row.to_numpy(),projection,4096,10000,lib).toarray()
    if not np.isfinite(xp).all() or not np.isfinite(xs).all(): raise ValueError('Nonfinite expression')
    scaler=StandardScaler().fit(xp)
    pca=PCA(n_components=30,svd_solver='randomized',random_state=42)
    zp=pca.fit_transform(scaler.transform(xp)).astype('float32')
    zs=pca.transform(scaler.transform(xs)).astype('float32')
    import joblib
    joblib.dump({'scaler':scaler,'pca':pca,'genes':genes},out/'evaluation_projection.joblib')
    obj=ad.AnnData(X=np.vstack([zp,zs]),obs=pd.concat([p,s]).fillna('NA'))
    obj.uns['contract']='All donors; cap per original donor/type 500 Parse,100 SLE; controls only; Parse-fitted scaled PCA; SLE log1p protein-overlap normalize_total 10000; no State gate'
    obj.write_h5ad(cache)
    return obj

def figure(obj,name,out):
    xy=obj.obsm['X_umap']; fig,axes=plt.subplots(1,3,figsize=(23,7))
    order=np.random.default_rng(42).permutation(obj.n_obs)
    for ax,col,title in zip(axes,['domain','cell_type','cohort'],['Dataset','Coarse cell type (provisional mapping)','Processing cohort']):
        cats=sorted(obj.obs[col].astype(str).unique()); palette=plt.get_cmap('tab20')
        for i,c in enumerate(cats):
            ids=order[obj.obs[col].astype(str).to_numpy()[order]==c]
            color={'Parse PBS':'#2166AC','SLE Healthy':'#D6604D'}.get(c,palette(i))
            ax.scatter(xy[ids,0],xy[ids,1],s=1,alpha=.3,color=color,rasterized=True,label=c)
        ax.set(title=title,xlabel='UMAP 1',ylabel='UMAP 2'); ax.tick_params(labelsize=11)
        ax.legend(loc='upper center',bbox_to_anchor=(.5,-.13),ncol=2,markerscale=7,fontsize=11,frameon=False)
    fig.suptitle(f'{name} | all-donor controls | n={obj.n_obs:,}',fontsize=20)
    fig.subplots_adjust(bottom=.34,wspace=.3,top=.88)
    fig.savefig(out/f'{name}.png',dpi=180,bbox_inches='tight'); fig.savefig(out/f'{name}.pdf',bbox_inches='tight'); plt.close(fig)

def metrics(obj,name):
    graph=obj.obsp['distances'].tocsr(); obs=obj.obs
    dom=obs.domain.to_numpy(); typ=obs.cell_type.to_numpy(); mix=np.full(obj.n_obs,np.nan); purity=mix.copy()
    for i in range(obj.n_obs):
        ns=graph.indices[graph.indptr[i]:graph.indptr[i+1]]; ns=ns[ns!=i]
        if len(ns): mix[i]=np.mean(dom[ns]!=dom[i]); purity[i]=np.mean(typ[ns]==typ[i])
    rows=obs[['domain','donor','cohort','cell_type']].copy(); rows['mix']=mix; rows['purity']=purity
    rows['method']=name
    return rows.groupby(['method','domain','donor','cohort','cell_type'],observed=True).agg(mix=('mix','mean'),purity=('purity','mean'),n=('mix','size')).reset_index()

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--outdir',type=Path,required=True); args=ap.parse_args(); out=args.outdir; out.mkdir(parents=True,exist_ok=True)
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
    sc.settings.verbosity=2
    base=prepare(out)
    for name in ['Uncorrected','Harmony','BBKNN']:
        if (out/f'{name}.done').exists(): continue
        logging.info('START %s n=%d',name,base.n_obs)
        obj=base.copy(); obj.obsm['X_eval']=obj.X.copy()
        if name=='Harmony':
            import harmonypy
            result=harmonypy.run_harmony(obj.X,obj.obs,'domain',max_iter_harmony=20,random_state=42,ncores=8)
            z=np.asarray(result.Z_corr); obj.obsm['X_eval']=z if z.shape[0]==obj.n_obs else z.T
        if name=='BBKNN':
            import bbknn
            bbknn.bbknn(obj,batch_key='domain',use_rep='X_eval',neighbors_within_batch=10,n_pcs=30,annoy_n_trees=20)
        else: sc.pp.neighbors(obj,use_rep='X_eval',n_neighbors=30,random_state=42,transformer='pynndescent')
        sc.tl.umap(obj,random_state=42,min_dist=.25,maxiter=200)
        metrics(obj,name).to_csv(out/f'{name}_donor_metrics.csv',index=False)
        figure(obj,name,out); obj.write_h5ad(out/f'{name}_embedding.h5ad')
        (out/f'{name}.done').write_text('complete\n'); logging.info('DONE %s',name)
    (out/'ALL_DONE').write_text('complete\n')
if __name__=='__main__': main()
