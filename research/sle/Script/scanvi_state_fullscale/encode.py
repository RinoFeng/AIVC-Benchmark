"""Stream raw Parse CSR counts through the frozen six-type scANVI reference."""
import os,json
import numpy as np,pandas as pd,h5py,anndata as ad,scvi
from anndata.io import read_elem
from scipy import sparse
from common import *
sys.path.insert(0,'/data/zyfeng/State/Script/scanvi_state_external')
from frozen_reference import load_reference

def main():
    out=ROOT/'data';out.mkdir(parents=True,exist_ok=True)
    block=int(os.environ.get('ROW_BLOCK','8192'));assert block>0
    genes=(BASE/'scanvi_gene_space_ablation_20260924/data/balanced6000/genes.txt').read_text().splitlines()
    contract=dict(source=str(SOURCE),size=SOURCE.stat().st_size,mtime_ns=SOURCE.stat().st_mtime_ns,genes=genes,types=TYPES,reference=str(REF),model_hash=digest(REF/'scanvi_model/model.pt'),block=block)
    cp=out/'contract.json'
    if cp.exists(): assert json.loads(cp.read_text())==contract,'Input/encoding contract changed; use a new STATE_RUN'
    else: write_json(cp,contract)
    if (out/'COMPLETE.json').exists():log('Encoding already complete');return
    with h5py.File(SOURCE) as f:
        obs=read_elem(f['obs']);var=read_elem(f['var']);assert obs.index.is_unique and var.index.is_unique
        cols=var.index.get_indexer(genes);assert (cols>=0).all()
        sel=np.flatnonzero(obs.cell_type.astype(str).isin(TYPES));meta=obs.iloc[sel][['donor','cell_type','cytokine']].copy()
        assert set(meta.donor.astype(str))==TRAIN|TEST|{'Donor1'}
        meta['split']=np.where(meta.donor.astype(str).isin(TRAIN),'train',np.where(meta.donor.astype(str).eq('Donor1'),'val','test'));meta['source_row']=sel
        assert meta.cytokine.nunique()==91
        meta.to_csv(out/'metadata.tsv.gz',sep='\t');meta.groupby(['split','donor','cell_type','cytokine'],observed=True).size().rename('n_cells').to_csv(out/'group_counts.csv')
        log(f'Full six-type cells={len(sel):,}; latent disk GiB={len(sel)*128*4/2**30:.2f}; no cell cap')
        progress=out/'progress.json';start=json.loads(progress.read_text())['next_source_row'] if progress.exists() else 0
        path=out/'latent.npy' if (out/'latent.npy').exists() else out/'latent.partial.npy';z=np.lib.format.open_memmap(path,mode='r+' if path.exists() else 'w+',dtype='float32',shape=(len(sel),128))
        scvi.settings.seed=42;model=load_reference();model.module.eval();g=f['X'];assert g.attrs['encoding-type']=='csr_matrix'
        for left in range(start,len(obs),block):
            right=min(left+block,len(obs));lo,hi=np.searchsorted(sel,[left,right])
            if hi>lo:
                ptr=np.asarray(g['indptr'][left:right+1],dtype='int64');a,b=int(ptr[0]),int(ptr[-1])
                x=sparse.csr_matrix((np.asarray(g['data'][a:b],dtype='float32'),np.asarray(g['indices'][a:b]),ptr-a),shape=(right-left,len(var)))
                x=x[sel[lo:hi]-left][:,cols].tocsr();assert np.isfinite(x.data).all() and (x.data>=0).all() and np.allclose(x.data,np.round(x.data)), 'Expected raw integer counts'
                q=ad.AnnData(x,obs=meta.iloc[lo:hi].copy(),var=pd.DataFrame(index=genes));q.layers['counts']=q.X
                q.obs['reference_batch']=pd.Categorical(['Parse']*len(q),categories=['Parse','SLE']);q.obs['scanvi_label']=pd.Categorical(q.obs.cell_type.astype(str),categories=TYPES+['Unknown'])
                v=model.get_latent_representation(adata=q,batch_size=int(os.environ.get('ENCODE_BATCH','1024'))).astype('float32');assert np.isfinite(v).all();z[lo:hi]=v
            z.flush();write_json(progress,{'next_source_row':right,'encoded_rows':int(hi)})
            log(f'encode source={right:,}/{len(obs):,} output={hi:,}/{len(sel):,}')
        # The cached sample provides an independent row/gene/batch registration check.
        old=pd.read_csv(REF/'parse_metadata.tsv.gz',sep='\t',index_col=0);ix=meta.index.get_indexer(old.index);assert (ix>=0).all()
        ids=np.random.default_rng(42).choice(len(ix),min(4096,len(ix)),replace=False)
        cached=np.load(REF/'parse_latent_scanvi.npy',mmap_mode='r');err=float(np.max(abs(z[ix[ids]]-cached[ids])))
        assert err<.01,f'Frozen encoding mismatch: {err}'
        z.flush();del z;path.replace(out/'latent.npy');write_json(out/'COMPLETE.json',{'n_cells':len(sel),'cached_max_abs_error':err,'cell_cap':None,'types':TYPES})
        log('ENCODING COMPLETE')
if __name__=='__main__':main()
