"""Append CSR blocks to one fit-only AnnData, with transactional block progress."""
import shutil,gc
import numpy as np,pandas as pd,h5py,anndata as ad
from scipy import sparse
from common import *

def global_indptr(local_indptr, offset):
 # Cast BEFORE adding; a local int32 block can wrap at the global 2**31 boundary.
 ptr=np.asarray(local_indptr,dtype=np.int64)
 assert ptr.ndim==1 and len(ptr)>0 and ptr[0]==0 and np.all(ptr[1:]>=ptr[:-1])
 assert 0<=int(offset)<=np.iinfo(np.int64).max-int(ptr[-1])
 return ptr[1:]+np.int64(offset)

def validate_committed(g, rows, nnz):
 assert len(g['data'])>=nnz and len(g['indices'])>=nnz and len(g['indptr'])>=rows+1
 previous=0
 for start in range(0,rows+1,1_000_000):
  ptr=np.asarray(g['indptr'][start:min(start+1_000_000,rows+1)],dtype=np.int64)
  assert ptr[0]>=previous and np.all(ptr[1:]>=ptr[:-1]) and ptr[-1]<=nnz,'Corrupt committed CSR pointers; repair before resuming'
  if start==0:assert ptr[0]==0
  previous=int(ptr[-1])
 assert previous==nnz,'CSR endpoint does not match committed nnz'

def blocks(path,matrix,selected,columns,start=0,block_rows=8192):
 with h5py.File(path) as f:
  g=f[matrix];assert g.attrs['encoding-type']=='csr_matrix';shape=tuple(int(v) for v in g.attrs['shape'])
  for left in range(start,shape[0],block_rows):
   right=min(left+block_rows,shape[0]);lo,hi=np.searchsorted(selected,[left,right]);x=None
   if hi>lo:
    ptr=np.asarray(g['indptr'][left:right+1],dtype='int64');a,b=int(ptr[0]),int(ptr[-1])
    x=sparse.csr_matrix((np.asarray(g['data'][a:b],dtype='float32'),np.asarray(g['indices'][a:b],dtype='int32'),ptr-a),shape=(right-left,shape[1]))
    x=x[selected[lo:hi]-left][:,columns].tocsr();x.sum_duplicates();x.sort_indices();x.eliminate_zeros()
    if not np.isfinite(x.data).all() or (x.data<0).any() or not np.allclose(x.data,np.round(x.data)):raise ValueError('Expected raw nonnegative integer counts')
   yield right,lo,hi,x

def main():
 c=contract();out=ROOT/'reference';out.mkdir(parents=True,exist_ok=True);done=out/'PREPARED.json'
 if done.exists():assert json.loads(done.read_text())['audit_sha256']==sha(ROOT/'audit/contract.json');log('Fit matrix already prepared');return
 for path,stat in c['sources'].items():assert Path(path).stat().st_size==stat['size'] and Path(path).stat().st_mtime_ns==stat['mtime_ns']
 col=pd.read_csv(ROOT/'audit/gene_columns.tsv',sep='\t');po=metadata('parse');so=metadata('sle');parts=[]
 for domain,o in [('parse',po),('sle',so)]:
  a=o[o.reference_eligible].copy();a.index=domain+'|'+a.index.astype(str);parts.append(a[['donor','cell_type','cytokine','cohort','analysis_state','reference_batch','scanvi_label','source_row']])
 fitobs=pd.concat(parts);fitobs.index.name='barcode';assert fitobs.index.is_unique
 for k in fitobs.columns:
  if k!='source_row':fitobs[k]=fitobs[k].astype('category')
 path=out/'fit.partial.h5ad';final=out/'fit.h5ad';progress=out/'prepare_progress.json'
 if final.exists():
  with h5py.File(final) as f:
   g=f['X'];nnz=len(g['data']);assert tuple(g.attrs['shape'])==(len(fitobs),c['n_genes']) and len(g['indptr'])==len(fitobs)+1
   validate_committed(g,len(fitobs),nnz)
  js(done,{'audit_sha256':sha(ROOT/'audit/contract.json'),'n_cells':len(fitobs),'n_genes':c['n_genes'],'nnz':nnz,'csr_memory_bytes':nnz*8+(len(fitobs)+1)*8,'recovered_after_rename':True});return
 if not path.exists():
  need=c['fit_matrix_upper_bytes']+20*2**30;free=shutil.disk_usage(out).free
  assert free>need,f'Insufficient disk: conservative need {need/2**30:.1f}GiB, free {free/2**30:.1f}GiB'
  log(f'Create fit-only file n_cells={len(fitobs):,}, genes={c["n_genes"]}; CSR upper={c["fit_matrix_upper_bytes"]/2**30:.1f}GiB')
  a=ad.AnnData(sparse.csr_matrix((len(fitobs),c['n_genes']),dtype='float32'),obs=fitobs,var=pd.DataFrame(index=col.gene));a.write_h5ad(path);del a
  with h5py.File(path,'r+') as f:
   g=f['X']
   for key,dtype in [('data','float32'),('indices','int32'),('indptr','int64')]:
    del g[key];ds=g.create_dataset(key,shape=(1 if key=='indptr' else 0,),maxshape=(None,),dtype=dtype,chunks=(65536,),compression='lzf')
    if key=='indptr':ds[0]=0
  js(progress,{'domain':0,'next_source_row':0,'rows':0,'nnz':0})
 p=json.loads(progress.read_text())
 with h5py.File(path,'r+') as f:
  g=f['X'];validate_committed(g,p['rows'],p['nnz']);g['data'].resize((p['nnz'],));g['indices'].resize((p['nnz'],));g['indptr'].resize((p['rows']+1,))
  for domain,(src,matrix,o,cc) in enumerate([(PARSE,'X',po,col.parse_column),(SLE,'raw/X',so,col.sle_column)]):
   if domain<p['domain']:continue
   selected=o.loc[o.reference_eligible,'source_row'].to_numpy(dtype='int64');start=p['next_source_row'] if domain==p['domain'] else 0
   for right,lo,hi,x in blocks(src,matrix,selected,cc.to_numpy(),start,int(os.environ.get('ROW_BLOCK','8192'))):
    if x is not None:
     rows,nnz=p['rows'],p['nnz'];end=nnz+x.nnz;ptr=global_indptr(x.indptr,nnz)
     for key,values in [('data',x.data),('indices',x.indices)]:g[key].resize((end,));g[key][nnz:end]=values
     g['indptr'].resize((rows+x.shape[0]+1,));g['indptr'][rows+1:]=ptr;p['rows']+=x.shape[0];p['nnz']=end
    f.flush();p.update(domain=domain,next_source_row=right);js(progress,p);log(f'prepare domain={domain} source={right:,} fit_rows={p["rows"]:,} nnz={p["nnz"]:,}')
   p.update(domain=domain+1,next_source_row=0);js(progress,p)
  assert p['rows']==len(fitobs);assert len(g['indptr'])==len(fitobs)+1;validate_committed(g,p['rows'],p['nnz'])
 path.replace(final);js(done,{'audit_sha256':sha(ROOT/'audit/contract.json'),'n_cells':len(fitobs),'n_genes':c['n_genes'],'nnz':p['nnz'],'csr_memory_bytes':p['nnz']*8+(len(fitobs)+1)*8});log('REFERENCE DATA PREPARED')
if __name__=='__main__':main()
