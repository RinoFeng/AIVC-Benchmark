"""One-time repair of the verified 2026-10-08 int32 overflow boundary block."""
import fcntl
import numpy as np,pandas as pd,h5py
from common import *
from prepare import blocks,global_indptr,validate_committed

def main():
 lock=open(ROOT/'pipeline.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 ref=ROOT/'reference';p=json.loads((ref/'prepare_progress.json').read_text())
 expected={'domain':0,'next_source_row':1957888,'rows':1252928,'nnz':2147884137}
 assert p==expected,'Only the independently verified boundary checkpoint can be repaired by this script'
 left=1949696;before_rows=1246694;before_nnz=2138512013
 col=pd.read_csv(ROOT/'audit/gene_columns.tsv',sep='\t').parse_column.to_numpy()
 with h5py.File(PARSE) as src:
  d=src['obs/donor'];cats=np.asarray(d['categories'].asstr()[:]);donors=cats[d['codes'][left:p['next_source_row']]]
  selected=np.flatnonzero(np.isin(donors,list(TRAIN)))+left
 gen=blocks(PARSE,'X',selected,col,start=left,block_rows=8192)
 right,lo,hi,x=next(gen);gen.close()
 assert right==p['next_source_row'] and len(selected)==p['rows']-before_rows and x.nnz==p['nnz']-before_nnz
 corrected=global_indptr(x.indptr,before_nnz)
 backup=ref/'int32_boundary_repair';backup.mkdir(exist_ok=True)
 with h5py.File(ref/'fit.partial.h5ad','r+') as f:
  g=f['X'];ptr=g['indptr'][:p['rows']+1]
  assert ptr[0]==0 and np.all(ptr[1:before_rows+1]>=ptr[:before_rows]) and int(ptr[before_rows])==before_nnz
  assert np.array_equal(f['obs/source_row'][before_rows:p['rows']],selected)
  # Independently verify the expression values and column order, not just row counts.
  for s in range(0,x.nnz,1_000_000):
   e=min(s+1_000_000,x.nnz)
   assert np.array_equal(g['data'][before_nnz+s:before_nnz+e],x.data[s:e])
   assert np.array_equal(g['indices'][before_nnz+s:before_nnz+e],x.indices[s:e])
  bad=int(np.count_nonzero(ptr[before_rows+1:]!=corrected));negative=int((ptr<0).sum())
  # The only permitted discrepancy is the proven int32 wrap in this last committed block.
  wrapped=corrected.astype(np.int32).astype(np.int64)
  assert np.array_equal(ptr[before_rows+1:],wrapped) or np.array_equal(ptr[before_rows+1:],corrected)
  if not (backup/'indptr_before.npy').exists():
   np.save(backup/'indptr_before.npy',g['indptr'][:]);js(backup/'progress_before.json',p)
  uncommitted={'data':len(g['data'])-p['nnz'],'indices':len(g['indices'])-p['nnz'],'pointers':len(g['indptr'])-(p['rows']+1)}
  g['indptr'][before_rows+1:p['rows']+1]=corrected
  validate_committed(g,p['rows'],p['nnz'])
  for k in ['data','indices']:g[k].resize((p['nnz'],))
  g['indptr'].resize((p['rows']+1,));f.flush()
  validate_committed(g,p['rows'],p['nnz'])
  result={'checkpoint':p,'source_block':[left,right],'source_rows_match':True,'source_values_and_columns_exact_match':True,'negative_committed_pointers_before':negative,'corrected_pointer_count':bad,'discarded_uncommitted_tail':uncommitted,'all_committed_pointers_monotonic':True,'source_files_unchanged':True}
  js(backup/'REPAIR_COMPLETE.json',result);log(json.dumps(result,indent=2))
if __name__=='__main__':main()
