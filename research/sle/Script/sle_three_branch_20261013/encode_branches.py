"""Read source CSR once per domain, encode both new branches with matched genes/rows."""
import numpy as np,pandas as pd,anndata as ad,scvi,torch
from common import *
from prepare import blocks
from scanvi_loading import load_frozen_reference
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013')
def main():
 scvi.settings.seed=42;models={}
 for b in ['unadapted','mapping']:
  ref=R/b/'reference';assert (ref/'scanvi/COMPLETE.json').exists()
  m=load_frozen_reference(ref);models[b]=m;log(f'Loaded {b}: classifier={m.n_labels}, latent=128')
 col=pd.read_csv(R/'joint/audit/gene_columns.tsv',sep='\t')
 for domain,path,matrix,cols in [('parse',PARSE,'X',col.parse_column),('sle',SLE,'raw/X',col.sle_column)]:
  o=pd.read_csv(R/f'joint/audit/{domain}_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False);ids=o.source_row.to_numpy(dtype='int64');stores={}
  progress=R/f'encode_{domain}_progress.json'
  hashes={b:sha(R/b/'reference/scanvi/model/model.pt') for b in models}
  if progress.exists():p=json.loads(progress.read_text());assert p['models']==hashes
  else:p={'next_source_row':0,'models':hashes,'complete':False}
  if p['complete']:continue
  for b in models:
   dest=R/b/f'encoded/{domain}_latent.npy'
   if p['next_source_row']:assert dest.exists(),'Missing partial latent'
   stores[b]=np.lib.format.open_memmap(dest,mode='r+' if dest.exists() else 'w+',dtype='float32',shape=(len(o),128))
  for right,lo,hi,x in blocks(path,matrix,ids,cols.to_numpy(),p['next_source_row'],8192):
   if x is not None:
    for b,m in models.items():
     obs=o.iloc[lo:hi][['reference_batch','scanvi_label']].copy()
     if b=='unadapted':obs['reference_batch']='Parse'
     q=ad.AnnData(x,obs=obs,var=pd.DataFrame(index=col.gene));v=m.get_latent_representation(adata=q,batch_size=1024).astype('float32');assert np.isfinite(v).all();stores[b][lo:hi]=v;stores[b].flush()
   p['next_source_row']=right;js(progress,p);log(f'encode both {domain} {hi}/{len(o)}')
  p['complete']=True;js(progress,p)
  for b in models:js(R/b/f'encoded/{domain}_COMPLETE.json',{'reference_hash':hashes[b],'cells':len(o)})
 log('MATCHED ALL-CELL ENCODING COMPLETE')
if __name__=='__main__':main()
