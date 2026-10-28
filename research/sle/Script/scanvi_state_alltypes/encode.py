"""Frozen full-reference encoding: all Parse and SLE, including unlabeled queries."""
import numpy as np,pandas as pd,anndata as ad,scvi,torch
from common import *
from prepare import blocks

def load_model():
 a=ad.read_h5ad(ROOT/'reference/loading_reference.h5ad')
 return scvi.model.SCANVI.load(ROOT/'reference/scanvi/model',adata=a,accelerator='gpu')

def main():
 c=contract();assert (ROOT/'reference/scanvi/COMPLETE.json').exists();m=load_model();m.module.eval();scvi.settings.seed=42
 col=pd.read_csv(ROOT/'audit/gene_columns.tsv',sep='\t');out=ROOT/'encoded';out.mkdir(exist_ok=True)
 for domain,path,matrix,cc in [('parse',PARSE,'X',col.parse_column),('sle',SLE,'raw/X',col.sle_column)]:
  mark=out/f'{domain}_COMPLETE.json'
  if mark.exists():assert json.loads(mark.read_text())['reference_hash']==sha(ROOT/'reference/scanvi/model/model.pt');continue
  o=metadata(domain);ids=o.source_row.to_numpy(dtype='int64');progress=out/f'{domain}_progress.json';start=json.loads(progress.read_text())['next_source_row'] if progress.exists() else 0
  dest=out/f'{domain}_latent.npy';partial=dest if dest.exists() else out/f'{domain}_latent.partial.npy'
  z=np.lib.format.open_memmap(partial,mode='r+' if partial.exists() else 'w+',dtype='float32',shape=(len(o),128))
  for right,lo,hi,x in blocks(path,matrix,ids,cc.to_numpy(),start,int(os.environ.get('ROW_BLOCK','8192'))):
   if x is not None:
    q=ad.AnnData(x,obs=o.iloc[lo:hi][['reference_batch','scanvi_label']].copy(),var=pd.DataFrame(index=col.gene))
    v=m.get_latent_representation(adata=q,batch_size=int(os.environ.get('ENCODE_BATCH','1024'))).astype('float32');assert np.isfinite(v).all();z[lo:hi]=v
   z.flush();js(progress,{'next_source_row':right,'encoded_cells':int(hi)});log(f'encode {domain} {hi:,}/{len(o):,}')
  assert np.isfinite(z).all();z.flush();del z;partial.replace(dest);js(mark,{'n_cells':len(o),'latent_dim':128,'all_cells':True,'reference_hash':sha(ROOT/'reference/scanvi/model/model.pt')})
 log('ALL-TYPE FULL ENCODING COMPLETE')
if __name__=='__main__':main()
