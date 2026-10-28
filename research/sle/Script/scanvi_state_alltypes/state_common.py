import common as alltype
from common import *
import numpy as np,pandas as pd
from latent_loading import load_latent
ROOT=alltype.ROOT/'state';TYPES=alltype.contract()['types']
write_json=js;digest=sha

def load_data(preload=False):
 assert (ROOT/'data/COMPLETE.json').exists()
 o=pd.read_csv(ROOT/'data/metadata.tsv.gz',sep='\t',index_col=0).reset_index(drop=True)
 log(f'Loading State latent: preload={preload}')
 z=load_latent(ROOT/'data/latent.npy',preload=preload,max_gib=float(os.environ.get('STATE_LATENT_MAX_GIB','16')));assert len(o)==len(z)
 log(f'State latent ready: shape={z.shape}, size={z.nbytes/2**30:.2f} GiB, in_memory={not isinstance(z,np.memmap)}')
 return o,z

def setup():
 assert (alltype.ROOT/'qc/ENGINEERING_PASS.json').exists()
 target=ROOT/'data';target.mkdir(parents=True,exist_ok=True)
 links={'metadata.tsv.gz':alltype.ROOT/'audit/parse_metadata.tsv.gz','latent.npy':alltype.ROOT/'encoded/parse_latent.npy','contract.json':alltype.ROOT/'reference/training_contract.json'}
 for name,src in links.items():
  dest=target/name
  if not dest.exists():dest.symlink_to(src)
  else:assert dest.resolve()==src.resolve()
 js(target/'COMPLETE.json',{'all_types':TYPES,'reference':str(alltype.ROOT/'reference/scanvi/model'),'reference_sha256':sha(alltype.ROOT/'reference/scanvi/model/model.pt')})
if __name__=='__main__':setup()
