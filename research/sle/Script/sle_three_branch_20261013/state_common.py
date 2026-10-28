import common as alltype
from common import *
import numpy as np,pandas as pd
from latent_loading import load_latent
ROOT=alltype.ROOT/'state';TYPES=alltype.contract()['types'];write_json=js;digest=sha

def load_data(preload=False):
 assert (ROOT/'data/COMPLETE.json').exists()
 o=pd.read_csv(ROOT/'data/metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False).reset_index(drop=True)
 z=load_latent(ROOT/'data/latent.npy',preload=preload,max_gib=16);assert len(o)==len(z)
 return o,z

def setup():
 ready=json.loads((ROOT/'INPUT_READY.json').read_text())
 assert ready['reference']==sha(alltype.ROOT/'reference/scanvi/model/model.pt')
 assert ready['protocol']==sha(alltype.ROOT.parent/'experiment_contract.json')
 out=ROOT/'data';out.mkdir(parents=True,exist_ok=True)
 expected={'reference':sha(alltype.ROOT/'reference/scanvi/model/model.pt'),'protocol':sha(alltype.ROOT.parent/'experiment_contract.json')}
 if (out/'COMPLETE.json').exists():assert json.loads((out/'COMPLETE.json').read_text())==expected;return
 log('Read Parse metadata for State setup');po=alltype.metadata('parse').reset_index(drop=True)
 log('Read SLE metadata for State setup');so=alltype.metadata('sle').reset_index(drop=True)
 mask=so.reference_eligible & so.cell_type.isin(TYPES) & so.donor.ne('ICC_control')
 assert so.loc[mask,'analysis_state'].eq('Healthy').all()
 aux=so.loc[mask].copy();aux['donor']='SLE_C'+aux.cohort+'_'+aux.donor;aux['cytokine']='PBS';aux['split']='train';aux['source_domain']='SLE'
 po['source_domain']='Parse';o=pd.concat([po,aux],ignore_index=True);log(f'Write combined State metadata: {len(o):,} cells');o.to_csv(out/'metadata.tsv.gz',sep='\t')
 dest=out/'latent.npy';temp=out/'latent.partial.npy';z=np.lib.format.open_memmap(temp,mode='w+',dtype='float32',shape=(len(o),128))
 for name,indices,offset in [('parse',None,0),('sle',np.flatnonzero(mask),len(po))]:
  a=np.load(alltype.ROOT/f'encoded/{name}_latent.npy',mmap_mode='r');ids=np.arange(len(a)) if indices is None else indices
  for start in range(0,len(ids),65536):z[offset+start:offset+start+len(ids[start:start+65536])]=a[ids[start:start+65536]]
 z.flush();del z;temp.replace(dest);js(out/'contract.json',expected);js(out/'COMPLETE.json',expected)
 log(f'State setup: Parse={len(po)}, SLE Healthy auxiliary={len(aux)}; no disease targets')
if __name__=='__main__':setup()
