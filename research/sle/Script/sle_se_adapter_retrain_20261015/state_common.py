from common import *
import h5py
TYPES=json.loads((R/'contract.json').read_text())['types']
write_json=js;digest=sha

def load_data(preload=True):
 c=json.loads((R/'contract.json').read_text());assert c['parse']['mtime_ns']==PARSE.stat().st_mtime_ns
 assert sha(R/'adapter.npz')==c['adapter_sha256']
 o=pd.read_csv(R/'train_metadata.tsv.gz',sep='\t',keep_default_na=False)
 n=c['n_parse'];needed=len(o)*2058*4
 available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))*1024
 assert needed+30*2**30<available, f'Need RAM {needed/2**30+30:.1f} GiB'
 log(f'Preload native SE sequentially: {needed/2**30:.1f} GiB; no duplicated h5ad')
 z=np.empty((len(o),2058),dtype='float32')
 with h5py.File(PARSE) as f:
  ds=f['obsm/X_state']
  for st in range(0,n,8192):
   end=min(n,st+8192);ds.read_direct(z,source_sel=np.s_[st:end,:],dest_sel=np.s_[st:end,:]);assert np.isfinite(z[st:end]).all()
   if st%262144==0:log(f'Preload Parse SE {end}/{n}')
 sx=np.load(OLD/'sle_all_healthy_x_state.npy',mmap_mode='r');aux=o.iloc[n:]
 for st in range(0,len(aux),8192):
  g=aux.iloc[st:st+8192];v=np.asarray(sx[g.source_index.to_numpy()])
  z[n+st:n+st+len(g)]=transform(v,g.cell_type.to_numpy()) if BRANCH=='diagonal' else v
 log('SE preload complete');return o,z
