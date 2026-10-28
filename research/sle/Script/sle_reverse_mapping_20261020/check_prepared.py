from scanvi_reverse import *
rng=np.random.default_rng(42)
for name in ['reference','query']:
 a=ad.read_h5ad(OUT/f'{name}.h5ad',backed='r')
 with h5py.File(FIT) as f:
  g=f['X'];shape=tuple(g.attrs['shape'])
  for i in rng.choice(len(a),3,replace=False):
   row=int(a.obs.iloc[i].fit_row);lo,hi=g['indptr'][row:row+2];x=sparse.csr_matrix((g['data'][lo:hi],g['indices'][lo:hi],np.array([0,hi-lo])),shape=(1,shape[1]))
   assert (x!=a.X[int(i)]).nnz==0
 log(f'Exact matrix equality verified: {name} 3 random rows');a.file.close()
ref=pd.read_csv(OUT/'reference_counts.csv');query=pd.read_csv(OUT/'query_counts.csv')
assert ref.cells.sum()==69750 and query.cells.sum()==343935
js(OUT/'PREPARED_VERIFIED.json',{'checks':'Exact original CSR equality on 3 random rows per fitting arm; all held-out gene/donor/type metadata checked during preparation','seed':42})
