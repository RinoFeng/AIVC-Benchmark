"""Engineering regression for NumPy-valued CSR shape, last block and JSON resume."""
import tempfile,json
from pathlib import Path
import numpy as np,h5py
from scipy import sparse
from anndata.io import write_elem
from common import js
from prepare import blocks
with tempfile.TemporaryDirectory() as folder:
 root=Path(folder);path=root/'toy.h5ad'
 with h5py.File(path,'w') as f:write_elem(f,'X',sparse.csr_matrix(np.arange(15,dtype='float32').reshape(5,3)))
 seen=[]
 for right,lo,hi,x in blocks(path,'X',np.arange(5),np.arange(3),block_rows=3):
  assert type(right) is int;seen.append(right)
  js(root/'progress.json',dict(next_source_row=right,rows=np.int64(hi),nnz=np.int64(10_600_000_000),array=np.array([1,2]),finite=np.bool_(True)))
 assert seen==[3,5]
 result=json.loads((root/'progress.json').read_text());assert result['next_source_row']==5 and result['nnz']==10_600_000_000
 assert not (root/'progress.json.tmp').exists()
 print('PASS last partial block, int64 nnz, numpy scalars/array, atomic JSON checkpoint')
