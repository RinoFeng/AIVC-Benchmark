"""Engineering regression only; not a scientific training experiment."""
import numpy as np
from scipy import sparse
from csr_loading import normalize_csr_indices
x=sparse.csr_matrix(np.arange(60,dtype=np.float32).reshape(12,5))
x.indptr=x.indptr.astype(np.int64)
x.indices=x.indices.astype(np.int32)
expected=x.toarray().copy(); data=x.data
normalize_csr_indices(x)
assert x.indices.dtype==x.indptr.dtype==np.dtype('int64')
assert x.data is data
for rows in ([9,1,9,0],[],[11,2,5]):
 np.testing.assert_array_equal(x[rows].toarray(),expected[rows])
indices=x.indices; normalize_csr_indices(x); assert x.indices is indices
print('PASS: mixed-index CSR normalized once; unchanged values, row order, duplicates, empty slice, idempotence')
