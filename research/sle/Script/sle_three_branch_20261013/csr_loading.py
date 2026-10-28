"""Normalize in-memory CSR indices once, not once per minibatch."""
import numpy as np
from scipy import sparse


def normalize_csr_indices(x):
    if not sparse.issparse(x) or x.format != 'csr':
        raise TypeError('Expected a CSR matrix')
    dtype = np.result_type(x.indptr.dtype, x.indices.dtype)
    if dtype.kind != 'i':
        raise TypeError('CSR indices must use signed integers')
    x.indices = x.indices.astype(dtype, copy=False)
    x.indptr = x.indptr.astype(dtype, copy=False)
    return x
