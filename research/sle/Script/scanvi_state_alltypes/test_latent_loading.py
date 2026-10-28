"""Engineering-only preload equivalence test."""
import tempfile
from pathlib import Path
import numpy as np
from latent_loading import load_latent
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'latent.npy'
    a=np.random.default_rng(42).normal(size=(25,128)).astype('float32')
    np.save(p,a)
    mmap=load_latent(p); ram=load_latent(p,True)
    assert isinstance(mmap,np.memmap) and not isinstance(ram,np.memmap)
    ids=np.array([[3,1,3],[9,0,24]])
    np.testing.assert_array_equal(ram[ids],mmap[ids])
    np.testing.assert_array_equal(ram,a)
    try:load_latent(p,True,max_gib=0)
    except MemoryError:pass
    else:raise AssertionError('Memory limit ignored')
print('PASS: preload/mmap identical; duplicate shuffled rows preserved; RAM budget checked')
