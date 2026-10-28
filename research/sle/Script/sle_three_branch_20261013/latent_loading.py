"""Sequential RAM preload for training; leave the immutable latent file unchanged."""
import numpy as np


def load_latent(path, preload=False, max_gib=16):
    z = np.load(path, mmap_mode='r')
    if z.ndim != 2 or z.shape[1] != 128 or z.dtype != np.float32:
        raise ValueError(f'Unexpected latent shape/dtype: {z.shape}, {z.dtype}')
    if preload:
        if z.nbytes > max_gib * 2**30:
            raise MemoryError(f'Latent requires {z.nbytes / 2**30:.2f} GiB, limit={max_gib}')
        z = np.array(z, dtype=np.float32, order='C', copy=True)
    return z
