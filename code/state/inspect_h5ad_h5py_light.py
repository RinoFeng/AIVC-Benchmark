#!/usr/bin/env python
from __future__ import annotations
import argparse, time
from pathlib import Path
import h5py


def log(msg):
    print(f"[{time.strftime('%F %T')}] {msg}", flush=True)

p=argparse.ArgumentParser()
p.add_argument('h5ad')
p.add_argument('--read-obs-cell-type', action='store_true')
args=p.parse_args()
path=Path(args.h5ad)
log(f'open start {path} size_gib={path.stat().st_size/(1024**3):.1f}')
t0=time.time()
with h5py.File(path, 'r') as f:
    log(f'open done elapsed_sec={time.time()-t0:.2f}')
    log(f'root keys={list(f.keys())}')
    if 'X' in f:
        x=f['X']
        log(f'X type={type(x).__name__} shape={getattr(x,"shape",None)} dtype={getattr(x,"dtype",None)} chunks={getattr(x,"chunks",None)} compression={getattr(x,"compression",None)}')
        log(f'X attrs={dict(x.attrs)}')
    if 'layers' in f:
        log(f'layers keys={list(f["layers"].keys())}')
        for k in f['layers'].keys():
            d=f['layers'][k]
            log(f'layer {k} type={type(d).__name__} shape={getattr(d,"shape",None)} dtype={getattr(d,"dtype",None)} chunks={getattr(d,"chunks",None)} compression={getattr(d,"compression",None)}')
    if 'obsm' in f:
        log(f'obsm keys={list(f["obsm"].keys())}')
        for k in f['obsm'].keys():
            d=f['obsm'][k]
            log(f'obsm {k} type={type(d).__name__} shape={getattr(d,"shape",None)} dtype={getattr(d,"dtype",None)}')
    if 'obs' in f:
        obs=f['obs']
        log(f'obs keys count={len(obs.keys())} keys={list(obs.keys())[:80]}')
        if 'cell_type' in obs:
            obj=obs['cell_type']
            log(f'obs/cell_type type={type(obj).__name__} keys={list(obj.keys()) if isinstance(obj,h5py.Group) else None} attrs={dict(obj.attrs)}')
            if args.read_obs_cell_type:
                t1=time.time()
                if isinstance(obj,h5py.Group) and 'codes' in obj and 'categories' in obj:
                    cats=[x.decode() if isinstance(x, bytes) else str(x) for x in obj['categories'][:]]
                    codes=obj['codes'][:]
                    log(f'read cell_type categories={len(cats)} codes_shape={codes.shape} elapsed_sec={time.time()-t1:.2f}')
                    import numpy as np
                    vals,counts=np.unique(codes, return_counts=True)
                    log('counts=' + repr([(cats[int(v)] if 0<=int(v)<len(cats) else str(v), int(c)) for v,c in zip(vals,counts)]))
                else:
                    arr=obj[:]
                    log(f'read cell_type arr_shape={arr.shape} elapsed_sec={time.time()-t1:.2f}')
log('done')
