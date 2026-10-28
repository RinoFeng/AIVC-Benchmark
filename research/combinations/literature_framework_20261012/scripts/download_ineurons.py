#!/usr/bin/env python3
"""Fetch official CellFlow iNeuron data pinned to a Hugging Face dataset commit."""
import hashlib,json,shutil,time
from pathlib import Path
import requests
R=Path(__file__).resolve().parents[2];D=R/'data/iNeurons_CellFlow';D.mkdir(parents=True,exist_ok=True)
manifest=D/'download_manifest.json';row={'source':'theislab/cellflow-datasets','file':'ineurons.h5ad','status':'starting'}
def save():manifest.write_text(json.dumps(row,indent=2))
save()
try:
    q=requests.get('https://huggingface.co/api/datasets/theislab/cellflow-datasets',timeout=40);q.raise_for_status();commit=q.json()['sha'];row['commit']=commit
    q=requests.get(f'https://huggingface.co/api/datasets/theislab/cellflow-datasets/tree/{commit}',params={'expand':'true'},timeout=40);q.raise_for_status();meta=next(x for x in q.json() if x['path']=='ineurons.h5ad');row['remote_metadata']=meta
    size=meta['size'];expected=meta.get('lfs',{}).get('oid');dst=D/'ineurons.h5ad';p=D/'ineurons.h5ad.part'
    if size>12*2**30 or shutil.disk_usage(D).free-size<150*2**30:raise RuntimeError('download budget/free-space floor')
    url=f'https://huggingface.co/datasets/theislab/cellflow-datasets/resolve/{commit}/ineurons.h5ad';row['url']=url;row['status']='downloading';save()
    if not dst.exists():
        total=0;last=time.monotonic()
        with requests.get(url,params={'download':'true','ts':str(int(time.time()))},stream=True,timeout=(30,120)) as q:
            q.raise_for_status()
            with p.open('wb') as out:
                for b in q.iter_content(8*2**20):
                    out.write(b);total+=len(b)
                    if total>size:raise ValueError('file larger than declared size')
                    if time.monotonic()-last>15:print(f'{total/2**30:.3f}/{size/2**30:.3f} GiB',flush=True);last=time.monotonic()
        if total!=size:raise ValueError('file size mismatch')
        target=p
    else:target=dst
    if target.stat().st_size!=size:raise ValueError('existing file length mismatch')
    h=hashlib.sha256()
    with target.open('rb') as f:
        if f.read(8)!=b'\x89HDF\r\n\x1a\n':raise ValueError('not HDF5')
        f.seek(0)
        for b in iter(lambda:f.read(8*2**20),b''):h.update(b)
    if expected and h.hexdigest()!=expected:raise ValueError('remote SHA256 mismatch')
    if target==p:p.rename(dst)
    row.update(status='downloaded_verified',bytes=size,sha256=h.hexdigest(),remote_sha256_matched=bool(expected),path=str(dst));save();print('DONE downloaded_verified',flush=True)
except Exception as e:
    row.update(status='failed',error=str(e));save();print('FAILED',str(e),flush=True);raise
