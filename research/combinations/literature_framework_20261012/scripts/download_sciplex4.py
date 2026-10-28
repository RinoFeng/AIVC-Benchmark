#!/usr/bin/env python3
"""Acquire official GEO files atomically, keep originals, verify gzip and SHA256."""
import gzip,hashlib,json,shutil,time
from pathlib import Path
import requests
R=Path(__file__).resolve().parents[2]; D=R/'data/SciPlex4_GSE225775'; D.mkdir(exist_ok=True,parents=True)
base='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7056nnn/GSM7056151/suppl/'
files=['cell.annotations.txt.gz','gene.annotations.txt.gz','hash_sample_sheet.txt.gz','hashTable.out.txt.gz','UMI.count.matrix.gz','preprocessed_cds.list.rds.gz']
q=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7056151&targ=self&form=text&view=full',timeout=40);q.raise_for_status();(D/'GSM7056151.soft.txt').write_text(q.text)
rows=[]
for suffix in files:
    name='GSM7056151_sciPlex_4_'+suffix; dst=D/name; row={'file':name,'url':base+name}
    try:
        if not dst.exists():
            if shutil.disk_usage(D).free<150*2**30: raise RuntimeError('150 GiB reserve reached')
            p=dst.with_suffix(dst.suffix+'.part')
            with requests.get(base+name,stream=True,timeout=(30,120)) as r:
                r.raise_for_status(); expected=int(r.headers.get('Content-Length',0)); row['content_length']=expected
                if expected>12*2**30: raise RuntimeError('12 GiB file cap')
                size=0; last=time.monotonic()
                with p.open('wb') as out:
                    for chunk in r.iter_content(4*2**20):
                        out.write(chunk);size+=len(chunk)
                        if size>12*2**30: raise RuntimeError('12 GiB file cap')
                        if time.monotonic()-last>15: print(name,round(size/2**20,1),'MiB',flush=True);last=time.monotonic()
                if expected and size!=expected: raise ValueError('HTTP length mismatch')
            with gzip.open(p,'rb') as f:
                while f.read(8*2**20): pass
            p.rename(dst)
        h=hashlib.sha256()
        with dst.open('rb') as f:
            for b in iter(lambda:f.read(8*2**20),b''):h.update(b)
        row.update(status='downloaded_gzip_verified',bytes=dst.stat().st_size,sha256=h.hexdigest(),path=str(dst),utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()))
    except Exception as e:row.update(status='failed',error=str(e))
    rows.append(row);(D/'download_manifest.json').write_text(json.dumps(rows,indent=2))
    print(name,row['status'],flush=True)
if any(r['status']=='failed' for r in rows):raise SystemExit(1)
