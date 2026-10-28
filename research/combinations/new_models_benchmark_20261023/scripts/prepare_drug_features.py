"""Resolve frozen drug identities from PubChem; cache source and keyed PaDEL bits."""
import json
import time
from urllib.parse import quote
from urllib.request import urlopen
import numpy as np
import pandas as pd
from rdkit import Chem
from padelpy import from_smiles
from common import ROOT, RESOURCES, write_json, sha, log

out = ROOT/'audit/drug_features'
out.mkdir(parents=True,exist_ok=True)
ready = RESOURCES/'benchmark_v2_20261021/ComboSciPlex/shared/READY.json'
names = json.loads(ready.read_text())['factors']
rows, bits = [], []
for name in names:
    cache = out/(name+'.json')
    url = f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{quote(name)}/property/IsomericSMILES,InChIKey/JSON'
    if not cache.exists():
        with urlopen(url,timeout=90) as response:
            write_json(cache,json.load(response))
        time.sleep(.4)
    props = json.loads(cache.read_text())['PropertyTable']['Properties']
    assert len(props)==1, f'Ambiguous chemical identity: {name}'
    row = props[0]
    smiles = row.get('SMILES',row.get('IsomericSMILES'))
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None and Chem.MolToInchiKey(mol)==row['InChIKey']
    fpfile = out/(name+'.fingerprint.json')
    if not fpfile.exists():
        write_json(fpfile,from_smiles(smiles,fingerprints=True,descriptors=False,timeout=180))
    fp = json.loads(fpfile.read_text())
    keys = sorted(fp,key=lambda k:int(k.removeprefix('PubchemFP')))
    assert len(keys)==881 and all(k.startswith('PubchemFP') for k in keys)
    bits.append([float(fp[k]) for k in keys])
    rows.append(dict(name=name,CID=row['CID'],InChIKey=row['InChIKey'],SMILES=smiles,source=url,
        response_sha256=sha(cache),fingerprint_sha256=sha(fpfile)))
    log(f'FEATURES {name} CID={row["CID"]}')
pd.DataFrame(rows).to_csv(out/'drug_identities.tsv',sep='\t',index=False)
np.savez_compressed(out/'pubchem881.npz',names=np.array(names),fingerprints=np.asarray(bits,dtype='float32'))
write_json(out/'COMPLETE.json',dict(ready_hash=sha(ready),n_drugs=len(names),n_bits=881,
    dose='not available; constant dummy channel, NOT a verified dose',
    ordering='numeric PubchemFP index; not dictionary iteration',
    npz_hash=sha(out/'pubchem881.npz')))
