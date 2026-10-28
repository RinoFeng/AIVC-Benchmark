"""Audit MAP combination entry points; never silently replace missing modules."""
import json
from urllib.request import urlopen
from common import ROOT, RESOURCES, write_json, log

out=ROOT/'audit/MAP'
out.mkdir(parents=True,exist_ok=True)
required=['MAP/data/ds_combosciplex_lora_se.py',
          'MAP/model/model_combosciplex_avg_emb.py',
          'MAP/model/model_combosciplex_two_tokens.py']
branches=['main','copilot/research-multimodal-alignment-training']
findings=[]
for branch in branches:
    url=f'https://api.github.com/repos/MAGIC-AI4Med/MAP/git/trees/{branch}?recursive=1'
    with urlopen(url,timeout=60) as f: data=json.load(f)
    write_json(out/(branch.replace('/','_')+'.tree.json'),data)
    assert not data.get('truncated'), 'Incomplete remote tree audit'
    paths={r['path'] for r in data['tree']}
    findings.append(dict(branch=branch,commit=data['sha'],missing=[p for p in required if p not in paths]))
status=dict(status='blocked' if all(r['missing'] for r in findings) else 'needs_source_review',
    branches=findings,additional_resources=['MolSTM molecule_model.pth','matched bart_vocab.txt'],
    action='Obtain official combination dataset/model modules and matched molecular encoder resources; do not substitute single-drug entry or dummy embeddings.',
    pretrained_response_model='Potential dataset overlap must be checked before any fine-tuned benchmark claim.')
write_json(out/'status.json',status)
log(json.dumps(status))
