#!/usr/bin/env python3
"""Archive public full texts for an auditable literature review; execute no model code."""
import hashlib,json,time
from pathlib import Path
import requests
from bs4 import BeautifulSoup
R=Path(__file__).resolve().parents[1]
S={
'CPA':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10258562/fullTextXML',
'GEARS':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11180609/fullTextXML',
'biolord':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11554562/fullTextXML',
'scDisInFact':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10827746/fullTextXML',
'AttentionPert':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11211811/fullTextXML',
'CODEX':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11211812/fullTextXML',
'Squidiff':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12872408/fullTextXML',
'SAMS_VAE':'https://arxiv.org/html/2311.02794',
'chemCPA':'https://arxiv.org/html/2204.13545',
'scDFM':'https://arxiv.org/html/2602.07103v1',
'scBIG':'https://arxiv.org/html/2602.04901v1',
'PerturbedVAE':'https://arxiv.org/html/2605.19343v1',
'TxPert_preprint':'https://arxiv.org/html/2505.14919',
'PopPert':'https://arxiv.org/html/2609.01357',
'PHAROS':'https://www.biorxiv.org/content/10.64898/2026.09.08.749477v1.full',
'PDGrapher':'https://www.nature.com/articles/s41551-025-01481-x',
}
rows=[]
for name,url in S.items():
    p=R/'papers'/f'{name}.html'
    row={'model':name,'url':url,'retrieved_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())}
    try:
        if not p.exists():
            q=requests.get(url,timeout=45); q.raise_for_status(); body=q.content
            if len(body)<5000 or b'Checking your browser' in body[:5000]: raise ValueError('Not full article')
            p.write_bytes(body)
        body=p.read_bytes(); soup=BeautifulSoup(body,'html.parser')
        for tag in soup(['script','style','nav']): tag.decompose()
        paragraphs=[t.get_text(' ',strip=True) for t in soup.find_all(['h1','h2','h3','h4','title','p','table'])]
        text='\n\n'.join(paragraphs)
        (R/'papers'/f'{name}.txt').write_text(text)
        row.update(status='fulltext_archived',bytes=len(body),sha256=hashlib.sha256(body).hexdigest(),path=str(p))
    except Exception as e: row.update(status='unavailable',error=str(e))
    rows.append(row); (R/'tables/literature_access.json').write_text(json.dumps(rows,indent=2,ensure_ascii=False))
    print(name,row['status'],flush=True)
