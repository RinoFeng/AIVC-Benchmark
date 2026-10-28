#!/usr/bin/env python3
"""Validate the curated snapshot without importing model code or launching jobs."""
import ast
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path
from urllib.parse import unquote

from sync_research_extensions import SECRET

ROOT = Path(__file__).resolve().parents[1]


def main():
    errors, scripts = [], []
    files = sorted(p for p in (ROOT/'research').rglob('*') if p.is_file())
    for path in files:
        rel = path.relative_to(ROOT)
        if path.suffix in {'.h5ad', '.h5', '.npz', '.npy', '.pt', '.pth', '.ckpt', '.joblib', '.pkl', '.xlsx', '.log', '.zip'}:
            errors.append(f'Forbidden snapshot type: {rel}')
        if path.stat().st_size > 8*1024**2:
            errors.append(f'File exceeds snapshot cap: {rel}')
        if path.suffix in {'.png', '.pdf'}:
            continue
        text = path.read_text()
        if SECRET.search(text):
            errors.append(f'Credential pattern: {rel}')
        if path.suffix == '.py':
            try:
                ast.parse(text)
            except SyntaxError as exc:
                errors.append(f'Python syntax: {rel}: {exc}')
        if path.suffix == '.sh':
            check = subprocess.run(['bash', '-n', str(path)], capture_output=True, text=True)
            if check.returncode:
                errors.append(f'Shell syntax: {rel}: {check.stderr}')
        if path.suffix in {'.py', '.sh', '.R', '.r'}:
            scripts.append(path)
    index = ['# Research Script Index', '',
             'Source snapshots grouped by workflow. Read the module README and runner before execution.',
             'Entries are archived code, not a claim that all exploratory branches passed biological validation.',
             'Commands retain original absolute paths. No experiments were launched by this index.', '']
    current = None
    for path in scripts:
        group = path.parent.relative_to(ROOT/'research').as_posix()
        if current != group:
            index += [f'## {group}', '']
            current = group
        index.append(f'- [{path.name}](../{path.relative_to(ROOT).as_posix()})')
    (ROOT/'docs/research_script_index.md').write_text('\n'.join(index)+'\n')
    docs = [p for p in files if p.suffix == '.md'] + [ROOT/'docs/research_extensions_20261028.md',
            ROOT/'docs/research_script_index.md', ROOT/'docs/local_only_research_sources.md', ROOT/'README.md']
    links = 0
    for path in docs:
        text = path.read_text()
        targets = re.findall(r'!?\[[^\]\n]*\]\(([^)\n]+)\)', text)
        targets += re.findall(r'^\[[^\]\n]+\]:\s*(\S+)\s*$', text, flags=re.M)
        for target in targets:
            if target.startswith(('http://', 'https://', 'mailto:', '#', 'data:')):
                continue
            links += 1
            dest = (path.parent/unquote(target.split('#')[0])).resolve()
            if not dest.exists() or not dest.is_relative_to(ROOT):
                errors.append(f'Unbundled local link: {path.relative_to(ROOT)} -> {target}')
    rows = list(csv.DictReader((ROOT/'manifests/research_extensions_20261028.tsv').open(), delimiter='\t'))
    for row in rows:
        path = ROOT/row['repository_path']
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != row['snapshot_sha256']:
            errors.append(f'Snapshot hash mismatch: {row["repository_path"]}')
    result = {'date': '2026-10-28', 'status': 'pass' if not errors else 'fail',
              'snapshot_files': len(rows), 'research_files': len(files),
              'snapshot_MiB': round(sum(int(r['bytes']) for r in rows)/1024**2, 2),
              'script_entries': len(scripts), 'local_links_checked': links,
              'checks': ['Python AST', 'bash -n', 'snapshot hashes', 'local Markdown links',
                         'file type/size exclusions', 'credential patterns'],
              'not_checked': ['GPU execution', 'model dependency resolution', 'scientific recomputation',
                              'manual inspection of every image for identifiers'],
              'errors': errors}
    (ROOT/'manifests/research_extensions_validation.json').write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return bool(errors)


if __name__ == '__main__':
    raise SystemExit(main())
