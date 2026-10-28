"""Check report links, copied evidence, tables, and key numerical assertions."""
from pathlib import Path
from datetime import datetime
import csv
import hashlib
import json
import math
import re
from PIL import Image

root = Path(__file__).resolve().parent
errors = []
checks = {}


def expect(condition, message):
    if not condition:
        errors.append(message)


local_links = []
for path in sorted(root.glob('*.md')):
    text = path.read_text()
    expect(text.count('```') % 2 == 0, f'Unclosed fence: {path.name}')
    for match in re.finditer(r'!?\[[^\]]*\]\(([^)]+)\)', text):
        link = match.group(1)
        if link.startswith(('https://', 'http://', '#')):
            continue
        target = (path.parent / link.split('#')[0]).resolve()
        local_links.append(str(target))
        if target == root / 'evidence/validation.json':
            continue
        expect(target.exists(), f'Missing link in {path.name}: {link}')
    expected_width = None
    for number, line in enumerate(text.splitlines(), 1):
        if not line.startswith('|'):
            expected_width = None
            continue
        width = len(re.split(r'(?<!\\)\|', line)) - 2
        if expected_width is None:
            expected_width = width
        expect(width == expected_width, f'Table width mismatch {path.name}:{number}')
checks['root_markdown_count'] = len(list(root.glob('*.md')))
checks['local_links_checked'] = len(local_links)

provenance = json.loads((root / 'evidence/provenance.json').read_text())
for item in provenance['sources']:
    digest = hashlib.sha256((root / item['copy']).read_bytes()).hexdigest()
    expect(digest == item['sha256'], f'Copy hash mismatch: {item["copy"]}')
checks['copied_hashes_checked'] = len(provenance['sources'])
images = []
for path in sorted((root / 'figures').glob('*.png')):
    with Image.open(path) as img:
        images.append(dict(file=path.name, size=img.size))
        img.verify()
checks['images'] = images


def rows(name):
    with (root / 'tables' / name).open() as handle:
        return list(csv.DictReader(handle))


coverage = rows('v2_comparison_coverage.csv')
expect(all(r['completed_pairs'] == r['expected_pairs'] for r in coverage), 'Incomplete v2 pair coverage')
status = rows('pbmc_followup_status.csv')
expect(len(status) == 52 and all(r['evaluated'] == 'True' for r in status), 'Follow-up not 52/52')
checks['v2_coverage_rows'] = len(coverage)
checks['followup_completed'] = sum(r['evaluated'] == 'True' for r in status)

max_oracle_error = max_zero_error = 0.0
for r in rows('v2_all_groups.csv'):
    if r.get('interaction_oracle_reference_rmse'):
        diff = abs(float(r['interaction_oracle_reference_rmse']) - float(r['delta_rmse']))
        max_oracle_error = max(max_oracle_error, diff)
    if r.get('zero_interaction_rmse') and r.get('additive_rmse'):
        diff = abs(float(r['zero_interaction_rmse']) - float(r['additive_rmse']))
        max_zero_error = max(max_zero_error, diff)
expect(max_oracle_error < 1e-6, 'Oracle residual equivalence failed')
expect(max_zero_error < 1e-6, 'Zero interaction equivalence failed')
checks['oracle_delta_rmse_max_difference'] = max_oracle_error
checks['zero_interaction_additive_max_difference'] = max_zero_error

summary = dict(checked_at=datetime.now().astimezone().isoformat(), passed=not errors,
               checks=checks, errors=errors,
               scope='Curated reports only; byte-preserved historical Markdown links are not rewritten.')
(root / 'evidence/validation.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2) + '\n')
print(json.dumps(summary, ensure_ascii=False, indent=2))
raise SystemExit(1 if errors else 0)
