#!/usr/bin/env python3
"""Allowlisted research snapshots; never launch experiments or copy biological matrices."""
import argparse
import csv
import hashlib
import json
import os
import re
from pathlib import Path
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
STATE = Path('/data/zyfeng/State')
COMBO = Path('/data/zyfeng/CellFlow/combination_resources_20261012')
SUMMARY = STATE/'results/summary/sle_external_validation_20260831'
SCRIPTS = ['sle_external_validation', 'kang_ifnb_transfer', 'scanvi_state_pilot',
           'scanvi_state_external', 'scanvi_state_100k', 'scanvi_state_fullscale',
           'scanvi_state_alltypes', 'sle_three_branch_20261013',
           'sle_se_diagonal_representative_20261015', 'sle_se_adapter_retrain_20261015',
           'sle_reverse_mapping_20261020']
SLE_REPORTS = ['SLE_mapping_review_20261009', 'SLE_three_branch_State_report_20261015',
               'SE_diagonal_UMAP_comparison_20261015',
               'SLE_five_branch_cytokine_rankings_20261016',
               'Parse_to_SLE_mapping_brief_20261021']
COMBO_STUDIES = ['benchmark_plan_20261020', 'summary_20261019',
                 'reports_curated_20261023', 'benchmark_v2_20261021',
                 'pbmc_followup_20261022', 'new_models_benchmark_20261023',
                 'final_review_20261027', 'execution_20261020',
                 'deployment_20261019', 'biological_audit_20261012',
                 'literature_framework_20261012']
CODE = {'.py', '.sh', '.R', '.r', '.yaml', '.yml', '.toml'}
DOC = {'.md', '.csv', '.tsv', '.png', '.pdf', '.json'}
SECRET = re.compile(r'-----BEGIN (?:OPENSSH|RSA|EC|DSA|ENCRYPTED)? ?PRIVATE KEY-----|'
                    r'gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,}|'
                    r'AKIA[0-9A-Z]{16}')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def write_tsv(path, rows, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def collect():
    selected, excluded = {}, []

    def add(source, dest, sle=False):
        reason = None
        if source.is_symlink():
            reason = 'symlink: not followed'
        elif source.stat().st_size > 8 * 1024**2:
            reason = 'over curated 8 MiB per-file cap'
        elif re.search(r'clinical|patient|managed_cluster|donor_cell_counts|runtime_snapshot', source.name, re.I):
            reason = 'clinical/patient-level or runtime metadata: local only'
        elif sle and source.suffix in {'.csv', '.tsv'}:
            with source.open() as handle:
                fields = next(csv.reader(handle, delimiter='\t' if source.suffix == '.tsv' else ','), [])
            if any(re.search(r'^(donor|patient|subject|individual|sample)(_|$)|SLEDAI|dsDNA|medication|ancestry', f, re.I) for f in fields):
                reason = 'SLE individual-level/clinical fields: local only'
        if reason:
            excluded.append({'source': str(source), 'reason': reason})
        else:
            selected[source.resolve()] = ROOT/dest

    for name in SCRIPTS:
        directory = STATE/'Script'/name
        if not directory.is_dir():
            raise FileNotFoundError(directory)
        for p in sorted(directory.iterdir()):
            if p.is_file() and (p.suffix in CODE or p.name.lower().startswith(('readme', 'runbook', 'requirements'))):
                add(p, Path('research/sle/Script')/name/p.name)
    for name in SLE_REPORTS:
        directory = SUMMARY/name
        for p in sorted(directory.rglob('*')):
            rel = p.relative_to(directory)
            if p.is_file() and p.suffix in DOC and not any(x in rel.parts for x in ['scripts', 'logs', 'SLE_five_branch_figure_package']):
                add(p, Path('research/sle/reports')/name/rel, sle=True)
    for name in ['SLE_State_final_comprehensive_report_20260902_zh.md',
                 'SLE_ST_HVG_ST_SE_next_steps_priority_20260901_zh.md',
                 'Kang_IFNB_transfer_20261008_zh.md', 'Kang_scANVI_State_100k_20261008_zh.md']:
        add(SUMMARY/name, Path('research/sle/reports')/name, sle=True)
    for name in COMBO_STUDIES:
        directory = COMBO/name
        for p in sorted(directory.rglob('*')):
            rel = p.relative_to(directory)
            if not p.is_file() or any(x in rel.parts for x in ['__pycache__', 'logs', 'runs', 'studies', 'data', 'papers', 'audit', 'engineering', 'engineering_bf16', 'comparators', 'oneil_initial_tie_diagnostic_not_final']):
                continue
            # Snapshot local orchestration, reports, aggregate tables and figures, not raw labels.
            allow = (len(rel.parts) == 1 and p.suffix in CODE | {'.md'}) or (
                rel.parts[0] in {'scripts', 'configs', 'report', 'reports', 'tables', 'figures', 'steps123', 'single_to_combo_report_20261019'}
                and p.suffix in CODE | DOC)
            if name in {'benchmark_plan_20261020', 'summary_20261019', 'reports_curated_20261023', 'biological_audit_20261012', 'literature_framework_20261012'}:
                allow = p.suffix in CODE | DOC
            if name == 'final_review_20261027' and rel.parts[0] == 'oneil':
                allow = p.name in {'summary.csv', 'fold_metrics.csv', 'paired_gain_ci.csv', 'validation_selection.csv', 'contract.json', 'COMPLETE.json'}
            if allow:
                add(p, Path('research/combinations')/name/rel)
        # Compact provenance contracts are distinct from excluded prediction/weight directories.
        for p in sorted(directory.glob('**/runs/**/contract.json')):
            if 'audit' not in p.relative_to(directory).parts:
                rel = p.relative_to(directory)
                add(p, Path('research/combinations')/name/'contracts'/Path(*[x for x in rel.parts if x != 'runs']))
    return selected, excluded


def sync(apply=False):
    selected, excluded = collect()
    size = sum(p.stat().st_size for p in selected)
    if size > 350 * 1024**2:
        raise ValueError('Snapshot exceeds 350 MiB; curate before copying')
    print(json.dumps({'files': len(selected), 'MiB': round(size/1024**2, 2), 'excluded': len(excluded), 'apply': apply}))
    if not apply:
        return
    unresolved, inventory = {}, []

    def resolve_link(raw, source, dest):
        target = raw.strip().strip('<>')
        if re.match(r'^(https?://|mailto:|#|data:)', target):
            return raw
        path, _, fragment = unquote(target).partition('#')
        original = (source.parent/path).resolve()
        if original in selected:
            result = os.path.relpath(selected[original], dest.parent)
            return result + ('#'+fragment if fragment else '')
        key = sha(str(original).encode())[:16]
        unresolved[key] = str(original)
        return os.path.relpath(ROOT/'docs/local_only_research_sources.md', dest.parent)+'#source-'+key

    for source, dest in sorted(selected.items()):
        data = source.read_bytes()
        if source.suffix not in {'.png', '.pdf'}:
            # Match Git's LF normalization so snapshot hashes survive checkout.
            text = data.decode('utf-8').replace('\r\n', '\n')
            if SECRET.search(text):
                raise ValueError(f'Credential-like content: {source}; not copied')
            if source.suffix == '.md':
                text = re.sub(r'(!?\[[^\]\n]*\])\(([^)\n]+)\)',
                              lambda m: (m[1].lstrip('!') if m[1].startswith('!') and (source.parent/unquote(m[2]).split('#')[0]).resolve() not in selected else m[1]) + '('+resolve_link(m[2], source, dest)+')', text)
                text = re.sub(r'^(\[[^\]\n]+\]:\s*)(\S+)\s*$',
                              lambda m: m[1]+resolve_link(m[2], source, dest), text, flags=re.M)
            data = text.encode()
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        inventory.append({'source': str(source), 'repository_path': str(dest.relative_to(ROOT)),
                          'source_sha256': sha(source.read_bytes()), 'snapshot_sha256': sha(data), 'bytes': len(data)})
    local = ['# Local-Only Research Sources', '',
             'These links point to sources omitted from the curated snapshot, not downloadable GitHub files.',
             'Reasons include biological matrices, individual/clinical data, logs, external dependencies, or scope/size limits.',
             'Original server paths are retained for authorized local follow-up. Missing sources mean full reproduction needs local assets.', '']
    for key, path in sorted(unresolved.items()):
        local += [f'<a id="source-{key}"></a>', f'- `{path}`', '']
    (ROOT/'docs/local_only_research_sources.md').write_text('\n'.join(local))
    write_tsv(ROOT/'manifests/research_extensions_20261028.tsv', inventory,
              ['source', 'repository_path', 'source_sha256', 'snapshot_sha256', 'bytes'])
    write_tsv(ROOT/'manifests/research_extensions_excluded_20261028.tsv', excluded, ['source', 'reason'])
    print(f'Copied {len(inventory)} files; registered {len(unresolved)} local-only link targets.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--apply', action='store_true', help='Copy the allowlisted snapshot; default is a size/scope preview')
    sync(parser.parse_args().apply)
