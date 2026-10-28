"""Snapshot small report evidence; never modify training inputs or runs."""
from pathlib import Path
import csv
import hashlib
import json
import math
import re
import shutil
import statistics
import subprocess
from datetime import datetime

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
V = ROOT / 'benchmark_v2_20261021'
F = ROOT / 'pbmc_followup_20261022'
N = ROOT / 'new_models_benchmark_20261023'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


sources = []


def snapshot(source, target):
    destination = OUT / target
    before = sha(source)
    shutil.copy2(source, destination)
    after = sha(source)
    assert before == after == sha(destination), f'Source changed while copying: {source}'
    sources.append(dict(source=str(source), copy=target, sha256=before,
                        bytes=destination.stat().st_size))


for name in ['PBMC_baseline_comparison', 'ComboSciPlex_baseline_comparison']:
    for ext in ['png', 'pdf']:
        snapshot(V / 'report' / f'{name}.{ext}', f'figures/v2_{name}.{ext}')
for ext in ['png', 'pdf']:
    snapshot(V / 'audit/pca_de_calibration' / f'pca_de_calibration.{ext}',
             f'figures/v2_pca_de_calibration.{ext}')
for name in ['mean_vs_sampled', 'increment_context_heatmap', 'increment_baselines',
             'increment_gene_scatter', 'controlled_label_heatmap']:
    for ext in ['png', 'pdf']:
        snapshot(F / 'steps123' / f'{name}.{ext}', f'figures/pbmc_{name}.{ext}')

for name in ['macro', 'pair_macro', 'wins', 'comparison_coverage', 'all_groups',
             'cellflow_paired_budget_comparison', 'status']:
    snapshot(V / 'report' / f'{name}.csv', f'tables/v2_{name}.csv')
for name in ['status', 'followup_seed_macro', 'followup_all_metrics']:
    target = 'followup_status' if name == 'status' else name
    snapshot(F / 'report' / f'{name}.csv', f'tables/pbmc_{target}.csv')
for name in ['increment_all_groups', 'increment_macro', 'controlled_label_summary',
             'primary_increment_by_donor', 'primary_increment_by_cell_type',
             'primary_increment_by_day', 'top50_increment_genes_diagnostic']:
    snapshot(F / 'steps123' / f'{name}.csv', f'tables/pbmc_{name}.csv')
snapshot(F / 'audit/baseline_support.csv', 'tables/pbmc_baseline_support.csv')
snapshot(V / 'audit/pca_de_calibration/summary.csv', 'tables/v2_pca_de_calibration_summary.csv')

for source, target in [
    (V / 'report/v2_results_zh.md', 'evidence/v2_results_original.md'),
    (F / 'report/PBMC组合增量与标签敏感性报告_zh.md', 'evidence/PBMC_followup_original.md'),
    (V / 'PBMC/shared/frozen_splits.json', 'evidence/PBMC_frozen_splits.json'),
    (V / 'ComboSciPlex/shared/frozen_splits.json', 'evidence/ComboSciPlex_frozen_splits.json'),
    (V / 'PBMC/shared/READY.json', 'evidence/PBMC_READY.json'),
    (V / 'ComboSciPlex/shared/READY.json', 'evidence/ComboSciPlex_READY.json'),
    (V / 'scripts/evaluate.py', 'evidence/v2_evaluate.py'),
    (N / 'README.md', 'evidence/new_models_README.md'),
    (F / 'steps123/STEP3_COMPLETE.json', 'evidence/STEP3_COMPLETE.json'),
]:
    snapshot(source, target)


def read_csv(name):
    with (OUT / name).open() as handle:
        return list(csv.DictReader(handle))


def numeric(value, signed=False):
    if value in ['', None]:
        return '不适用'
    value = float(value)
    if not math.isfinite(value):
        return '缺失'
    return f'{value:+.4f}' if signed else f'{value:.4f}'


def md_table(headers, rows):
    def clean(values):
        return [str(v).replace('|', '\\|').replace('\n', ' ') for v in values]
    return '\n'.join(['| ' + ' | '.join(clean(headers)) + ' |',
                      '| ' + ' | '.join(['---'] * len(headers)) + ' |'] +
                     ['| ' + ' | '.join(clean(row)) + ' |' for row in rows])


def insert(filename, key, table):
    path = OUT / filename
    content = path.read_text()
    start, end = f'<!-- TABLE:{key} -->', f'<!-- END_TABLE:{key} -->'
    block = start + '\n\n' + table + '\n\n' + end
    if end in content:
        content, count = re.subn(re.escape(start) + r'.*?' + re.escape(end),
                                lambda _: block, content, flags=re.S)
    else:
        count = content.count(start)
        content = content.replace(start, block)
    assert count == 1
    path.write_text(content)


rows = []
for record in read_csv('tables/v2_macro.csv'):
    rows.append([record[k] for k in ['dataset', 'model', 'task', 'budget']] +
                [numeric(record[k], k.startswith('gain')) for k in
                 ['delta_rmse', 'delta_cosine', 'gain_vs_additive',
                  'gain_vs_IFNb_only', 'gain_vs_zero_interaction']])
insert('01_组合预测主结果与评测说明_zh.md', 'V2_MAIN', md_table(
    ['数据', '模型', '任务', '预算/选择', '总效应RMSE↓', 'cosine↑',
     '相对加和收益↑', '相对IFN-β-only收益↑', '内在交互相对零交互收益↑'], rows))

seed_rows = read_csv('tables/pbmc_followup_seed_macro.csv')
rows = []
aggregates = []
for model in ['CODEX', 'CellFlow']:
    for task in ['singles', 'LOCO']:
        selected = [r for r in seed_rows if r['study'] == 'early' and r['model'] == model
                    and r['task'] == task and (model == 'CODEX' or r['checkpoint'] == 'selected100k')]
        assert sorted(int(r['seed']) for r in selected) == [42, 123, 2026]
        result = [model, task]
        aggregate = dict(model=model, task=task, n_seeds=3)
        for key in ['response_rmse', 'increment_gain', 'interaction_gain']:
            values = [float(r[key]) for r in selected]
            mean, sd = statistics.mean(values), statistics.stdev(values)
            aggregate[key + '_mean'] = mean
            aggregate[key + '_seed_sd'] = sd
            result.append(f'{mean:.4f} ± {sd:.4f}')
        rows.append(result)
        aggregates.append(aggregate)
with (OUT / 'tables/derived_three_seed_summary.csv').open('w') as handle:
    writer = csv.DictWriter(handle, fieldnames=list(aggregates[0]))
    writer.writeheader()
    writer.writerows(aggregates)
insert('02_PBMC组合增量与泛化验证_zh.md', 'EARLY', md_table(
    ['模型', '任务', '总响应RMSE↓', '增量收益↑', '内在交互收益↑'], rows))

selected = [r for r in seed_rows if r['study'].startswith('donor_') and r['task'] == 'LOCO'
            and (r['model'] == 'CODEX' or r['checkpoint'] == 'selected100k')]
assert len(selected) == 6
rows = [[r['study'].replace('donor_', ''), r['model']] +
        [numeric(r[k], k != 'response_rmse') for k in
         ['response_rmse', 'response_gain_vs_IFNb', 'response_gain_vs_additive',
          'increment_gain', 'interaction_gain']] for r in selected]
insert('02_PBMC组合增量与泛化验证_zh.md', 'HELDOUT', md_table(
    ['留出donor', '模型', '总响应RMSE↓', '总响应相对IFN-β收益↑',
     '总响应相对加和收益↑', '增量收益↑', '内在交互收益↑'], rows))

stamp = datetime.now().astimezone().isoformat()
status = subprocess.run([str(ROOT / 'envs/modern_combo/bin/python'), str(N / 'scripts/status.py')],
                        check=True, capture_output=True, text=True).stdout
(OUT / 'evidence/new_models_status.txt').write_text(f'Snapshot: {stamp}\nFile/log evidence only.\n' + status)
followup = read_csv('tables/pbmc_followup_status.csv')
assert len(followup) == 52 and all(r['evaluated'] == 'True' for r in followup)
provenance = dict(created=stamp, sources=sources, source_data_or_training_modified=False,
                  derived_tables='Three-seed mean and sample SD (ddof=1); original metrics unchanged.',
                  caveat='Static reporting snapshot, not a live training-status dashboard.')
(OUT / 'evidence/provenance.json').write_text(json.dumps(provenance, ensure_ascii=False, indent=2) + '\n')
print(f'Snapshotted {len(sources)} files; 52/52 follow-up evaluation rows confirmed.')
