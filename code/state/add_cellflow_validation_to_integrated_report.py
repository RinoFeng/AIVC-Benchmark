#!/usr/bin/env python3
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/data/zyfeng/State/tmp/matplotlib_cache')
Path(os.environ['MPLCONFIGDIR']).mkdir(parents=True, exist_ok=True)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path('/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723')
LOGS = {
    'celltype_fewshot_pDC_alpha0.3': {
        'task_label': 'celltype few-shot pDC',
        'path': '/data_fast/zyfeng/results/cellflow/Parse_PBMC/celltype_context/fewshot/pDC/alpha_0.3/seed_42/state_matched_stabilized/training_logs.json',
    },
    'celltype_zeroshot_pDC': {
        'task_label': 'celltype zero-shot pDC',
        'path': '/data_fast/zyfeng/results/cellflow/Parse_PBMC/celltype_context/zeroshot/pDC/alpha_na/seed_42/state_matched_stabilized/training_logs.json',
    },
    'donor_fewshot_Donor1_alpha0.3': {
        'task_label': 'donor few-shot Donor1',
        'path': '/data_fast/zyfeng/results/cellflow/Parse_PBMC/donor_context/fewshot/Donor1/alpha_0.3/seed_42/state_matched_stabilized/training_logs.json',
    },
    'donor_zeroshot_Donor1': {
        'task_label': 'donor zero-shot Donor1',
        'path': '/data_fast/zyfeng/results/cellflow/Parse_PBMC/donor_context/zeroshot/Donor1/alpha_na/seed_42/state_matched_stabilized/training_logs.json',
    },
}
VALID_FREQ = 5000
METRIC_GROUPS = {
    'r_squared_mean': 'R²',
    'pca_decoded_r_squared_mean': 'PCA-decoded R²',
    'mmd_mean': 'MMD',
    'e_distance_mean': 'Energy distance',
}
KEYS = {
    'train_visible': {
        'r_squared_mean': 'train_visible_r_squared_mean',
        'pca_decoded_r_squared_mean': 'pca_decoded_train_visible_r_squared_mean',
        'mmd_mean': 'train_visible_mmd_mean',
        'e_distance_mean': 'train_visible_e_distance_mean',
    },
    'val': {
        'r_squared_mean': 'val_r_squared_mean',
        'pca_decoded_r_squared_mean': 'pca_decoded_val_r_squared_mean',
        'mmd_mean': 'val_mmd_mean',
        'e_distance_mean': 'val_e_distance_mean',
    },
    'test': {
        'r_squared_mean': 'test_r_squared_mean',
        'pca_decoded_r_squared_mean': 'pca_decoded_test_r_squared_mean',
        'mmd_mean': 'test_mmd_mean',
        'e_distance_mean': 'test_e_distance_mean',
    },
}
SPLIT_COLORS = {'train_visible': '#263238', 'val': '#2b8a3e', 'test': '#d9480f'}

def read_logs(path: str) -> dict:
    with open(path) as f:
        return json.load(f)

records = []
curve_records = []
for task_id, meta in LOGS.items():
    logs = read_logs(meta['path'])
    for split, metric_map in KEYS.items():
        for metric, key in metric_map.items():
            if key not in logs:
                continue
            arr = np.asarray(logs[key], dtype=float)
            if arr.size == 0:
                continue
            for i, v in enumerate(arr, start=1):
                curve_records.append({
                    'task_id': task_id,
                    'task_label': meta['task_label'],
                    'split': split,
                    'metric': metric,
                    'metric_label': METRIC_GROUPS[metric],
                    'validation_index': i,
                    'step': i * VALID_FREQ,
                    'value': float(v),
                })
            records.append({
                'task_id': task_id,
                'task_label': meta['task_label'],
                'split': split,
                'metric': metric,
                'metric_label': METRIC_GROUPS[metric],
                'n_points': int(arr.size),
                'first': float(arr[0]),
                'last': float(arr[-1]),
                'best': float(np.nanmax(arr) if metric in {'r_squared_mean','pca_decoded_r_squared_mean'} else np.nanmin(arr)),
                'source_path': meta['path'],
            })

summary = pd.DataFrame(records)
curves = pd.DataFrame(curve_records)
summary.to_csv(OUT / 'cellflow_validation_summary.csv', index=False)
curves.to_csv(OUT / 'cellflow_validation_curves_long.csv', index=False)

# Plot validation curves: rows tasks, columns metrics.
task_order = list(LOGS)
fig, axes = plt.subplots(len(task_order), len(METRIC_GROUPS), figsize=(18, 12), sharex=True)
for i, task in enumerate(task_order):
    for j, metric in enumerate(METRIC_GROUPS):
        ax = axes[i, j]
        sub = curves[(curves.task_id == task) & (curves.metric == metric)]
        for split in ['train_visible', 'val', 'test']:
            s = sub[sub.split == split]
            if s.empty:
                continue
            ax.plot(s.step, s.value, marker='o', markersize=2.5, linewidth=1.0, color=SPLIT_COLORS[split], label=split)
        if i == 0:
            ax.set_title(METRIC_GROUPS[metric], fontsize=10)
        if j == 0:
            ax.set_ylabel(LOGS[task]['task_label'], fontsize=9)
        ax.grid(alpha=0.25)
        if i == 0 and j == len(METRIC_GROUPS)-1:
            ax.legend(fontsize=8, bbox_to_anchor=(1.03, 1), loc='upper left')
fig.suptitle('CellFlow validation curves: train-visible / val / test', fontsize=15)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(OUT / 'cellflow_validation_curves_grid.png', dpi=220)
plt.close(fig)

# Plot final validation bar summary.
last = summary.pivot_table(index=['task_id','task_label','split'], columns='metric', values='last', aggfunc='first').reset_index()
last.to_csv(OUT / 'cellflow_validation_last_wide.csv', index=False)
fig, axes = plt.subplots(2, 2, figsize=(15, 9))
for ax, metric in zip(axes.ravel(), METRIC_GROUPS):
    rows = []
    labels = []
    colors = []
    for task in task_order:
        for split in ['train_visible', 'val', 'test']:
            v = summary[(summary.task_id == task) & (summary.split == split) & (summary.metric == metric)]['last']
            if v.empty:
                continue
            rows.append(float(v.iloc[0]))
            labels.append(LOGS[task]['task_label'].replace(' ', '\n') + f'\n{split}')
            colors.append(SPLIT_COLORS[split])
    ax.bar(range(len(rows)), rows, color=colors)
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels(labels, fontsize=6, rotation=0)
    ax.set_title(f'Final {METRIC_GROUPS[metric]}')
    ax.grid(axis='y', alpha=0.25)
fig.suptitle('CellFlow final validation metrics', fontsize=15)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(OUT / 'cellflow_validation_final_bars.png', dpi=220)
plt.close(fig)

# Markdown table.
def fmt(x):
    if pd.isna(x): return 'NA'
    if abs(x) >= 100: return f'{x:.1f}'
    if abs(x) >= 1: return f'{x:.3f}'
    return f'{x:.4f}'

cols = ['r_squared_mean','pca_decoded_r_squared_mean','mmd_mean','e_distance_mean']
table = ['| 任务 | split | R² | PCA-decoded R² | MMD | Energy distance |', '|---|---|---:|---:|---:|---:|']
for task in task_order:
    for split in ['train_visible', 'val', 'test']:
        row = last[(last.task_id == task) & (last.split == split)]
        if row.empty:
            continue
        r = row.iloc[0]
        table.append('| ' + ' | '.join([LOGS[task]['task_label'], split, *[fmt(r.get(c, np.nan)) for c in cols]]) + ' |')
table_md = '\n'.join(table)
(OUT / 'cellflow_validation_summary_zh.md').write_text('# CellFlow validation 指标补充\n\n' + table_md + '\n')

report_path = OUT / 'parse_pbmc_integrated_summary_report_zh.md'
report = report_path.read_text()
insert = f'''\n### 6.1 CellFlow validation 指标\n\nCellFlow 的训练日志中包含 train-visible、val 和 test 的 validation 指标。zero-shot 任务没有显式 val split，因此只显示 train-visible 与 test。\n\n![CellFlow validation curves](cellflow_validation_curves_grid.png)\n\n最终 validation 指标：\n\n![CellFlow validation final bars](cellflow_validation_final_bars.png)\n\n{table_md}\n\n解读：\n\n- donor few-shot 的 validation/test R² 和 PCA-decoded R² 都较高，说明 CellFlow 在 PCA 表示层面能拟合 donor few-shot 的整体结构。\n- donor zero-shot 的 test R² 明显低，虽然 MMD 较低，但 energy distance 很高，说明低维分布距离指标之间存在不一致。\n- celltype 任务中 train-visible 与 test/val 的差距明显，符合 PCA 分析中 cell_type 主导全局表达结构的观察。\n- 这些 validation 指标解释的是 CellFlow 内部表示空间或 PCA-decoded 表现，并不等价于最终 cell-eval 的 DE overlap/precision。\n'''
anchor = '## 7. Perturbation 难度对结果的影响'
if '### 6.1 CellFlow validation 指标' not in report:
    report = report.replace(anchor, insert + '\n' + anchor)
report_path.write_text(report)

slides_path = OUT / 'parse_pbmc_integrated_slides_outline_zh.md'
slides = slides_path.read_text()
insert_slide = '''\n## Slide 8.5 CellFlow validation 指标\n\n内容：\n\n- 展示 CellFlow train-visible / val / test validation curves。\n- 说明 validation 是 PCA 表示空间或 PCA-decoded 指标，不等价于最终 DE-based cell-eval。\n- 强调 donor few-shot validation 高，但 gene-level DE cell-eval 仍明显弱于 State。\n\n建议图片：\n\n- `cellflow_validation_curves_grid.png`\n- `cellflow_validation_final_bars.png`\n'''
if '## Slide 8.5 CellFlow validation 指标' not in slides:
    slides = slides.replace('## Slide 9. Perturbation 难度影响', insert_slide + '\n## Slide 9. Perturbation 难度影响')
slides_path.write_text(slides)

print('Wrote CellFlow validation outputs under', OUT)
print(table_md)
