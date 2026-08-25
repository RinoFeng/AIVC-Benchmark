#!/usr/bin/env python3
from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/data/zyfeng/State/tmp/matplotlib_cache')
Path(os.environ['MPLCONFIGDIR']).mkdir(parents=True, exist_ok=True)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path('/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723')
long = pd.read_csv(OUT / 'integrated_metrics_long.csv')
long_no_cf = long[long['method'] != 'cellflow'].copy()
long_no_cf.to_csv(OUT / 'integrated_metrics_long_no_cellflow.csv', index=False)
wide_no_cf = long_no_cf.pivot_table(
    index=['task_id', 'task_label', 'method', 'method_label'],
    columns='metric',
    values='value',
    aggfunc='first',
).reset_index()
wide_no_cf.to_csv(OUT / 'integrated_metrics_wide_no_cellflow.csv', index=False)

selected_metrics = [
    'overlap_at_N',
    'precision_at_N',
    'pearson_delta',
    'mse',
    'mae',
    'discrimination_score_l1',
]
metric_labels = {
    'overlap_at_N': 'Overlap@N',
    'precision_at_N': 'Precision@N',
    'pearson_delta': 'Pearson delta',
    'mse': 'MSE',
    'mae': 'MAE',
    'discrimination_score_l1': 'Discrimination L1',
}
method_order = ['state_st_hvg', 'state_st_se', 'perturbation_mean', 'context_mean']
method_labels = {
    'state_st_hvg': 'State ST+HVG',
    'state_st_se': 'State ST+SE',
    'perturbation_mean': 'Perturbation mean',
    'context_mean': 'Context mean',
}
colors = {
    'state_st_hvg': '#263238',
    'state_st_se': '#0b7285',
    'perturbation_mean': '#5f3dc4',
    'context_mean': '#2b8a3e',
}
task_order = [
    'celltype_fewshot_pDC_alpha0.3',
    'celltype_zeroshot_pDC',
    'donor_fewshot_Donor1_alpha0.3',
    'donor_zeroshot_Donor1',
]
task_labels = {
    'celltype_fewshot_pDC_alpha0.3': 'celltype few-shot pDC',
    'celltype_zeroshot_pDC': 'celltype zero-shot pDC',
    'donor_fewshot_Donor1_alpha0.3': 'donor few-shot Donor1',
    'donor_zeroshot_Donor1': 'donor zero-shot Donor1',
}

# Main no-CellFlow grid.
fig, axes = plt.subplots(len(task_order), len(selected_metrics), figsize=(20, 12), sharex=False)
for i, task in enumerate(task_order):
    for j, metric in enumerate(selected_metrics):
        ax = axes[i, j]
        sub = long_no_cf[(long_no_cf.task_id == task) & (long_no_cf.metric == metric)].copy()
        sub['order'] = sub.method.map({m: i for i, m in enumerate(method_order)})
        sub = sub.sort_values('order')
        ax.bar(range(len(sub)), sub.value, color=[colors[m] for m in sub.method], width=0.72)
        ax.set_xticks(range(len(sub)))
        ax.set_xticklabels([method_labels[m].replace(' ', '\n') for m in sub.method], fontsize=7)
        if i == 0:
            ax.set_title(metric_labels[metric], fontsize=10)
        if j == 0:
            ax.set_ylabel(task_labels[task], fontsize=9)
        ax.grid(axis='y', alpha=0.25)
fig.suptitle('Parse-PBMC: State and mean baselines only (CellFlow excluded)', fontsize=16)
fig.tight_layout(rect=[0, 0, 1, 0.97])
fig.savefig(OUT / 'integrated_selected_metric_grid_no_cellflow.png', dpi=220)
plt.close(fig)

# Faceted per metric with shared y within each metric, no CellFlow.
for metric in selected_metrics:
    fig, axes = plt.subplots(1, len(task_order), figsize=(18, 4.2), sharey=True)
    vals = long_no_cf[long_no_cf.metric == metric]['value'].dropna()
    ymin = 0 if vals.empty or vals.min() >= 0 else vals.min() * 1.05
    ymax = 1 if vals.empty else vals.max() * 1.12
    if metric in {'mse', 'mae'}:
        ymax = vals.quantile(0.98) * 1.25 if not vals.empty else 1
    for ax, task in zip(axes, task_order):
        sub = long_no_cf[(long_no_cf.task_id == task) & (long_no_cf.metric == metric)].copy()
        sub['order'] = sub.method.map({m: i for i, m in enumerate(method_order)})
        sub = sub.sort_values('order')
        ax.bar(range(len(sub)), sub.value, color=[colors[m] for m in sub.method], width=0.72)
        ax.set_title(task_labels[task], fontsize=9)
        ax.set_xticks(range(len(sub)))
        ax.set_xticklabels([method_labels[m].replace(' ', '\n') for m in sub.method], fontsize=7)
        ax.set_ylim(ymin, ymax)
        ax.grid(axis='y', alpha=0.25)
    fig.suptitle(f'{metric_labels[metric]} without CellFlow', fontsize=14)
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(OUT / f'{metric}_no_cellflow_task_bars.png', dpi=220)
    plt.close(fig)

# Donor zero-shot focused no CellFlow plot.
focus = long_no_cf[long_no_cf.task_id == 'donor_zeroshot_Donor1'].copy()
fig, axes = plt.subplots(2, 3, figsize=(14, 8))
for ax, metric in zip(axes.ravel(), selected_metrics):
    sub = focus[focus.metric == metric].copy()
    sub['order'] = sub.method.map({m: i for i, m in enumerate(method_order)})
    sub = sub.sort_values('order')
    ax.bar(range(len(sub)), sub.value, color=[colors[m] for m in sub.method], width=0.72)
    ax.set_title(metric_labels[metric])
    ax.set_xticks(range(len(sub)))
    ax.set_xticklabels([method_labels[m].replace(' ', '\n') for m in sub.method], fontsize=8)
    ax.grid(axis='y', alpha=0.25)
fig.suptitle('Donor1 zero-shot without CellFlow: ST+HVG / ST+SE / baselines', fontsize=14)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(OUT / 'donor_zeroshot_no_cellflow_st_baseline_comparison.png', dpi=220)
plt.close(fig)

# Append a short note file listing generated no-cellflow plots.
note = '''# No-CellFlow 图表补充说明

这些图排除了 CellFlow，只保留 State ST+HVG、已完成的 State ST+SE、perturbation mean 和 context mean。用途是避免 CellFlow 某些异常大的误差指标压缩 y 轴，导致 State 与 baseline 之间差异不明显。

## 主要图

- `integrated_selected_metric_grid_no_cellflow.png`：四任务 × 六指标总览，排除 CellFlow。
- `donor_zeroshot_no_cellflow_st_baseline_comparison.png`：donor zero-shot 中 ST+HVG/ST+SE/baseline 细节。

## 单指标图

- `overlap_at_N_no_cellflow_task_bars.png`
- `precision_at_N_no_cellflow_task_bars.png`
- `pearson_delta_no_cellflow_task_bars.png`
- `mse_no_cellflow_task_bars.png`
- `mae_no_cellflow_task_bars.png`
- `discrimination_score_l1_no_cellflow_task_bars.png`

## 对应表

- `integrated_metrics_long_no_cellflow.csv`
- `integrated_metrics_wide_no_cellflow.csv`
'''
(OUT / 'no_cellflow_plot_notes.md').write_text(note)
print(f'Wrote no-CellFlow plots to {OUT}')
