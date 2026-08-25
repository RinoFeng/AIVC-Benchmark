#!/usr/bin/env python3
"""Summarize Parse-PBMC State ST+HVG, CellFlow, and mean-baseline cell-eval metrics."""
from __future__ import annotations

from pathlib import Path
import json
import math
import os

# Keep matplotlib cache inside /data/zyfeng, not /tmp or $HOME.
os.environ.setdefault('MPLCONFIGDIR', '/data/zyfeng/State/tmp/matplotlib')
Path(os.environ['MPLCONFIGDIR']).mkdir(parents=True, exist_ok=True)

import pandas as pd
import matplotlib.pyplot as plt

OUT_DIR = Path('/data/zyfeng/State/results/summary/parse_pbmc_state_cellflow_baseline_comparison')
OUT_DIR.mkdir(parents=True, exist_ok=True)

TASKS = [
    {
        'task_id': 'celltype_fewshot_pDC_alpha0.3',
        'context_type': 'celltype',
        'protocol': 'fewshot',
        'context': 'pDC',
        'alpha': '0.3',
        'state': '/data/zyfeng/State/results/state/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/celltype_pdc_alpha03_hf_like/eval_best.ckpt/pDC_agg_results.csv',
        'cellflow': '/data/zyfeng/State/results/cellflow/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/state_matched_stabilized/cell_eval_minimal/pDC_agg_results.csv',
        'context_mean': '/data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/context_mean/pDC_agg_results.csv',
        'perturbation_mean': '/data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/perturbation_mean/pDC_agg_results.csv',
    },
    {
        'task_id': 'celltype_zeroshot_pDC',
        'context_type': 'celltype',
        'protocol': 'zeroshot',
        'context': 'pDC',
        'alpha': 'NA',
        'state': '/data/zyfeng/State/results/state/parse_pbmc/zeroshot/pDC/alpha_na/seed_42/celltype_pdc_zeroshot_hf_like/eval_best.ckpt/pDC_agg_results.csv',
        'cellflow': '/data/zyfeng/State/results/cellflow/parse_pbmc/celltype_context/zeroshot/pDC/alpha_na/seed_42/state_matched_stabilized/cell_eval_minimal/pDC_agg_results.csv',
        'context_mean': '/data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/zeroshot/pDC/seed_42/context_mean/pDC_agg_results.csv',
        'perturbation_mean': '/data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/zeroshot/pDC/seed_42/perturbation_mean/pDC_agg_results.csv',
    },
    {
        'task_id': 'donor_fewshot_Donor1_alpha0.3',
        'context_type': 'donor',
        'protocol': 'fewshot',
        'context': 'Donor1',
        'alpha': '0.3',
        'state': '/data/zyfeng/State/results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/eval_best.ckpt/Donor1_agg_results.csv',
        'cellflow': '/data/zyfeng/State/results/cellflow/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/state_matched_stabilized/cell_eval_minimal/Donor1_agg_results.csv',
        'context_mean': '/data/zyfeng/State/results/baselines/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/context_mean/Donor1_agg_results.csv',
        'perturbation_mean': '/data/zyfeng/State/results/baselines/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/perturbation_mean/Donor1_agg_results.csv',
    },
    {
        'task_id': 'donor_zeroshot_Donor1',
        'context_type': 'donor',
        'protocol': 'zeroshot',
        'context': 'Donor1',
        'alpha': 'NA',
        'state': '/data/zyfeng/State/results/state/parse_pbmc_donorctx/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_hf_like/eval_best.ckpt/Donor1_agg_results.csv',
        'cellflow': '/data/zyfeng/State/results/cellflow/parse_pbmc/donor_context/zeroshot/Donor1/alpha_na/seed_42/state_matched_stabilized/cell_eval_minimal/Donor1_agg_results.csv',
        'context_mean': '/data/zyfeng/State/results/baselines/parse_pbmc/donor_context/zeroshot/Donor1/seed_42/context_mean/Donor1_agg_results.csv',
        'perturbation_mean': '/data/zyfeng/State/results/baselines/parse_pbmc/donor_context/zeroshot/Donor1/seed_42/perturbation_mean/Donor1_agg_results.csv',
    },
]

METHOD_LABELS = {
    'state': 'State ST+HVG',
    'cellflow': 'CellFlow',
    'context_mean': 'Context mean baseline',
    'perturbation_mean': 'Perturbation mean baseline',
}

COMMON_METRICS = [
    'overlap_at_N',
    'precision_at_N',
    'pearson_delta',
    'mse',
    'mae',
    'discrimination_score_l1',
]
ALL_SHARED_MINIMAL_METRICS = [
    'overlap_at_N',
    'precision_at_N',
    'de_nsig_counts_real',
    'de_nsig_counts_pred',
    'pearson_delta',
    'mse',
    'mae',
    'discrimination_score_l1',
]
LOWER_IS_BETTER = {'mse', 'mae'}
HIGHER_IS_BETTER = {'overlap_at_N', 'precision_at_N', 'pearson_delta', 'discrimination_score_l1'}


def load_agg(path: str) -> pd.DataFrame:
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(path)
    df = pd.read_csv(p)
    if 'statistic' not in df.columns:
        raise ValueError(f'Missing statistic column: {path}')
    return df


records = []
status = []
for task in TASKS:
    for method_key in ['state', 'cellflow', 'context_mean', 'perturbation_mean']:
        path = task[method_key]
        try:
            df = load_agg(path)
            available = [c for c in df.columns if c != 'statistic']
            for _, row in df.iterrows():
                stat = row['statistic']
                for metric in available:
                    val = row[metric]
                    if pd.isna(val):
                        continue
                    records.append({
                        'task_id': task['task_id'],
                        'context_type': task['context_type'],
                        'protocol': task['protocol'],
                        'context': task['context'],
                        'alpha': task['alpha'],
                        'method': method_key,
                        'method_label': METHOD_LABELS[method_key],
                        'statistic': stat,
                        'metric': metric,
                        'value': float(val),
                        'source_path': path,
                    })
            status.append({**{k: task[k] for k in ['task_id', 'context_type', 'protocol', 'context', 'alpha']}, 'method': method_key, 'path': path, 'status': 'ok', 'n_metrics': len(available)})
        except Exception as exc:
            status.append({**{k: task[k] for k in ['task_id', 'context_type', 'protocol', 'context', 'alpha']}, 'method': method_key, 'path': path, 'status': f'error: {exc}', 'n_metrics': 0})

long_df = pd.DataFrame.from_records(records)
status_df = pd.DataFrame.from_records(status)
long_path = OUT_DIR / 'parse_pbmc_state_cellflow_baseline_metrics_long.csv'
status_path = OUT_DIR / 'input_status.csv'
long_df.to_csv(long_path, index=False)
status_df.to_csv(status_path, index=False)

mean_df = long_df[long_df['statistic'] == 'mean'].copy()
mean_path = OUT_DIR / 'parse_pbmc_state_cellflow_baseline_metric_means.csv'
mean_df.to_csv(mean_path, index=False)

wide = mean_df.pivot_table(
    index=['task_id', 'context_type', 'protocol', 'context', 'alpha', 'metric'],
    columns='method_label', values='value', aggfunc='first'
).reset_index()
wide_path = OUT_DIR / 'parse_pbmc_state_cellflow_baseline_metric_means_wide.csv'
wide.to_csv(wide_path, index=False)

# Directional deltas against State for the main comparable metrics.
deltas = []
for _, row in wide.iterrows():
    metric = row['metric']
    if metric not in COMMON_METRICS or 'State ST+HVG' not in row or pd.isna(row.get('State ST+HVG')):
        continue
    state_val = row['State ST+HVG']
    for comp in ['CellFlow', 'Context mean baseline', 'Perturbation mean baseline']:
        if comp not in row or pd.isna(row.get(comp)):
            continue
        comp_val = row[comp]
        raw_delta = state_val - comp_val
        if metric in LOWER_IS_BETTER:
            directional_delta = comp_val - state_val
        elif metric in HIGHER_IS_BETTER:
            directional_delta = state_val - comp_val
        else:
            directional_delta = math.nan
        deltas.append({
            'task_id': row['task_id'],
            'context_type': row['context_type'],
            'protocol': row['protocol'],
            'context': row['context'],
            'alpha': row['alpha'],
            'metric': metric,
            'comparison': f'State ST+HVG vs {comp}',
            'state_value': state_val,
            'comparison_value': comp_val,
            'raw_state_minus_comparison': raw_delta,
            'directional_state_advantage': directional_delta,
        })

delta_df = pd.DataFrame(deltas)
delta_path = OUT_DIR / 'state_vs_cellflow_baseline_directional_deltas.csv'
delta_df.to_csv(delta_path, index=False)

# Plot helpers.
plt.rcParams.update({
    'figure.dpi': 140,
    'savefig.dpi': 180,
    'font.size': 9,
    'axes.titlesize': 10,
    'axes.labelsize': 9,
})
colors = {
    'State ST+HVG': '#1f4e79',
    'CellFlow': '#c4512b',
    'Context mean baseline': '#4c8c2b',
    'Perturbation mean baseline': '#7a5195',
}

# Per-task metric bar panels.
for task in TASKS:
    sub = mean_df[(mean_df['task_id'] == task['task_id']) & (mean_df['metric'].isin(COMMON_METRICS))].copy()
    if sub.empty:
        continue
    fig, axes = plt.subplots(2, 3, figsize=(14, 7))
    axes = axes.ravel()
    for ax, metric in zip(axes, COMMON_METRICS):
        mdf = sub[sub['metric'] == metric].copy()
        order = ['State ST+HVG', 'CellFlow', 'Context mean baseline', 'Perturbation mean baseline']
        mdf['method_label'] = pd.Categorical(mdf['method_label'], categories=order, ordered=True)
        mdf = mdf.sort_values('method_label')
        ax.bar(mdf['method_label'].astype(str), mdf['value'], color=[colors.get(x, '#777') for x in mdf['method_label'].astype(str)])
        ax.set_title(metric)
        ax.tick_params(axis='x', labelrotation=35)
        ax.grid(axis='y', alpha=0.25)
    fig.suptitle(f"{task['task_id']} - mean cell-eval metrics", y=1.02, fontsize=12)
    fig.tight_layout()
    fig.savefig(OUT_DIR / f"{task['task_id']}_mean_metric_bars.png", bbox_inches='tight')
    plt.close(fig)

# Combined task x metric grid: State, CellFlow, and baselines.
plot_df = mean_df[mean_df['metric'].isin(COMMON_METRICS)].copy()
method_order = ['State ST+HVG', 'CellFlow', 'Context mean baseline', 'Perturbation mean baseline']
fig, axes = plt.subplots(len(COMMON_METRICS), 1, figsize=(15, 3.2 * len(COMMON_METRICS)))
if len(COMMON_METRICS) == 1:
    axes = [axes]
for ax, metric in zip(axes, COMMON_METRICS):
    sub = plot_df[plot_df['metric'] == metric].copy()
    tasks = [t['task_id'] for t in TASKS]
    width = 0.18
    x = list(range(len(tasks)))
    for i, method in enumerate(method_order):
        vals = []
        for task_id in tasks:
            v = sub[(sub['task_id'] == task_id) & (sub['method_label'] == method)]['value']
            vals.append(float(v.iloc[0]) if len(v) else math.nan)
        xpos = [xx + (i - 1.5) * width for xx in x]
        ax.bar(xpos, vals, width=width, label=method, color=colors[method])
    ax.set_title(metric)
    ax.set_xticks(x)
    ax.set_xticklabels(tasks, rotation=20, ha='right')
    ax.grid(axis='y', alpha=0.25)
    if metric in LOWER_IS_BETTER:
        ax.set_ylabel('mean; lower is better')
    elif metric in HIGHER_IS_BETTER:
        ax.set_ylabel('mean; higher is better')
    else:
        ax.set_ylabel('mean')
axes[0].legend(ncol=4, loc='upper center', bbox_to_anchor=(0.5, 1.32))
fig.tight_layout()
fig.savefig(OUT_DIR / 'all_tasks_state_cellflow_baseline_metric_grid.png', bbox_inches='tight')
plt.close(fig)

# Directional State advantage heatmap against CellFlow and baselines.
if not delta_df.empty:
    for comp in delta_df['comparison'].unique():
        sub = delta_df[delta_df['comparison'] == comp].copy()
        mat = sub.pivot_table(index='metric', columns='task_id', values='directional_state_advantage', aggfunc='first')
        mat = mat.reindex(COMMON_METRICS)
        fig, ax = plt.subplots(figsize=(12, 4.8))
        vmax = float(pd.Series(mat.to_numpy().ravel()).dropna().abs().max()) if mat.notna().any().any() else 1.0
        if not math.isfinite(vmax) or vmax == 0:
            vmax = 1.0
        im = ax.imshow(mat, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
        ax.set_xticks(range(len(mat.columns)))
        ax.set_xticklabels(mat.columns, rotation=25, ha='right')
        ax.set_yticks(range(len(mat.index)))
        ax.set_yticklabels(mat.index)
        ax.set_title(f'Directional State advantage: {comp}\npositive means State is better by metric direction')
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = mat.iloc[i, j]
                if pd.notna(val):
                    ax.text(j, i, f'{val:.3g}', ha='center', va='center', fontsize=8)
        fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
        fig.tight_layout()
        safe = comp.replace('State ST+HVG vs ', '').replace(' ', '_').replace('+', '').lower()
        fig.savefig(OUT_DIR / f'state_advantage_vs_{safe}_heatmap.png', bbox_inches='tight')
        plt.close(fig)

# Compact numeric summary: count metrics where State is better.
summary_rows = []
if not delta_df.empty:
    for (task_id, comp), sub in delta_df.groupby(['task_id', 'comparison']):
        valid = sub.dropna(subset=['directional_state_advantage'])
        summary_rows.append({
            'task_id': task_id,
            'comparison': comp,
            'n_directional_metrics': len(valid),
            'state_better_count': int((valid['directional_state_advantage'] > 0).sum()),
            'state_tie_count': int((valid['directional_state_advantage'] == 0).sum()),
            'state_worse_count': int((valid['directional_state_advantage'] < 0).sum()),
            'mean_directional_state_advantage': valid['directional_state_advantage'].mean() if len(valid) else math.nan,
        })
summary_df = pd.DataFrame(summary_rows)
summary_path = OUT_DIR / 'state_directional_advantage_count_summary.csv'
summary_df.to_csv(summary_path, index=False)

readme = f"""
# Parse-PBMC: State ST+HVG, CellFlow, and Baseline Comparison

This folder summarizes four Parse-PBMC benchmark tasks:

1. `celltype_fewshot_pDC_alpha0.3`
2. `celltype_zeroshot_pDC`
3. `donor_fewshot_Donor1_alpha0.3`
4. `donor_zeroshot_Donor1`

Compared methods:

- `State ST+HVG`: State model trained/evaluated on HVG representation.
- `CellFlow`: state-matched CellFlow runs with minimal cell-eval output.
- `Context mean baseline`: mean baseline using context-level mean prediction.
- `Perturbation mean baseline`: mean baseline using perturbation-level mean prediction.

Important limitation:

- State output contains more cell-eval metrics than CellFlow/baseline minimal runs.
- Cross-method plots therefore use the shared minimal metric set:
  `{', '.join(COMMON_METRICS)}`.
- Full long-format values are still preserved in `{long_path.name}`.

Generated files:

- `{long_path.name}`: all statistics from every available `agg_results.csv`.
- `{mean_path.name}`: only `statistic == mean` rows.
- `{wide_path.name}`: mean metrics in task x metric x method wide format.
- `{delta_path.name}`: directional State advantage against CellFlow and baselines.
- `{summary_path.name}`: count of metrics where State is better/worse/tied by task.
- `all_tasks_state_cellflow_baseline_metric_grid.png`: main comparison figure.
- `*_mean_metric_bars.png`: per-task barplots.
- `state_advantage_vs_*_heatmap.png`: directional advantage heatmaps.

Metric direction used for directional comparison:

- Higher is better: `{', '.join(sorted(HIGHER_IS_BETTER))}`.
- Lower is better: `{', '.join(sorted(LOWER_IS_BETTER))}`.
- `de_nsig_counts_real` and `de_nsig_counts_pred` are descriptive and excluded from directional ranking.
""".strip() + "\n"
(OUT_DIR / 'README.md').write_text(readme)

print(json.dumps({
    'output_dir': str(OUT_DIR),
    'long_csv': str(long_path),
    'mean_csv': str(mean_path),
    'wide_csv': str(wide_path),
    'delta_csv': str(delta_path),
    'summary_csv': str(summary_path),
}, indent=2))
