#!/usr/bin/env python3
"""Summarize Parse-PBMC State vs mean-baseline cell-eval results."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Iterable, List

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

STATE_ROOT = Path('/data/zyfeng/State')
OUTDIR = STATE_ROOT / 'results' / 'summary' / 'parse_pbmc_state_baseline_comparison'

RESULTS = [
    {
        'task': 'celltype_fewshot_pDC_alpha0.3',
        'context_axis': 'cell_type',
        'protocol': 'fewshot',
        'context': 'pDC',
        'alpha': '0.3',
        'method': 'State',
        'path': STATE_ROOT / 'results/state/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/celltype_pdc_alpha03_hf_like/eval_best.ckpt/pDC_agg_results.csv',
    },
    {
        'task': 'celltype_fewshot_pDC_alpha0.3',
        'context_axis': 'cell_type',
        'protocol': 'fewshot',
        'context': 'pDC',
        'alpha': '0.3',
        'method': 'perturbation_mean',
        'path': STATE_ROOT / 'results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/perturbation_mean/pDC_agg_results.csv',
    },
    {
        'task': 'celltype_fewshot_pDC_alpha0.3',
        'context_axis': 'cell_type',
        'protocol': 'fewshot',
        'context': 'pDC',
        'alpha': '0.3',
        'method': 'context_mean',
        'path': STATE_ROOT / 'results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/context_mean/pDC_agg_results.csv',
    },
    {
        'task': 'celltype_zeroshot_pDC',
        'context_axis': 'cell_type',
        'protocol': 'zeroshot',
        'context': 'pDC',
        'alpha': 'NA',
        'method': 'State',
        'path': STATE_ROOT / 'results/state/parse_pbmc/zeroshot/pDC/alpha_na/seed_42/celltype_pdc_zeroshot_hf_like/eval_best.ckpt/pDC_agg_results.csv',
    },
    {
        'task': 'celltype_zeroshot_pDC',
        'context_axis': 'cell_type',
        'protocol': 'zeroshot',
        'context': 'pDC',
        'alpha': 'NA',
        'method': 'perturbation_mean',
        'path': STATE_ROOT / 'results/baselines/parse_pbmc/celltype_context/zeroshot/pDC/seed_42/perturbation_mean/pDC_agg_results.csv',
    },
    {
        'task': 'celltype_zeroshot_pDC',
        'context_axis': 'cell_type',
        'protocol': 'zeroshot',
        'context': 'pDC',
        'alpha': 'NA',
        'method': 'context_mean',
        'path': STATE_ROOT / 'results/baselines/parse_pbmc/celltype_context/zeroshot/pDC/seed_42/context_mean/pDC_agg_results.csv',
    },
    {
        'task': 'donor_fewshot_Donor1_alpha0.3',
        'context_axis': 'donor',
        'protocol': 'fewshot',
        'context': 'Donor1',
        'alpha': '0.3',
        'method': 'State',
        'path': STATE_ROOT / 'results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/eval_best.ckpt/Donor1_agg_results.csv',
    },
    {
        'task': 'donor_fewshot_Donor1_alpha0.3',
        'context_axis': 'donor',
        'protocol': 'fewshot',
        'context': 'Donor1',
        'alpha': '0.3',
        'method': 'perturbation_mean',
        'path': STATE_ROOT / 'results/baselines/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/perturbation_mean/Donor1_agg_results.csv',
    },
    {
        'task': 'donor_fewshot_Donor1_alpha0.3',
        'context_axis': 'donor',
        'protocol': 'fewshot',
        'context': 'Donor1',
        'alpha': '0.3',
        'method': 'context_mean',
        'path': STATE_ROOT / 'results/baselines/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/context_mean/Donor1_agg_results.csv',
    },
    {
        'task': 'donor_zeroshot_Donor1',
        'context_axis': 'donor',
        'protocol': 'zeroshot',
        'context': 'Donor1',
        'alpha': 'NA',
        'method': 'State',
        'path': STATE_ROOT / 'results/state/parse_pbmc_donorctx/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_hf_like/eval_best.ckpt/Donor1_agg_results.csv',
    },
    {
        'task': 'donor_zeroshot_Donor1',
        'context_axis': 'donor',
        'protocol': 'zeroshot',
        'context': 'Donor1',
        'alpha': 'NA',
        'method': 'perturbation_mean',
        'path': STATE_ROOT / 'results/baselines/parse_pbmc/donor_context/zeroshot/Donor1/seed_42/perturbation_mean/Donor1_agg_results.csv',
    },
    {
        'task': 'donor_zeroshot_Donor1',
        'context_axis': 'donor',
        'protocol': 'zeroshot',
        'context': 'Donor1',
        'alpha': 'NA',
        'method': 'context_mean',
        'path': STATE_ROOT / 'results/baselines/parse_pbmc/donor_context/zeroshot/Donor1/seed_42/context_mean/Donor1_agg_results.csv',
    },
]

CELLFLOW_CANDIDATES = [
    STATE_ROOT / 'results/cellflow/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/state_matched/eval_cell_eval/pDC_agg_results.csv',
    STATE_ROOT / 'results/cellflow/parse_pbmc/celltype_context/zeroshot/pDC/alpha_na/seed_42/state_matched/eval_cell_eval/pDC_agg_results.csv',
]

SELECTED_METRICS = [
    'overlap_at_N',
    'precision_at_N',
    'pearson_delta',
    'mse',
    'mae',
    'discrimination_score_l1',
]
LOWER_IS_BETTER = {'mse', 'mae', 'mse_delta', 'mae_delta'}
METHOD_ORDER = ['State', 'perturbation_mean', 'context_mean']
COLORS = {'State': '#1b4d89', 'perturbation_mean': '#d88730', 'context_mean': '#4f8f55'}


def load_mean_row(path: Path) -> Dict[str, float]:
    df = pd.read_csv(path)
    if 'statistic' not in df.columns:
        raise ValueError(f'{path} has no statistic column')
    mean = df.loc[df['statistic'].astype(str) == 'mean']
    if mean.empty:
        raise ValueError(f'{path} has no mean statistic row')
    row = mean.iloc[0]
    out: Dict[str, float] = {}
    for col, val in row.items():
        if col == 'statistic':
            continue
        try:
            out[col] = float(val)
        except Exception:
            pass
    return out


def collect_results() -> tuple[pd.DataFrame, list[dict]]:
    records: List[dict] = []
    missing: List[dict] = []
    for item in RESULTS:
        path = Path(item['path'])
        if not path.exists():
            missing.append({**item, 'reason': 'missing_csv'})
            continue
        means = load_mean_row(path)
        for metric, value in means.items():
            records.append({
                'task': item['task'],
                'context_axis': item['context_axis'],
                'protocol': item['protocol'],
                'context': item['context'],
                'alpha': item['alpha'],
                'method': item['method'],
                'metric': metric,
                'value': value,
                'source_path': str(path),
            })
    df = pd.DataFrame.from_records(records)
    return df, missing


def plot_task_bars(df: pd.DataFrame, outdir: Path) -> None:
    for task, sub in df[df['metric'].isin(SELECTED_METRICS)].groupby('task', sort=False):
        pivot = sub.pivot_table(index='metric', columns='method', values='value', aggfunc='first')
        pivot = pivot.reindex(SELECTED_METRICS).dropna(how='all')
        pivot = pivot[[m for m in METHOD_ORDER if m in pivot.columns]]
        if pivot.empty:
            continue
        fig, axes = plt.subplots(2, 3, figsize=(13, 7))
        axes = axes.ravel()
        for ax, metric in zip(axes, pivot.index):
            vals = pivot.loc[metric].dropna()
            colors = [COLORS.get(m, '#777777') for m in vals.index]
            ax.bar(vals.index, vals.values, color=colors)
            ax.set_title(metric)
            ax.tick_params(axis='x', rotation=25)
            ax.grid(axis='y', alpha=0.25)
        for ax in axes[len(pivot.index):]:
            ax.axis('off')
        fig.suptitle(task, fontsize=14, fontweight='bold')
        fig.tight_layout(rect=[0, 0, 1, 0.95])
        fig.savefig(outdir / f'{task}_selected_metric_bars.png', dpi=220)
        plt.close(fig)


def plot_improvement_heatmap(df: pd.DataFrame, outdir: Path) -> pd.DataFrame:
    rows: List[dict] = []
    selected = df[df['metric'].isin(SELECTED_METRICS)]
    for task, sub in selected.groupby('task', sort=False):
        state = sub[sub['method'] == 'State'].set_index('metric')['value']
        for method in ['perturbation_mean', 'context_mean']:
            other = sub[sub['method'] == method].set_index('metric')['value']
            row = {'comparison': f'{task} | State_vs_{method}', 'task': task, 'baseline': method}
            for metric in SELECTED_METRICS:
                if metric not in state or metric not in other:
                    row[metric] = np.nan
                    continue
                if metric in LOWER_IS_BETTER:
                    row[metric] = other[metric] - state[metric]
                else:
                    row[metric] = state[metric] - other[metric]
            rows.append(row)
    delta = pd.DataFrame(rows)
    delta.to_csv(outdir / 'state_minus_baseline_directional_delta_selected.csv', index=False)

    mat = delta.set_index('comparison')[SELECTED_METRICS]
    fig, ax = plt.subplots(figsize=(12, max(5, 0.5 * len(mat))))
    im = ax.imshow(mat.values.astype(float), aspect='auto', cmap='RdBu_r')
    ax.set_xticks(np.arange(len(mat.columns)), labels=mat.columns, rotation=35, ha='right')
    ax.set_yticks(np.arange(len(mat.index)), labels=mat.index)
    ax.set_title('Directional delta: positive means State is better than baseline')
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat.iat[i, j]
            if pd.notna(val):
                ax.text(j, i, f'{val:.3g}', ha='center', va='center', fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    fig.tight_layout()
    fig.savefig(outdir / 'state_vs_baseline_directional_delta_heatmap.png', dpi=220)
    plt.close(fig)
    return delta


def plot_overview(df: pd.DataFrame, outdir: Path) -> None:
    selected = df[df['metric'].isin(SELECTED_METRICS)].copy()
    tasks = list(selected['task'].drop_duplicates())
    metrics = [m for m in SELECTED_METRICS if m in set(selected['metric'])]
    fig, axes = plt.subplots(len(tasks), len(metrics), figsize=(3.2 * len(metrics), 2.8 * len(tasks)), squeeze=False)
    for i, task in enumerate(tasks):
        for j, metric in enumerate(metrics):
            ax = axes[i, j]
            sub = selected[(selected['task'] == task) & (selected['metric'] == metric)]
            sub = sub.set_index('method').reindex(METHOD_ORDER).dropna(subset=['value']).reset_index()
            ax.bar(sub['method'], sub['value'], color=[COLORS.get(m, '#777777') for m in sub['method']])
            if i == 0:
                ax.set_title(metric)
            if j == 0:
                ax.set_ylabel(task)
            ax.tick_params(axis='x', rotation=35)
            ax.grid(axis='y', alpha=0.25)
    fig.suptitle('Parse-PBMC selected metrics: State vs mean baselines', fontsize=15, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(outdir / 'all_tasks_selected_metric_grid.png', dpi=220)
    plt.close(fig)


def df_to_markdown_simple(df: pd.DataFrame) -> str:
    if df.empty:
        return ''
    cols = list(df.columns)
    lines = ['| ' + ' | '.join(cols) + ' |', '| ' + ' | '.join(['---'] * len(cols)) + ' |']
    for _, row in df.iterrows():
        vals = [str(row[c]) for c in cols]
        lines.append('| ' + ' | '.join(vals) + ' |')
    return '\n'.join(lines)


def write_report(df: pd.DataFrame, missing: list[dict], delta: pd.DataFrame, outdir: Path) -> None:
    summary_rows = []
    for task, sub in delta.groupby('task', sort=False):
        for baseline, bsub in sub.groupby('baseline', sort=False):
            vals = bsub[SELECTED_METRICS].iloc[0]
            n_total = vals.notna().sum()
            n_state_better = (vals.dropna() > 0).sum()
            summary_rows.append({'task': task, 'baseline': baseline, 'n_selected_metrics': int(n_total), 'n_state_better': int(n_state_better)})
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(outdir / 'state_better_metric_count_summary.csv', index=False)

    cellflow_status = []
    for p in CELLFLOW_CANDIDATES:
        cellflow_status.append({'path': str(p), 'exists': p.exists()})
    with open(outdir / 'cellflow_status.json', 'w') as f:
        json.dump(cellflow_status, f, indent=2)

    lines = []
    lines.append('# Parse-PBMC State vs Baseline Comparison\n')
    lines.append('This summary uses the `mean` row from each `*_agg_results.csv`.\n')
    lines.append('For selected directional deltas, positive values mean State is better: higher is better for overlap/precision/correlation/discrimination, lower is better for MSE/MAE.\n')
    lines.append('## Outputs\n')
    for name in [
        'parse_pbmc_state_baseline_metrics_long.csv',
        'parse_pbmc_state_baseline_metrics_wide.csv',
        'all_tasks_selected_metric_grid.png',
        'state_vs_baseline_directional_delta_heatmap.png',
        'state_minus_baseline_directional_delta_selected.csv',
        'state_better_metric_count_summary.csv',
    ]:
        lines.append(f'- `{name}`\n')
    lines.append('\n## State Better Counts On Selected Metrics\n')
    lines.append(df_to_markdown_simple(summary))
    lines.append('\n\n## Missing Or Incomplete Inputs\n')
    if missing:
        lines.append(df_to_markdown_simple(pd.DataFrame(missing)))
    else:
        lines.append('No missing State/baseline CSV inputs.\n')
    lines.append('\n\n## CellFlow Status\n')
    lines.append('CellFlow state-matched celltype outputs currently have `adata_pred/adata_real`, but no valid cell-eval CSV was found. Direct `cell-eval run` failed because CellFlow prediction `.X` contains negative values, while cell-eval expects non-negative norm-log expression matrices. Donor CellFlow prediction is incomplete due to `KeyError: donor_control_pca_mean` in the run log.\n')
    lines.append(df_to_markdown_simple(pd.DataFrame(cellflow_status)))
    (outdir / 'README.md').write_text('\n'.join(lines))


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    df, missing = collect_results()
    if df.empty:
        raise SystemExit('No result rows collected.')
    df.to_csv(OUTDIR / 'parse_pbmc_state_baseline_metrics_long.csv', index=False)
    wide = df.pivot_table(index=['task', 'context_axis', 'protocol', 'context', 'alpha', 'method'], columns='metric', values='value', aggfunc='first').reset_index()
    wide.to_csv(OUTDIR / 'parse_pbmc_state_baseline_metrics_wide.csv', index=False)
    plot_task_bars(df, OUTDIR)
    plot_overview(df, OUTDIR)
    delta = plot_improvement_heatmap(df, OUTDIR)
    write_report(df, missing, delta, OUTDIR)
    print(f'Wrote summary to {OUTDIR}')


if __name__ == '__main__':
    main()
