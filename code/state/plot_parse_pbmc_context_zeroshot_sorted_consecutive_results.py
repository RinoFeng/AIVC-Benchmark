#!/usr/bin/env python3
from __future__ import annotations

import os
os.environ.setdefault('TMPDIR', '/data/zyfeng/State/tmp')
os.environ.setdefault('MPLCONFIGDIR', '/data/zyfeng/State/tmp/matplotlib_cache')
os.environ.setdefault('NUMBA_CACHE_DIR', '/data/zyfeng/State/tmp/numba_cache')
for _p in (os.environ['TMPDIR'], os.environ['MPLCONFIGDIR'], os.environ['NUMBA_CACHE_DIR']):
    os.makedirs(_p, exist_ok=True)

from pathlib import Path
import math
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TASKS = {
    'donor8_train1_val3_test': Path('/data/zyfeng/State/results/state/parse_pbmc_donor8_train1_val3_test_zeroshot_sorted_consecutive/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor9_test3_seed42_st_hvg_sorted_consecutive/donor8train_valDonor9_test3_seed42_st_hvg_sorted_consecutive'),
    'celltype13_train1_val4_test': Path('/data/zyfeng/State/results/state/parse_pbmc_celltype13_train1_val4_test_zeroshot_sorted_consecutive/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_hvg_sorted_consecutive/celltype_val_cDC_test4_seed42_st_hvg_sorted_consecutive'),
}
OUT = Path('/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_sorted_consecutive_100k')
OUT.mkdir(parents=True, exist_ok=True)

PLOT_METRICS = [
    'overlap_at_N', 'precision_at_N', 'de_nsig_counts_real', 'de_nsig_counts_pred',
    'pearson_delta', 'mse', 'mae', 'discrimination_score_l1'
]
HIGHER = {'overlap_at_N','precision_at_N','pearson_delta','discrimination_score_l1'}
LOWER = {'mse','mae'}


def numify(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for c in out.columns:
        try:
            out[c] = pd.to_numeric(out[c])
        except Exception:
            pass
    return out


def markdown_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ['| ' + ' | '.join(cols) + ' |', '| ' + ' | '.join(['---'] * len(cols)) + ' |']
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if isinstance(v, (float, np.floating)):
                vals.append(f'{v:.6g}')
            else:
                vals.append(str(v))
        lines.append('| ' + ' | '.join(vals) + ' |')
    return '\n'.join(lines)


def eval_label(path: Path) -> str:
    name = path.name
    for suf in ['_agg_results.csv', '_results.csv']:
        if name.endswith(suf):
            return name[:-len(suf)]
    return name


def load_task(task_id: str, run_dir: Path):
    metrics_path = run_dir / 'version_0/metrics.csv'
    eval_dir = run_dir / 'eval_best.ckpt'
    metrics = numify(pd.read_csv(metrics_path))
    agg_rows = []
    pert_rows = []
    for p in sorted(eval_dir.glob('*_agg_results.csv')):
        label = eval_label(p)
        df = pd.read_csv(p)
        if 'statistic' in df.columns and (df['statistic'] == 'mean').any():
            rec = df.loc[df['statistic'] == 'mean'].iloc[0].to_dict()
        else:
            rec = df.iloc[0].to_dict()
        rec['target_context'] = label
        rec['task_id'] = task_id
        agg_rows.append(rec)
    for p in sorted(eval_dir.glob('*_results.csv')):
        label = eval_label(p)
        df = pd.read_csv(p)
        df['target_context'] = label
        df['task_id'] = task_id
        pert_rows.append(df)
    agg = numify(pd.DataFrame(agg_rows))
    pert = numify(pd.concat(pert_rows, ignore_index=True)) if pert_rows else pd.DataFrame()
    return metrics, agg, pert


def plot_training(task_id: str, metrics: pd.DataFrame, outdir: Path):
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    train = metrics[['step','train_loss']].dropna() if {'step','train_loss'} <= set(metrics.columns) else pd.DataFrame()
    val = metrics[['step','val_loss']].dropna() if {'step','val_loss'} <= set(metrics.columns) else pd.DataFrame()
    if len(train):
        axes[0].plot(train.step, train.train_loss, lw=1.2, color='#2b6cb0', alpha=0.75, label='train_loss')
        axes[0].plot(train.step, train.train_loss.rolling(30, min_periods=1).mean(), lw=2.0, color='#153e75', label='rolling mean')
    if len(val):
        axes[0].scatter(val.step, val.val_loss, color='#c53030', s=26, label='val_loss')
        axes[0].plot(val.step, val.val_loss, color='#c53030', lw=1.0, alpha=0.65)
    axes[0].set_title(f'{task_id}: train/val loss')
    axes[0].set_ylabel('loss')
    axes[0].grid(alpha=0.25)
    axes[0].legend(frameon=False)
    if 'batches_per_second' in metrics.columns:
        speed = metrics[['step','batches_per_second']].dropna()
        axes[1].plot(speed.step, speed.batches_per_second, lw=1.1, color='#2f855a', alpha=0.8)
        axes[1].plot(speed.step, speed.batches_per_second.rolling(30, min_periods=1).mean(), lw=2.0, color='#22543d')
    axes[1].set_xlabel('step')
    axes[1].set_ylabel('batches/sec')
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(outdir / f'{task_id}_training_loss_speed.png', dpi=220)
    plt.close(fig)


def plot_agg(task_id: str, agg: pd.DataFrame, outdir: Path):
    metrics = [m for m in PLOT_METRICS if m in agg.columns]
    ncols = 4
    nrows = math.ceil(len(metrics) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4*ncols, 3.15*nrows))
    axes = np.array(axes).reshape(-1)
    labels = agg['target_context'].astype(str).tolist()
    for ax, metric in zip(axes, metrics):
        vals = pd.to_numeric(agg[metric], errors='coerce').values
        color = '#2c7a7b' if metric in HIGHER else '#b7791f' if metric in LOWER else '#4a5568'
        ax.bar(labels, vals, color=color, alpha=0.86)
        ax.set_title(metric)
        ax.tick_params(axis='x', rotation=35)
        ax.grid(axis='y', alpha=0.25)
        for i, v in enumerate(vals):
            if np.isfinite(v):
                ax.text(i, v, f'{v:.3g}', ha='center', va='bottom', fontsize=8)
    for ax in axes[len(metrics):]:
        ax.axis('off')
    fig.suptitle(f'{task_id}: aggregate cell-eval metrics', y=1.01, fontsize=14)
    fig.tight_layout()
    fig.savefig(outdir / f'{task_id}_cell_eval_metric_grid.png', dpi=220, bbox_inches='tight')
    plt.close(fig)


def plot_heatmap(task_id: str, pert: pd.DataFrame, outdir: Path):
    if pert.empty or 'pearson_delta' not in pert.columns:
        return
    pert_col = 'perturbation' if 'perturbation' in pert.columns else 'cytokine' if 'cytokine' in pert.columns else pert.columns[0]
    pivot = pert.pivot_table(index=pert_col, columns='target_context', values='pearson_delta', aggfunc='mean')
    p2 = pivot.copy()
    p2['range'] = p2.max(axis=1) - p2.min(axis=1)
    p2 = p2.sort_values('range', ascending=False).drop(columns='range').head(40)
    fig, ax = plt.subplots(figsize=(7, max(7, 0.2*len(p2))))
    im = ax.imshow(p2.values, aspect='auto', cmap='viridis')
    ax.set_xticks(range(len(p2.columns)), labels=p2.columns, rotation=35)
    ax.set_yticks(range(len(p2.index)), labels=p2.index, fontsize=8)
    ax.set_title(f'{task_id}: top variable perturbations by pearson_delta')
    fig.colorbar(im, ax=ax, label='pearson_delta')
    fig.tight_layout()
    fig.savefig(outdir / f'{task_id}_pearson_delta_heatmap_top40.png', dpi=220)
    plt.close(fig)


def plot_combined(all_agg: pd.DataFrame):
    metrics = ['pearson_delta','mse','mae','discrimination_score_l1','de_nsig_counts_real','de_nsig_counts_pred','overlap_at_N','precision_at_N']
    metrics = [m for m in metrics if m in all_agg.columns]
    ncols = 4
    nrows = math.ceil(len(metrics)/ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.4*ncols, 3.4*nrows))
    axes = np.array(axes).reshape(-1)
    plot_df = all_agg.copy()
    plot_df['label'] = plot_df['task_id'] + '\n' + plot_df['target_context'].astype(str)
    labels = plot_df['label'].tolist()
    for ax, metric in zip(axes, metrics):
        vals = pd.to_numeric(plot_df[metric], errors='coerce').values
        colors = ['#2b6cb0' if 'donor' in t else '#805ad5' for t in plot_df['task_id']]
        ax.bar(range(len(vals)), vals, color=colors, alpha=0.85)
        ax.set_title(metric)
        ax.set_xticks(range(len(labels)), labels=labels, rotation=60, ha='right', fontsize=8)
        ax.grid(axis='y', alpha=0.25)
    for ax in axes[len(metrics):]:
        ax.axis('off')
    fig.suptitle('Sorted/consecutive 100k no-pseudobulk: donor vs celltype tasks', y=1.01, fontsize=14)
    fig.tight_layout()
    fig.savefig(OUT / 'combined_cell_eval_metric_grid.png', dpi=220, bbox_inches='tight')
    plt.close(fig)


def training_summary(task_id: str, metrics: pd.DataFrame) -> dict:
    train = metrics[['step','train_loss']].dropna() if {'step','train_loss'} <= set(metrics.columns) else pd.DataFrame()
    val = metrics[['step','val_loss']].dropna() if {'step','val_loss'} <= set(metrics.columns) else pd.DataFrame()
    speed = metrics[['step','batches_per_second']].dropna() if {'step','batches_per_second'} <= set(metrics.columns) else pd.DataFrame()
    return {
        'task_id': task_id,
        'last_step': int(train.step.max()) if len(train) else np.nan,
        'final_train_loss': float(train.train_loss.iloc[-1]) if len(train) else np.nan,
        'min_train_loss': float(train.train_loss.min()) if len(train) else np.nan,
        'n_val_points': int(len(val)),
        'final_val_loss': float(val.val_loss.iloc[-1]) if len(val) else np.nan,
        'min_val_loss': float(val.val_loss.min()) if len(val) else np.nan,
        'median_batches_per_second': float(speed.batches_per_second.median()) if len(speed) else np.nan,
        'last_batches_per_second': float(speed.batches_per_second.iloc[-1]) if len(speed) else np.nan,
    }


def main():
    all_agg = []
    all_pert = []
    train_rows = []
    report = ['# Parse-PBMC Context Zero-shot Sorted/Consecutive 100k Summary\n']
    for task_id, run_dir in TASKS.items():
        outdir = OUT / task_id
        outdir.mkdir(parents=True, exist_ok=True)
        metrics, agg, pert = load_task(task_id, run_dir)
        metrics.to_csv(outdir / 'training_metrics.csv', index=False)
        agg.to_csv(outdir / 'agg_metrics_mean.csv', index=False)
        if not pert.empty:
            pert.to_csv(outdir / 'perturbation_metrics_long.csv', index=False)
        plot_training(task_id, metrics, outdir)
        plot_agg(task_id, agg, outdir)
        plot_heatmap(task_id, pert, outdir)
        all_agg.append(agg)
        all_pert.append(pert)
        train_rows.append(training_summary(task_id, metrics))
        report.append(f'## {task_id}\n')
        report.append(f'- Run dir: `{run_dir}`')
        report.append(f'- Training plot: `{task_id}/{task_id}_training_loss_speed.png`')
        report.append(f'- Cell-eval plot: `{task_id}/{task_id}_cell_eval_metric_grid.png`')
        report.append(markdown_table(agg[['target_context'] + [m for m in PLOT_METRICS if m in agg.columns]]))
        report.append('')
    all_agg_df = pd.concat(all_agg, ignore_index=True)
    all_pert_df = pd.concat(all_pert, ignore_index=True)
    train_df = pd.DataFrame(train_rows)
    all_agg_df.to_csv(OUT / 'all_agg_metrics_mean.csv', index=False)
    all_pert_df.to_csv(OUT / 'all_perturbation_metrics_long.csv', index=False)
    train_df.to_csv(OUT / 'training_summary.csv', index=False)
    plot_combined(all_agg_df)
    report.insert(1, '## Training Summary\n' + markdown_table(train_df) + '\n')
    report.insert(2, '## Combined Plot\n![combined](combined_cell_eval_metric_grid.png)\n')
    (OUT / 'parse_pbmc_context_zeroshot_sorted_consecutive_summary_zh.md').write_text('\n'.join(report))
    print(f'Wrote summary to {OUT}')

if __name__ == '__main__':
    main()
