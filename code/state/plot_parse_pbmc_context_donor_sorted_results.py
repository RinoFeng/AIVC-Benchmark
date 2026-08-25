#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path
import math
import os
os.environ.setdefault('TMPDIR', '/data/zyfeng/State/tmp')
os.environ.setdefault('MPLCONFIGDIR', '/data/zyfeng/State/tmp/matplotlib_cache')
os.environ.setdefault('NUMBA_CACHE_DIR', '/data/zyfeng/State/tmp/numba_cache')
for _p in (os.environ['TMPDIR'], os.environ['MPLCONFIGDIR'], os.environ['NUMBA_CACHE_DIR']):
    os.makedirs(_p, exist_ok=True)
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

RUN_DIR = Path('/data/zyfeng/State/results/state/parse_pbmc_donor8_train1_val3_test_zeroshot_sorted_consecutive/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor9_test3_seed42_st_hvg_sorted_consecutive/donor8train_valDonor9_test3_seed42_st_hvg_sorted_consecutive')
METRICS = RUN_DIR / 'version_0/metrics.csv'
EVAL_DIR = RUN_DIR / 'eval_best.ckpt'
OUT_DIR = RUN_DIR / 'summary_plots'
OUT_DIR.mkdir(parents=True, exist_ok=True)

HIGHER_BETTER = {'overlap_at_N','precision_at_N','pearson_delta','discrimination_score_l1','discrimination_score_l2','discrimination_score_cosine'}
LOWER_BETTER = {'mse','mae','mae_delta'}
PLOT_METRICS = ['overlap_at_N','precision_at_N','pearson_delta','mse','mae','discrimination_score_l1','de_nsig_counts_real','de_nsig_counts_pred']


def load_metrics():
    df = pd.read_csv(METRICS)
    for col in df.columns:
        try:
            df[col] = pd.to_numeric(df[col])
        except Exception:
            pass
    return df


def plot_training(df):
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    ax = axes[0]
    train = df[['step','train_loss']].dropna()
    ax.plot(train['step'], train['train_loss'], color='#1f77b4', lw=1.5, label='train_loss')
    if len(train) >= 10:
        ax.plot(train['step'], train['train_loss'].rolling(20, min_periods=1).mean(), color='#0b3c5d', lw=2.2, label='rolling mean (20 logs)')
    val = df[['step','val_loss']].dropna() if 'val_loss' in df else pd.DataFrame()
    if len(val):
        ax.scatter(val['step'], val['val_loss'], color='#d62728', s=32, label='val_loss')
        ax.plot(val['step'], val['val_loss'], color='#d62728', lw=1, alpha=0.7)
    ax.set_ylabel('loss')
    ax.set_title('Donor8 train / Donor9 val / Donor10-12 test: training curve')
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)

    ax = axes[1]
    if 'batches_per_second' in df:
        speed = df[['step','batches_per_second']].dropna()
        ax.plot(speed['step'], speed['batches_per_second'], color='#2ca02c', lw=1.2)
        if len(speed) >= 10:
            ax.plot(speed['step'], speed['batches_per_second'].rolling(20, min_periods=1).mean(), color='#145a32', lw=2.0)
        ax.set_ylabel('batches / sec')
    ax.set_xlabel('step')
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT_DIR / 'training_loss_and_speed.png', dpi=220)
    plt.close(fig)


def load_agg():
    rows=[]
    for p in sorted(EVAL_DIR.glob('Donor*_agg_results.csv')):
        donor = p.name.replace('_agg_results.csv','')
        df = pd.read_csv(p)
        if df.empty:
            continue
        if 'statistic' in df.columns and (df['statistic'] == 'mean').any():
            rec = df.loc[df['statistic'] == 'mean'].iloc[0].to_dict()
        else:
            rec = df.iloc[0].to_dict()
        rec['donor'] = donor
        rows.append(rec)
    out = pd.DataFrame(rows)
    if not out.empty:
        out.to_csv(OUT_DIR / 'donor_agg_metrics.csv', index=False)
    return out


def plot_agg(agg):
    metrics = [m for m in PLOT_METRICS if m in agg.columns]
    if not metrics:
        return
    n = len(metrics)
    ncols = 4
    nrows = math.ceil(n/ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.0*ncols, 3.2*nrows))
    axes = np.array(axes).reshape(-1)
    donors = agg['donor'].tolist()
    for ax, metric in zip(axes, metrics):
        vals = pd.to_numeric(agg[metric], errors='coerce').values
        color = '#2f6f73' if metric in HIGHER_BETTER else '#b45f06' if metric in LOWER_BETTER else '#5c677d'
        ax.bar(donors, vals, color=color, alpha=0.85)
        ax.set_title(metric)
        ax.tick_params(axis='x', rotation=35)
        ax.grid(axis='y', alpha=0.25)
        for i, v in enumerate(vals):
            if np.isfinite(v):
                ax.text(i, v, f'{v:.3g}', ha='center', va='bottom', fontsize=8)
    for ax in axes[len(metrics):]:
        ax.axis('off')
    fig.suptitle('Cell-eval aggregate metrics across held-out test donors', y=1.01, fontsize=14)
    fig.tight_layout()
    fig.savefig(OUT_DIR / 'cell_eval_donor_metric_grid.png', dpi=220, bbox_inches='tight')
    plt.close(fig)


def plot_perturbation_heatmap():
    rows=[]
    for p in sorted(EVAL_DIR.glob('Donor*_results.csv')):
        donor = p.name.replace('_results.csv','')
        df = pd.read_csv(p)
        df['donor'] = donor
        rows.append(df)
    if not rows:
        return None
    all_df = pd.concat(rows, ignore_index=True)
    all_df.to_csv(OUT_DIR / 'donor_perturbation_metrics_long.csv', index=False)
    if 'pearson_delta' not in all_df.columns:
        return all_df
    pert_col = 'cytokine' if 'cytokine' in all_df.columns else 'perturbation' if 'perturbation' in all_df.columns else all_df.columns[0]
    pivot = all_df.pivot_table(index=pert_col, columns='donor', values='pearson_delta', aggfunc='mean')
    # Show top variable cytokines for readability.
    p2 = pivot.copy()
    p2['range'] = p2.max(axis=1) - p2.min(axis=1)
    p2 = p2.sort_values('range', ascending=False).drop(columns='range').head(30)
    fig, ax = plt.subplots(figsize=(6.5, max(6, 0.22*len(p2))))
    im = ax.imshow(p2.values, aspect='auto', cmap='viridis')
    ax.set_xticks(range(len(p2.columns)), labels=p2.columns)
    ax.set_yticks(range(len(p2.index)), labels=p2.index, fontsize=8)
    ax.set_title('Top variable cytokines by pearson_delta across donors')
    fig.colorbar(im, ax=ax, label='pearson_delta')
    fig.tight_layout()
    fig.savefig(OUT_DIR / 'cell_eval_pearson_delta_heatmap_top30.png', dpi=220)
    plt.close(fig)
    return all_df


def dataframe_to_markdown(df):
    cols = list(df.columns)
    lines = ['| ' + ' | '.join(cols) + ' |', '| ' + ' | '.join(['---'] * len(cols)) + ' |']
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            if isinstance(v, float):
                vals.append(f'{v:.6g}')
            else:
                vals.append(str(v))
        lines.append('| ' + ' | '.join(vals) + ' |')
    return '\n'.join(lines)

def write_report(df, agg, pert):
    train = df[['step','train_loss']].dropna()
    val = df[['step','val_loss']].dropna() if 'val_loss' in df else pd.DataFrame()
    speed = df[['step','batches_per_second']].dropna() if 'batches_per_second' in df else pd.DataFrame()
    lines=[]
    lines.append('# Donor Context Zero-shot Sorted Consecutive Result Summary\n')
    lines.append(f'- Run directory: `{RUN_DIR}`')
    if len(train):
        lines.append(f'- Train steps logged: {int(train.step.min())} to {int(train.step.max())}; final train_loss={train.train_loss.iloc[-1]:.4f}; min train_loss={train.train_loss.min():.4f}.')
    if len(val):
        lines.append(f'- Val points: {len(val)}; final val_loss={val.val_loss.iloc[-1]:.4f}; min val_loss={val.val_loss.min():.4f}.')
    if len(speed):
        lines.append(f'- Median batches/sec={speed.batches_per_second.median():.2f}; latest batches/sec={speed.batches_per_second.iloc[-1]:.2f}.')
    lines.append('\n![training](training_loss_and_speed.png)\n')
    if not agg.empty:
        show_cols=['donor']+[c for c in PLOT_METRICS if c in agg.columns]
        lines.append('## Aggregate Cell-eval Metrics\n')
        lines.append(dataframe_to_markdown(agg[show_cols]))
        lines.append('\n![cell_eval](cell_eval_donor_metric_grid.png)\n')
    if pert is not None:
        lines.append('## Perturbation-level View\n')
        lines.append('![heatmap](cell_eval_pearson_delta_heatmap_top30.png)\n')
    report = OUT_DIR / 'donor_sorted_consecutive_summary.md'
    report.write_text('\n'.join(lines))


def main():
    df = load_metrics()
    plot_training(df)
    agg = load_agg()
    plot_agg(agg)
    pert = plot_perturbation_heatmap()
    write_report(df, agg, pert)
    print(f'Wrote plots/report to {OUT_DIR}')

if __name__ == '__main__':
    main()
