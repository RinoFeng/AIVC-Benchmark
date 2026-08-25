#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

os.environ.setdefault('TMPDIR', '/data/zyfeng/State/tmp')
os.environ.setdefault('MPLCONFIGDIR', '/data/zyfeng/State/tmp/matplotlib_cache')
for p in (os.environ['TMPDIR'], os.environ['MPLCONFIGDIR']):
    os.makedirs(p, exist_ok=True)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--metrics-csv', required=True)
    ap.add_argument('--output-dir', required=True)
    ap.add_argument('--title', default='State training metrics')
    args = ap.parse_args()
    metrics = Path(args.metrics_csv)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(metrics)
    step_col = 'step' if 'step' in df.columns else None
    if step_col is None:
        raise ValueError('metrics.csv has no step column')
    x = df[step_col]

    fig, ax = plt.subplots(figsize=(9, 5))
    plotted = []
    for col in ['train_loss', 'val_loss']:
        if col in df.columns:
            s = df[col]
            m = s.notna() & x.notna()
            if m.any():
                ax.plot(x[m], s[m], marker='o' if col == 'val_loss' else None, ms=4, lw=1.2, label=col)
                plotted.append(col)
    ax.set_title(args.title)
    ax.set_xlabel('step')
    ax.set_ylabel('loss')
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / 'loss_train_val.png', dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5))
    for col in ['decoder_loss', 'val/decoder_loss']:
        if col in df.columns:
            s = df[col]
            m = s.notna() & x.notna()
            if m.any():
                ax.plot(x[m], s[m], marker='o' if col.startswith('val') else None, ms=4, lw=1.2, label=col)
    ax.set_title(args.title + ' decoder loss')
    ax.set_xlabel('step')
    ax.set_ylabel('decoder loss')
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / 'decoder_loss_train_val.png', dpi=180)
    plt.close(fig)

    summary = {'metrics_csv': str(metrics), 'n_rows': int(len(df)), 'columns': list(df.columns)}
    for col in ['step', 'train_loss', 'val_loss', 'decoder_loss', 'val/decoder_loss']:
        if col in df.columns:
            s = df[col].dropna()
            if len(s):
                summary[col] = {
                    'n': int(len(s)),
                    'first': float(s.iloc[0]),
                    'last': float(s.iloc[-1]),
                    'min': float(s.min()),
                    'max': float(s.max()),
                }
    with open(out / 'training_metric_summary.json', 'w') as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))
    print(out / 'loss_train_val.png')
    print(out / 'decoder_loss_train_val.png')


if __name__ == '__main__':
    main()
