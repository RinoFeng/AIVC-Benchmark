#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

runs = [
    ('celltype few-shot pDC alpha=0.3', Path('/data/zyfeng/State/results/state/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/celltype_pdc_alpha03_hf_like/version_0/metrics.csv')),
    ('celltype zero-shot pDC', Path('/data/zyfeng/State/results/state/parse_pbmc/zeroshot/pDC/alpha_na/seed_42/celltype_pdc_zeroshot_hf_like/version_0/metrics.csv')),
    ('donor few-shot Donor1 alpha=0.3', Path('/data/zyfeng/State/results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/version_0/metrics.csv')),
    ('donor zero-shot Donor1', Path('/data/zyfeng/State/results/state/parse_pbmc_donorctx/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_hf_like/version_0/metrics.csv')),
]
outdir = Path('/data/zyfeng/State/results/summary/parse_pbmc_four_task_report')
outdir.mkdir(parents=True, exist_ok=True)
fig, axes = plt.subplots(2, 2, figsize=(13, 8), squeeze=False)
for ax, (name, path) in zip(axes.ravel(), runs):
    df = pd.read_csv(path)
    if 'train_loss' in df:
        tr = df[['step', 'train_loss']].dropna()
        ax.plot(tr['step'], tr['train_loss'], label='train_loss', lw=1.4, color='#1b4d89')
    if 'val_loss' in df:
        val = df[['step', 'val_loss']].dropna()
        ax.scatter(val['step'], val['val_loss'], label='val_loss', s=18, color='#d88730')
        ax.plot(val['step'], val['val_loss'], lw=1.0, color='#d88730', alpha=0.6)
    ax.set_title(name)
    ax.set_xlabel('step')
    ax.set_ylabel('loss')
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
fig.suptitle('Parse-PBMC four State runs: training and validation loss', fontsize=15, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(outdir / 'parse_pbmc_four_task_loss_grid.png', dpi=220)
plt.close(fig)
print(outdir / 'parse_pbmc_four_task_loss_grid.png')
