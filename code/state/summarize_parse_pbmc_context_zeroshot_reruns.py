#!/usr/bin/env python3
from __future__ import annotations

import json
import os
import re
from pathlib import Path

MPL_CACHE = Path('/data/zyfeng/State/tmp/matplotlib_cache')
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault('MPLCONFIGDIR', str(MPL_CACHE))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RESULT_ROOT = Path('/data/zyfeng/State/results/state')
OUT = Path('/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_reruns')
OUT.mkdir(parents=True, exist_ok=True)

TASK_PATTERNS = [
    'parse_pbmc_donor8_train1_val3_test_zeroshot/donor8_train1_val3_test_zeroshot/seed_42/*/*/eval_*.ckpt',
    'parse_pbmc_celltype13_train1_val4_test_zeroshot/celltype13_train1_val4_test_zeroshot/seed_42/*/*/eval_*.ckpt',
]
METRICS = ['overlap_at_N','precision_at_N','pearson_delta','mse','mae','discrimination_score_l1','de_nsig_counts_pred']


def infer_task(path: Path) -> str:
    s = str(path)
    if 'donor8_train1_val3_test_zeroshot' in s:
        return 'donor8_train1_val3_test_zeroshot'
    if 'celltype13_train1_val4_test_zeroshot' in s:
        return 'celltype13_train1_val4_test_zeroshot'
    return 'unknown'


def read_mean_rows(eval_dir: Path) -> list[dict]:
    rows = []
    for p in sorted(eval_dir.glob('*_agg_results.csv')):
        prefix = p.name.replace('_agg_results.csv', '')
        df = pd.read_csv(p)
        if 'statistic' not in df.columns:
            continue
        m = df[df['statistic'].astype(str).str.lower() == 'mean']
        if m.empty:
            continue
        row = m.iloc[0].to_dict()
        row.update({
            'task': infer_task(eval_dir),
            'context': prefix,
            'eval_dir': str(eval_dir),
            'checkpoint': eval_dir.name.replace('eval_', ''),
            'agg_path': str(p),
        })
        rows.append(row)
    return rows


def main() -> None:
    eval_dirs = []
    for pat in TASK_PATTERNS:
        eval_dirs.extend(RESULT_ROOT.glob(pat))
    eval_dirs = sorted(set(p for p in eval_dirs if p.is_dir()))

    status = []
    rows = []
    for d in eval_dirs:
        agg_files = list(d.glob('*_agg_results.csv'))
        status.append({'task': infer_task(d), 'eval_dir': str(d), 'n_agg_files': len(agg_files)})
        rows.extend(read_mean_rows(d))

    status_df = pd.DataFrame(status)
    agg_df = pd.DataFrame(rows)
    status_df.to_csv(OUT / 'input_status.csv', index=False)
    agg_df.to_csv(OUT / 'context_agg_mean_metrics.csv', index=False)

    if agg_df.empty:
        print(f'No completed eval outputs found yet. Wrote status to {OUT}')
        return

    metrics = [m for m in METRICS if m in agg_df.columns]
    summary = agg_df.groupby('task')[metrics].agg(['mean','std','min','max'])
    summary.columns = ['_'.join(x) for x in summary.columns]
    summary = summary.reset_index()
    summary.to_csv(OUT / 'task_metric_summary.csv', index=False)

    ncols = 3
    nrows = int(np.ceil(len(metrics) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.8*ncols, 3.8*nrows), squeeze=False)
    for ax, metric in zip(axes.ravel(), metrics):
        tasks = list(summary['task'])
        x = np.arange(len(tasks))
        means = [agg_df.loc[agg_df['task'] == t, metric].mean() for t in tasks]
        ax.bar(x, means, alpha=0.8)
        for i, t in enumerate(tasks):
            vals = agg_df.loc[agg_df['task'] == t, metric]
            ax.scatter(np.full(len(vals), i), vals, color='black', s=20, zorder=3, alpha=0.65)
        ax.set_title(metric)
        ax.set_xticks(x)
        ax.set_xticklabels(tasks, rotation=30, ha='right', fontsize=8)
        ax.grid(axis='y', alpha=0.25)
    for ax in axes.ravel()[len(metrics):]:
        ax.axis('off')
    fig.suptitle('Parse-PBMC context zero-shot reruns: minimal pseudobulk cell-eval')
    fig.tight_layout()
    fig.savefig(OUT / 'context_zeroshot_minimal_metric_grid.png', dpi=220, bbox_inches='tight')
    plt.close(fig)

    report = OUT / 'parse_pbmc_context_zeroshot_reruns_summary_zh.md'
    with report.open('w') as f:
        f.write('# Parse-PBMC context zero-shot rerun 汇总\n\n')
        f.write('本报告汇总 donor 8-train/1-val/3-test 和 celltype 13-train/1-val/4-test 两个 zero-shot rerun。\n\n')
        f.write('评估使用 `state tx predict --profile minimal --pseudobulk --skip-adatas`，因此结果是 pseudobulk minimal cell-eval，优先用于快速比较。\n\n')
        f.write('![metrics](context_zeroshot_minimal_metric_grid.png)\n\n')
        f.write('## 输出文件\n\n')
        f.write('- `input_status.csv`\n')
        f.write('- `context_agg_mean_metrics.csv`\n')
        f.write('- `task_metric_summary.csv`\n')

    print(f'Wrote summary to {OUT}')


if __name__ == '__main__':
    main()
