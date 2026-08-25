#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

STATE_ROOT = Path('/data/zyfeng/State')
OUT = STATE_ROOT / 'results/summary/parse_pbmc_context_zeroshot_protein_hvg2000_20260804_st_hvg_baselines'
OUT.mkdir(parents=True, exist_ok=True)

TASKS = {
    'donor': {
        'state_eval': STATE_ROOT / 'results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k/eval_best.ckpt',
        'baseline_root': STATE_ROOT / 'results/baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42',
    },
    'celltype': {
        'state_eval': STATE_ROOT / 'results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k/eval_best.ckpt',
        'baseline_root': STATE_ROOT / 'results/baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/celltype13_train1_val4_test_zeroshot/seed_42',
    },
}
METHOD_DIRS = {
    'state_st_hvg': None,
    'perturbation_mean': 'perturbation_mean',
    'context_mean': 'context_mean',
}
METRICS = ['overlap_at_N','precision_at_N','pearson_delta','mse','mae','discrimination_score_l1','de_nsig_counts_real','de_nsig_counts_pred','pr_auc','roc_auc']
PLOT_METRICS = ['overlap_at_N','precision_at_N','pearson_delta','mse','mae','discrimination_score_l1']


def collect_eval(eval_dir: Path, task: str, method: str):
    rows=[]
    if not eval_dir.exists():
        return rows
    for f in sorted(eval_dir.glob('*_results.csv')):
        if f.name.endswith('_agg_results.csv'):
            continue
        df=pd.read_csv(f)
        cols=[c for c in METRICS if c in df.columns]
        if not cols:
            continue
        row={'task':task,'method':method,'context':f.name[:-len('_results.csv')],'n_rows':len(df),'source_csv':str(f)}
        for c in cols:
            row[c]=float(pd.to_numeric(df[c], errors='coerce').mean())
        rows.append(row)
    return rows

rows=[]
for task, spec in TASKS.items():
    rows.extend(collect_eval(spec['state_eval'], task, 'state_st_hvg'))
    for method, sub in [('perturbation_mean','perturbation_mean'), ('context_mean','context_mean')]:
        rows.extend(collect_eval(spec['baseline_root']/sub, task, method))

if not rows:
    raise SystemExit('No eval result CSVs found. Run baselines first.')
ctx = pd.DataFrame(rows)
ctx.to_csv(OUT/'st_hvg_baseline_context_means.csv', index=False)
macro=[]
for (task,method), g in ctx.groupby(['task','method']):
    row={'task':task,'method':method,'n_contexts':g.context.nunique()}
    for m in METRICS:
        if m in g.columns:
            row[m]=float(g[m].mean())
    macro.append(row)
macro=pd.DataFrame(macro)
macro.to_csv(OUT/'st_hvg_baseline_macro_means.csv', index=False)

# Plot macro metrics per task.
for task, g in macro.groupby('task'):
    method_order=[m for m in ['state_st_hvg','perturbation_mean','context_mean'] if m in set(g.method)]
    gg=g.set_index('method').loc[method_order].reset_index()
    fig, axes = plt.subplots(2,3,figsize=(13,7),constrained_layout=True)
    colors={'state_st_hvg':'#2E7D32','perturbation_mean':'#7A5195','context_mean':'#EF9A3E'}
    for ax,m in zip(axes.ravel(), PLOT_METRICS):
        ax.bar(gg['method'], gg[m], color=[colors.get(x,'#777') for x in gg['method']])
        ax.set_title(m)
        ax.tick_params(axis='x', rotation=25)
        ax.grid(axis='y', alpha=.25)
    fig.suptitle(f'{task}: ST+HVG vs mean baselines')
    fig.savefig(OUT/f'{task}_st_hvg_vs_baselines_macro.png', dpi=180)
    plt.close(fig)

# Markdown report.
def fmt(v):
    if pd.isna(v): return ''
    if isinstance(v, (float, np.floating)): return f'{v:.4g}'
    return str(v)

def md_table(df, cols):
    lines=['| '+' | '.join(cols)+' |', '| '+' | '.join(['---']*len(cols))+' |']
    for _,r in df[cols].iterrows():
        lines.append('| '+' | '.join(fmt(r[c]) for c in cols)+' |')
    return '\n'.join(lines)

report=OUT/'st_hvg_vs_mean_baselines_summary_zh.md'
with report.open('w') as w:
    w.write('# Parse-PBMC 20260804 ST+HVG vs mean baselines\n\n')
    w.write('本报告读取已经完成的 `cell-eval` CSV；不会重新生成预测。\n\n')
    w.write('## Macro means\n\n')
    cols=['task','method','n_contexts'] + [m for m in PLOT_METRICS if m in macro.columns]
    w.write(md_table(macro[cols], cols)+'\n\n')
    for task in ['donor','celltype']:
        png=OUT/f'{task}_st_hvg_vs_baselines_macro.png'
        if png.exists():
            w.write(f'## {task}\n\n![{task}]({png.name})\n\n')
    w.write('## Context means\n\n')
    ccols=['task','method','context','n_rows'] + [m for m in PLOT_METRICS if m in ctx.columns]
    w.write(md_table(ctx[ccols], ccols)+'\n')

print(report)
