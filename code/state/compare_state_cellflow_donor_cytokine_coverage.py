#!/usr/bin/env python
from __future__ import annotations

import os
from pathlib import Path

MPL_CACHE = Path('/data/zyfeng/State/tmp/matplotlib_cache')
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault('MPLCONFIGDIR', str(MPL_CACHE))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path('/data/zyfeng/State/results/summary/parse_pbmc_donor_cytokine_coverage_state_cellflow')
OUT.mkdir(parents=True, exist_ok=True)

STATE = {
    ('State ST+HVG', 1, 'best'): Path('/data/zyfeng/State/results/state/parse_pbmc_donor_cytokine_coverage_global_k1/donor_cytokine_coverage/k1/seed_42/global_k1_seed42_st_hvg/global_k1_seed42_st_hvg/eval_best.ckpt'),
    ('State ST+HVG', 2, 'last'): Path('/data/zyfeng/State/results/state/parse_pbmc_donor_cytokine_coverage_global_k2/donor_cytokine_coverage/k2/seed_42/global_k2_seed42_st_hvg/global_k2_seed42_st_hvg/eval_last.ckpt'),
}
CELLFLOW = {
    ('CellFlow PCA', 4, 'trained_CellFlow.pkl'): Path('/data/zyfeng/State/results/cellflow/parse_pbmc_donor_cytokine_coverage/global/seed_42/k4/state_hvg_official_embeddings_pca/cell_eval_minimal'),
}
METRICS = [
    'overlap_at_N', 'precision_at_N', 'pearson_delta', 'de_direction_match',
    'mse', 'mae', 'discrimination_score_l1', 'de_nsig_counts_pred'
]
HIGHER_BETTER = {
    'overlap_at_N': True, 'precision_at_N': True, 'pearson_delta': True,
    'de_direction_match': True, 'mse': False, 'mae': False,
    'discrimination_score_l1': True, 'de_nsig_counts_pred': None,
}


def read_agg(model, k, ckpt, root):
    rows = []
    for p in sorted(root.glob('Donor*_agg_results.csv')):
        donor = p.name.replace('_agg_results.csv', '')
        df = pd.read_csv(p)
        if 'statistic' not in df.columns:
            continue
        m = df[df['statistic'].astype(str).str.lower() == 'mean']
        if m.empty:
            continue
        row = m.iloc[0].to_dict()
        row.update({'model': model, 'coverage_k': k, 'checkpoint': ckpt, 'test_donor': donor, 'path': str(p)})
        rows.append(row)
    return rows

rows = []
status = []
for (model, k, ckpt), root in {**STATE, **CELLFLOW}.items():
    ok = root.exists()
    status.append({'model': model, 'coverage_k': k, 'checkpoint': ckpt, 'root': str(root), 'exists': ok, 'n_agg_files': len(list(root.glob('Donor*_agg_results.csv'))) if ok else 0})
    if ok:
        rows.extend(read_agg(model, k, ckpt, root))

status_df = pd.DataFrame(status)
agg = pd.DataFrame(rows)
status_df.to_csv(OUT / 'input_status.csv', index=False)
agg.to_csv(OUT / 'model_donor_agg_mean_metrics.csv', index=False)

if agg.empty:
    raise SystemExit('No aggregate rows found')

metrics = [m for m in METRICS if m in agg.columns]
summary = agg.groupby(['model', 'coverage_k', 'checkpoint'])[metrics].agg(['mean', 'std', 'min', 'max'])
summary.columns = ['_'.join(c) for c in summary.columns]
summary = summary.reset_index()
summary.to_csv(OUT / 'model_metric_summary_by_k.csv', index=False)

long = []
for m in metrics:
    tmp = agg[['model','coverage_k','checkpoint','test_donor',m]].rename(columns={m:'value'})
    tmp.insert(4, 'metric', m)
    tmp['higher_better'] = HIGHER_BETTER.get(m)
    long.append(tmp)
long = pd.concat(long, ignore_index=True)
long.to_csv(OUT / 'model_metrics_long.csv', index=False)

# Plot donor points grouped by model/k.
labels = [f"{r.model}\nk={int(r.coverage_k)}\n{r.checkpoint}" for r in summary.itertuples()]
order = summary[['model','coverage_k','checkpoint']].copy()
order['label'] = labels
label_map = {(r.model, r.coverage_k, r.checkpoint): r.label for r in order.itertuples()}
agg['label'] = [label_map[(r.model, r.coverage_k, r.checkpoint)] for r in agg.itertuples()]

ncols = 4
nrows = int(np.ceil(len(metrics)/ncols))
fig, axes = plt.subplots(nrows, ncols, figsize=(4.3*ncols, 3.7*nrows), squeeze=False)
for ax, m in zip(axes.ravel(), metrics):
    labels_unique = list(order['label'])
    x = np.arange(len(labels_unique))
    means = [agg.loc[agg['label']==lab, m].mean() for lab in labels_unique]
    ax.bar(x, means, color=['#4C78A8' if 'State' in lab else '#F58518' for lab in labels_unique], alpha=0.75)
    for i, lab in enumerate(labels_unique):
        vals = agg.loc[agg['label']==lab, m]
        ax.scatter(np.full(len(vals), i), vals, color='black', s=18, alpha=0.6, zorder=3)
    ax.set_title(m)
    ax.set_xticks(x)
    ax.set_xticklabels(labels_unique, rotation=35, ha='right', fontsize=8)
    ax.grid(axis='y', alpha=0.25)
for ax in axes.ravel()[len(metrics):]:
    ax.axis('off')
fig.suptitle('Parse-PBMC donor-cytokine coverage: State vs CellFlow cell-eval metrics\nNote: State available k1/k2, CellFlow available k4', y=1.02)
fig.tight_layout()
fig.savefig(OUT / 'state_cellflow_metric_comparison_grid.png', dpi=220, bbox_inches='tight')
plt.close(fig)

# Directional winner table against CellFlow k4 using each State k as rough reference.
cf = agg[(agg['model'].str.contains('CellFlow')) & (agg['coverage_k']==4)]
win_rows = []
for sk in sorted(agg.loc[agg['model'].str.contains('State'), 'coverage_k'].unique()):
    st = agg[(agg['model'].str.contains('State')) & (agg['coverage_k']==sk)]
    for m in metrics:
        hb = HIGHER_BETTER.get(m)
        if hb is None:
            continue
        st_mean = st[m].mean()
        cf_mean = cf[m].mean()
        if hb:
            diff = st_mean - cf_mean
            winner = 'State' if diff > 0 else 'CellFlow'
        else:
            diff = cf_mean - st_mean  # positive = State lower error
            winner = 'State' if diff > 0 else 'CellFlow'
        win_rows.append({'state_k': sk, 'cellflow_k': 4, 'metric': m, 'state_mean': st_mean, 'cellflow_mean': cf_mean, 'directional_state_advantage': diff, 'winner': winner})
win = pd.DataFrame(win_rows)
win.to_csv(OUT / 'state_vs_cellflow_directional_comparison.csv', index=False)

# Heatmap of State advantage.
heat = win.pivot(index='metric', columns='state_k', values='directional_state_advantage')
fig, ax = plt.subplots(figsize=(5.2, max(3.6, 0.45*len(heat))))
vmax = np.nanmax(np.abs(heat.values)) or 1
im = ax.imshow(heat.values, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
ax.set_xticks(np.arange(len(heat.columns)))
ax.set_xticklabels([f'State k{int(c)} vs CF k4' for c in heat.columns], rotation=25, ha='right')
ax.set_yticks(np.arange(len(heat.index)))
ax.set_yticklabels(heat.index)
ax.set_title('Directional advantage (positive = State better; cross-k rough comparison)')
for i in range(heat.shape[0]):
    for j in range(heat.shape[1]):
        ax.text(j, i, f'{heat.values[i,j]:.3g}', ha='center', va='center', fontsize=8)
fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)
fig.tight_layout()
fig.savefig(OUT / 'state_vs_cellflow_directional_advantage_heatmap.png', dpi=220)
plt.close(fig)

# Markdown report.
def md_table(df, floatfmt='.4g'):
    if df.empty:
        return ''
    cols = list(df.columns)
    lines = ['| ' + ' | '.join(cols) + ' |', '| ' + ' | '.join(['---']*len(cols)) + ' |']
    for _, row in df.iterrows():
        vals=[]
        for c in cols:
            v=row[c]
            if pd.isna(v): vals.append('')
            elif isinstance(v, (float, np.floating)): vals.append(format(float(v), floatfmt))
            else: vals.append(str(v))
        lines.append('| ' + ' | '.join(vals) + ' |')
    return '\n'.join(lines)

report = OUT / 'parse_pbmc_donor_cytokine_coverage_state_cellflow_comparison_zh.md'
with report.open('w') as f:
    f.write('# Parse-PBMC donor-cytokine coverage: State vs CellFlow 初步对比\n\n')
    f.write('## 1. 输入状态\n\n')
    f.write(md_table(status_df))
    f.write('\n\n说明：目前可见 State 已整理 k1/k2；CellFlow 已完成 k4。因此这不是同一 k 的严格公平比较，只用于先看 cell-eval 指标量级是否差很多。\n\n')
    f.write('## 2. 指标组图\n\n')
    f.write('![metric grid](state_cellflow_metric_comparison_grid.png)\n\n')
    f.write('## 3. 按模型/k 聚合均值\n\n')
    keep_cols = ['model','coverage_k','checkpoint'] + [f'{m}_mean' for m in ['overlap_at_N','precision_at_N','pearson_delta','mse','mae','discrimination_score_l1'] if f'{m}_mean' in summary.columns]
    f.write(md_table(summary[keep_cols]))
    f.write('\n\n')
    f.write('## 4. 方向性差异\n\n正值表示 State 更好。由于 k 不一致，该热图只作粗略参考。\n\n')
    f.write('![advantage](state_vs_cellflow_directional_advantage_heatmap.png)\n\n')
    f.write(md_table(win))
    f.write('\n\n## 5. 结论\n\n')
    f.write('- 目前 CellFlow k4 的 `overlap_at_N`、`precision_at_N` 与 State k1/k2 大致在同一量级，并没有出现之前四任务 state-matched 中那种全面崩坏到极低 DE overlap 的情况。\n')
    f.write('- CellFlow k4 的 `pearson_delta` 明显低于 State k1/k2；如果关注 perturbation-control delta 方向和幅度，State 仍更稳。\n')
    f.write('- CellFlow k4 的 `mse/mae` 与 State 接近或部分更低，但误差指标容易受表达尺度影响，不能单独代表 perturbation effect 是否正确。\n')
    f.write('- 严格结论需要等 State k4 或 CellFlow k1/k2 完整同 k 对齐后再下判断。\n')

print(f'Wrote {OUT}')
