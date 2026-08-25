#!/usr/bin/env python3
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/data/zyfeng/State/tmp/matplotlib_cache")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path('/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723')
OUT.mkdir(parents=True, exist_ok=True)

SELECTED_METRICS = [
    'overlap_at_N',
    'precision_at_N',
    'pearson_delta',
    'mse',
    'mae',
    'discrimination_score_l1',
]
HIGHER_IS_BETTER = {
    'overlap_at_N': True,
    'precision_at_N': True,
    'pearson_delta': True,
    'mse': False,
    'mae': False,
    'discrimination_score_l1': True,
}
METRIC_LABELS = {
    'overlap_at_N': 'Overlap@N',
    'precision_at_N': 'Precision@N',
    'pearson_delta': 'Pearson delta',
    'mse': 'MSE',
    'mae': 'MAE',
    'discrimination_score_l1': 'Discrimination L1',
}
METHOD_LABELS = {
    'state_st_hvg': 'State ST+HVG',
    'state_st_se': 'State ST+SE',
    'cellflow': 'CellFlow',
    'perturbation_mean': 'Perturbation mean',
    'context_mean': 'Context mean',
}
METHOD_ORDER = ['state_st_hvg', 'state_st_se', 'cellflow', 'perturbation_mean', 'context_mean']
TASK_LABELS = {
    'celltype_fewshot_pDC_alpha0.3': 'celltype few-shot pDC',
    'celltype_zeroshot_pDC': 'celltype zero-shot pDC',
    'donor_fewshot_Donor1_alpha0.3': 'donor few-shot Donor1',
    'donor_zeroshot_Donor1': 'donor zero-shot Donor1',
}
TASK_ORDER = list(TASK_LABELS)

AGG = [
    # State ST+HVG
    ('celltype_fewshot_pDC_alpha0.3', 'celltype', 'few-shot', 'pDC', '0.3', 'state_st_hvg', '/data/zyfeng/State/results/state/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/celltype_pdc_alpha03_hf_like/eval_best.ckpt/pDC_agg_results.csv'),
    ('celltype_zeroshot_pDC', 'celltype', 'zero-shot', 'pDC', 'NA', 'state_st_hvg', '/data/zyfeng/State/results/state/parse_pbmc/zeroshot/pDC/alpha_na/seed_42/celltype_pdc_zeroshot_hf_like/eval_best.ckpt/pDC_agg_results.csv'),
    ('donor_fewshot_Donor1_alpha0.3', 'donor', 'few-shot', 'Donor1', '0.3', 'state_st_hvg', '/data/zyfeng/State/results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/eval_best.ckpt/Donor1_agg_results.csv'),
    ('donor_zeroshot_Donor1', 'donor', 'zero-shot', 'Donor1', 'NA', 'state_st_hvg', '/data/zyfeng/State/results/state/parse_pbmc_donorctx/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_hf_like/eval_best.ckpt/Donor1_agg_results.csv'),
    # State ST+SE available for donor zero-shot
    ('donor_zeroshot_Donor1', 'donor', 'zero-shot', 'Donor1', 'NA', 'state_st_se', '/data/zyfeng/State/results/state/parse_pbmc_donorctx_st_se/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_st_se_protein_safe80k_sorted_consecutive/eval_best.ckpt/Donor1_agg_results.csv'),
    # CellFlow moved to /data_fast
    ('celltype_fewshot_pDC_alpha0.3', 'celltype', 'few-shot', 'pDC', '0.3', 'cellflow', '/data_fast/zyfeng/results/cellflow/Parse_PBMC/celltype_context/fewshot/pDC/alpha_0.3/seed_42/state_matched_stabilized/cell_eval_minimal/pDC_agg_results.csv'),
    ('celltype_zeroshot_pDC', 'celltype', 'zero-shot', 'pDC', 'NA', 'cellflow', '/data_fast/zyfeng/results/cellflow/Parse_PBMC/celltype_context/zeroshot/pDC/alpha_na/seed_42/state_matched_stabilized/cell_eval_minimal/pDC_agg_results.csv'),
    ('donor_fewshot_Donor1_alpha0.3', 'donor', 'few-shot', 'Donor1', '0.3', 'cellflow', '/data_fast/zyfeng/results/cellflow/Parse_PBMC/donor_context/fewshot/Donor1/alpha_0.3/seed_42/state_matched_stabilized/cell_eval_minimal/Donor1_agg_results.csv'),
    ('donor_zeroshot_Donor1', 'donor', 'zero-shot', 'Donor1', 'NA', 'cellflow', '/data_fast/zyfeng/results/cellflow/Parse_PBMC/donor_context/zeroshot/Donor1/alpha_na/seed_42/state_matched_stabilized/cell_eval_minimal/Donor1_agg_results.csv'),
    # Baselines
    ('celltype_fewshot_pDC_alpha0.3', 'celltype', 'few-shot', 'pDC', '0.3', 'context_mean', '/data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/context_mean/pDC_agg_results.csv'),
    ('celltype_fewshot_pDC_alpha0.3', 'celltype', 'few-shot', 'pDC', '0.3', 'perturbation_mean', '/data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/perturbation_mean/pDC_agg_results.csv'),
    ('celltype_zeroshot_pDC', 'celltype', 'zero-shot', 'pDC', 'NA', 'context_mean', '/data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/zeroshot/pDC/seed_42/context_mean/pDC_agg_results.csv'),
    ('celltype_zeroshot_pDC', 'celltype', 'zero-shot', 'pDC', 'NA', 'perturbation_mean', '/data/zyfeng/State/results/baselines/parse_pbmc/celltype_context/zeroshot/pDC/seed_42/perturbation_mean/pDC_agg_results.csv'),
    ('donor_fewshot_Donor1_alpha0.3', 'donor', 'few-shot', 'Donor1', '0.3', 'context_mean', '/data/zyfeng/State/results/baselines/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/context_mean/Donor1_agg_results.csv'),
    ('donor_fewshot_Donor1_alpha0.3', 'donor', 'few-shot', 'Donor1', '0.3', 'perturbation_mean', '/data/zyfeng/State/results/baselines/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/perturbation_mean/Donor1_agg_results.csv'),
    ('donor_zeroshot_Donor1', 'donor', 'zero-shot', 'Donor1', 'NA', 'context_mean', '/data/zyfeng/State/results/baselines/parse_pbmc/donor_context/zeroshot/Donor1/seed_42/context_mean/Donor1_agg_results.csv'),
    ('donor_zeroshot_Donor1', 'donor', 'zero-shot', 'Donor1', 'NA', 'perturbation_mean', '/data/zyfeng/State/results/baselines/parse_pbmc/donor_context/zeroshot/Donor1/seed_42/perturbation_mean/Donor1_agg_results.csv'),
]

TRAIN_METRICS = {
    'celltype few-shot ST+HVG': '/data/zyfeng/State/results/state/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/celltype_pdc_alpha03_hf_like/version_0/metrics.csv',
    'celltype zero-shot ST+HVG': '/data/zyfeng/State/results/state/parse_pbmc/zeroshot/pDC/alpha_na/seed_42/celltype_pdc_zeroshot_hf_like/version_0/metrics.csv',
    'donor few-shot ST+HVG': '/data/zyfeng/State/results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/version_0/metrics.csv',
    'donor zero-shot ST+HVG': '/data/zyfeng/State/results/state/parse_pbmc_donorctx/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_hf_like/version_0/metrics.csv',
    'donor zero-shot ST+SE': '/data/zyfeng/State/results/state/parse_pbmc_donorctx_st_se/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_st_se_protein_safe80k_sorted_consecutive/version_0/metrics.csv',
}
CELLFLOW_LOGS = {
    'celltype few-shot CellFlow': '/data_fast/zyfeng/results/cellflow/Parse_PBMC/celltype_context/fewshot/pDC/alpha_0.3/seed_42/state_matched_stabilized/training_logs.json',
    'celltype zero-shot CellFlow': '/data_fast/zyfeng/results/cellflow/Parse_PBMC/celltype_context/zeroshot/pDC/alpha_na/seed_42/state_matched_stabilized/training_logs.json',
    'donor few-shot CellFlow': '/data_fast/zyfeng/results/cellflow/Parse_PBMC/donor_context/fewshot/Donor1/alpha_0.3/seed_42/state_matched_stabilized/training_logs.json',
    'donor zero-shot CellFlow': '/data_fast/zyfeng/results/cellflow/Parse_PBMC/donor_context/zeroshot/Donor1/alpha_na/seed_42/state_matched_stabilized/training_logs.json',
}

def read_agg(path: str) -> dict:
    p = Path(path)
    if not p.exists():
        return {'status': 'missing', 'path': path}
    df = pd.read_csv(p)
    if 'statistic' not in df.columns:
        return {'status': 'bad_format', 'path': path}
    row = df.loc[df['statistic'].astype(str) == 'mean']
    if row.empty:
        return {'status': 'no_mean', 'path': path}
    row = row.iloc[0]
    return {'status': 'ok', 'path': path, **{m: pd.to_numeric(row.get(m, np.nan), errors='coerce') for m in SELECTED_METRICS}}

records = []
status = []
for task_id, ctx_type, protocol, context, alpha, method, path in AGG:
    data = read_agg(path)
    status.append({
        'task_id': task_id, 'context_type': ctx_type, 'protocol': protocol, 'context': context,
        'alpha': alpha, 'method': method, 'method_label': METHOD_LABELS[method],
        'path': path, 'status': data['status'],
    })
    if data['status'] != 'ok':
        continue
    for metric in SELECTED_METRICS:
        records.append({
            'task_id': task_id,
            'task_label': TASK_LABELS[task_id],
            'context_type': ctx_type,
            'protocol': protocol,
            'context': context,
            'alpha': alpha,
            'method': method,
            'method_label': METHOD_LABELS[method],
            'metric': metric,
            'metric_label': METRIC_LABELS[metric],
            'value': data[metric],
            'source_path': path,
        })

long = pd.DataFrame.from_records(records)
status_df = pd.DataFrame(status)
long.to_csv(OUT / 'integrated_metrics_long.csv', index=False)
status_df.to_csv(OUT / 'input_status.csv', index=False)
wide = long.pivot_table(index=['task_id','task_label','method','method_label'], columns='metric', values='value', aggfunc='first').reset_index()
wide.to_csv(OUT / 'integrated_metrics_wide.csv', index=False)

# Plot selected metrics for each task.
colors = {
    'state_st_hvg': '#263238',
    'state_st_se': '#0b7285',
    'cellflow': '#d9480f',
    'perturbation_mean': '#5f3dc4',
    'context_mean': '#2b8a3e',
}
fig, axes = plt.subplots(len(TASK_ORDER), len(SELECTED_METRICS), figsize=(22, 12), sharex=False)
for i, task in enumerate(TASK_ORDER):
    for j, metric in enumerate(SELECTED_METRICS):
        ax = axes[i, j]
        sub = long[(long.task_id == task) & (long.metric == metric)].copy()
        sub['order'] = sub.method.map({m:i for i,m in enumerate(METHOD_ORDER)})
        sub = sub.sort_values('order')
        ax.bar(range(len(sub)), sub.value, color=[colors[m] for m in sub.method], width=0.75)
        ax.set_xticks(range(len(sub)))
        ax.set_xticklabels([METHOD_LABELS[m].replace(' ', '\n') for m in sub.method], rotation=0, fontsize=7)
        if i == 0:
            ax.set_title(METRIC_LABELS[metric], fontsize=10)
        if j == 0:
            ax.set_ylabel(TASK_LABELS[task], fontsize=9)
        ax.grid(axis='y', alpha=0.25)
fig.suptitle('Parse-PBMC: State ST+HVG / ST+SE / CellFlow / Baselines', fontsize=16)
fig.tight_layout(rect=[0, 0, 1, 0.97])
fig.savefig(OUT / 'integrated_selected_metric_grid.png', dpi=200)
plt.close(fig)

# ST+HVG vs ST+SE donor zero-shot focused plot.
focus = long[(long.task_id == 'donor_zeroshot_Donor1') & (long.method.isin(['state_st_hvg','state_st_se','cellflow','perturbation_mean','context_mean']))].copy()
fig, axes = plt.subplots(2, 3, figsize=(15, 8))
for ax, metric in zip(axes.ravel(), SELECTED_METRICS):
    sub = focus[focus.metric == metric].copy()
    sub['order'] = sub.method.map({m:i for i,m in enumerate(METHOD_ORDER)})
    sub = sub.sort_values('order')
    ax.bar(range(len(sub)), sub.value, color=[colors[m] for m in sub.method])
    ax.set_title(METRIC_LABELS[metric])
    ax.set_xticks(range(len(sub)))
    ax.set_xticklabels([METHOD_LABELS[m].replace(' ', '\n') for m in sub.method], fontsize=8)
    ax.grid(axis='y', alpha=0.25)
fig.suptitle('Donor1 zero-shot: ST+HVG vs ST+SE vs CellFlow vs baselines', fontsize=14)
fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(OUT / 'donor_zeroshot_st_hvg_st_se_comparison.png', dpi=200)
plt.close(fig)

# Directional advantage heatmap: model minus comparator, adjusted so positive means model better.
comparisons = []
for task in TASK_ORDER:
    for model in ['state_st_hvg','state_st_se']:
        if not ((long.task_id == task) & (long.method == model)).any():
            continue
        for comp in ['cellflow','perturbation_mean','context_mean']:
            if not ((long.task_id == task) & (long.method == comp)).any():
                continue
            for metric in SELECTED_METRICS:
                mv = long[(long.task_id == task) & (long.method == model) & (long.metric == metric)]['value']
                cv = long[(long.task_id == task) & (long.method == comp) & (long.metric == metric)]['value']
                if mv.empty or cv.empty or pd.isna(mv.iloc[0]) or pd.isna(cv.iloc[0]):
                    val = np.nan
                else:
                    raw = float(mv.iloc[0] - cv.iloc[0])
                    val = raw if HIGHER_IS_BETTER[metric] else -raw
                comparisons.append({'task_id': task, 'task_label': TASK_LABELS[task], 'model': model, 'comparator': comp, 'metric': metric, 'directional_delta': val})
comp_df = pd.DataFrame(comparisons)
comp_df.to_csv(OUT / 'directional_deltas.csv', index=False)

for model in ['state_st_hvg','state_st_se']:
    sub = comp_df[comp_df.model == model].copy()
    if sub.empty:
        continue
    sub['row'] = sub.task_label + ' vs ' + sub.comparator.map(METHOD_LABELS)
    heat = sub.pivot_table(index='row', columns='metric', values='directional_delta', aggfunc='first')[SELECTED_METRICS]
    fig, ax = plt.subplots(figsize=(11, max(3, 0.45 * len(heat) + 1.5)))
    arr = heat.to_numpy(dtype=float)
    vmax = np.nanmax(np.abs(arr)) if np.isfinite(arr).any() else 1
    im = ax.imshow(arr, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
    ax.set_xticks(range(len(SELECTED_METRICS)))
    ax.set_xticklabels([METRIC_LABELS[m] for m in SELECTED_METRICS], rotation=35, ha='right')
    ax.set_yticks(range(len(heat.index)))
    ax.set_yticklabels(heat.index, fontsize=8)
    for y in range(arr.shape[0]):
        for x in range(arr.shape[1]):
            if np.isfinite(arr[y,x]):
                ax.text(x, y, f'{arr[y,x]:.3g}', ha='center', va='center', fontsize=7)
    ax.set_title(f'{METHOD_LABELS[model]} directional advantage (positive = model better)')
    fig.colorbar(im, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(OUT / f'{model}_directional_advantage_heatmap.png', dpi=200)
    plt.close(fig)

# Training loss plots for State models.
def plot_state_training():
    fig, axes = plt.subplots(2, 3, figsize=(18, 9))
    axes_flat = axes.ravel()
    for ax, (label, path) in zip(axes_flat, TRAIN_METRICS.items()):
        p = Path(path)
        if not p.exists():
            ax.set_title(label + ' (missing)')
            ax.axis('off')
            continue
        df = pd.read_csv(p)
        if 'step' in df.columns and 'train_loss' in df.columns:
            d = df[['step','train_loss']].dropna()
            ax.plot(d['step'], d['train_loss'], lw=0.8, color='black', label='train_loss')
        if 'step' in df.columns and 'val_loss' in df.columns:
            d = df[['step','val_loss']].dropna()
            if not d.empty:
                ax.plot(d['step'], d['val_loss'], lw=1.2, color='#d9480f', label='val_loss')
        ax.set_title(label, fontsize=10)
        ax.set_xlabel('step')
        ax.set_ylabel('loss')
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)
    for ax in axes_flat[len(TRAIN_METRICS):]:
        ax.axis('off')
    fig.suptitle('State training curves including ST+SE donor zero-shot', fontsize=14)
    fig.tight_layout(rect=[0,0,1,0.95])
    fig.savefig(OUT / 'state_training_loss_with_st_se.png', dpi=200)
    plt.close(fig)
plot_state_training()

# CellFlow training loss summary.
fig, axes = plt.subplots(2, 2, figsize=(14, 8))
for ax, (label, path) in zip(axes.ravel(), CELLFLOW_LOGS.items()):
    p = Path(path)
    if not p.exists():
        ax.set_title(label + ' (missing)')
        ax.axis('off')
        continue
    with p.open() as f:
        logs = json.load(f)
    loss = np.asarray(logs.get('loss', []), dtype=float)
    if loss.size:
        ax.plot(np.arange(1, loss.size+1), loss, lw=0.7, color='#d9480f', alpha=0.75, label='raw')
        if loss.size >= 200:
            roll = pd.Series(loss).rolling(200, min_periods=1).median().to_numpy()
            ax.plot(np.arange(1, loss.size+1), roll, lw=1.5, color='black', label='rolling median 200')
    ax.set_title(label, fontsize=10)
    ax.set_xlabel('iteration')
    ax.set_ylabel('loss')
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
fig.suptitle('CellFlow state-matched training loss', fontsize=14)
fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(OUT / 'cellflow_state_matched_training_loss.png', dpi=200)
plt.close(fig)

# Perturbation difficulty compact figure: real DE counts vs selected metrics for four tasks.
diff_path = Path('/data/zyfeng/State/results/summary/parse_pbmc_perturbation_difficulty/perturbation_difficulty_all_tasks.csv')
if diff_path.exists():
    diff = pd.read_csv(diff_path)
    fig, axes = plt.subplots(2, 2, figsize=(13, 10))
    for ax, task in zip(axes.ravel(), TASK_ORDER):
        sub = diff[diff['task'] == task].copy()
        if sub.empty:
            ax.axis('off')
            continue
        x = np.log10(sub['de_nsig_counts_real'].fillna(0) + 1)
        y = sub['state_precision_at_N']
        size = np.clip(np.log10(sub['n_cells'].fillna(1)) * 16, 15, 70)
        sca = ax.scatter(x, y, s=size, alpha=0.65, c=sub['state_overlap_at_N'], cmap='viridis')
        rho = x.corr(y, method='spearman')
        ax.set_title(f"{TASK_LABELS[task]}\nSpearman(log DE, precision)={rho:.2f}", fontsize=10)
        ax.set_xlabel('log10(real DE genes + 1)')
        ax.set_ylabel('State Precision@N')
        ax.grid(alpha=0.25)
    fig.colorbar(sca, ax=axes.ravel().tolist(), shrink=0.8, label='State Overlap@N')
    fig.suptitle('Perturbation difficulty: real DE strength vs State prediction quality', fontsize=14)
    fig.savefig(OUT / 'perturbation_de_strength_vs_state_precision.png', dpi=200, bbox_inches='tight')
    plt.close(fig)

# Build markdown tables.
def fmt(x):
    if pd.isna(x):
        return 'NA'
    if abs(x) >= 100:
        return f'{x:.1f}'
    if abs(x) >= 1:
        return f'{x:.3f}'
    return f'{x:.4f}'

def table_for_methods(methods: list[str], tasks: list[str] = TASK_ORDER) -> str:
    rows = []
    header = ['任务','方法', *[METRIC_LABELS[m] for m in SELECTED_METRICS]]
    rows.append('| ' + ' | '.join(header) + ' |')
    rows.append('| ' + ' | '.join(['---'] * len(header)) + ' |')
    for task in tasks:
        for method in methods:
            vals = []
            for metric in SELECTED_METRICS:
                s = long[(long.task_id == task) & (long.method == method) & (long.metric == metric)]['value']
                vals.append(fmt(s.iloc[0]) if not s.empty else 'NA')
            if all(v == 'NA' for v in vals):
                continue
            rows.append('| ' + ' | '.join([TASK_LABELS[task], METHOD_LABELS[method], *vals]) + ' |')
    return '\n'.join(rows)

# Training status table from metrics.
train_rows = []
for label, path in TRAIN_METRICS.items():
    p = Path(path)
    if not p.exists():
        train_rows.append((label, 'missing', 'NA', 'NA', 'NA'))
        continue
    df = pd.read_csv(p)
    step = pd.to_numeric(df.get('step'), errors='coerce').dropna()
    last_step = int(step.max()) if not step.empty else None
    tl = pd.to_numeric(df.get('train_loss'), errors='coerce').dropna()
    vl = pd.to_numeric(df.get('val_loss'), errors='coerce').dropna()
    train_rows.append((label, 'ok', str(last_step), fmt(tl.iloc[-1]) if not tl.empty else 'NA', fmt(vl.iloc[-1]) if not vl.empty else 'NA'))

train_table = ['| 任务 | 状态 | last step | last train loss | last val loss |','|---|---|---:|---:|---:|']
for r in train_rows:
    train_table.append('| ' + ' | '.join(r) + ' |')

report = f'''# Parse-PBMC State / CellFlow / Baseline 综合报告（更新版）

## 1. 报告目的

本报告在原四任务 State benchmark 报告基础上，加入两个新内容：

- 已完成的 `donor zero-shot Donor1` 的 State ST+SE 结果：`donor1_zeroshot_st_se_protein_safe80k_sorted_consecutive`。
- 已迁移到 `/data_fast/zyfeng/results/cellflow/` 的 CellFlow state-matched 结果。

报告仍围绕 Parse-PBMC 的四个核心任务展开：

| 任务 | context 轴 | protocol | held-out context |
|---|---|---|---|
| celltype few-shot | `cell_type` | few-shot | `pDC` |
| celltype zero-shot | `cell_type` | zero-shot | `pDC` |
| donor few-shot | `donor` | few-shot | `Donor1` |
| donor zero-shot | `donor` | zero-shot | `Donor1` |

## 2. 数据与处理版本

### 2.1 State ST+HVG

State ST+HVG 使用 Parse-PBMC 预处理后的 2000 HVG 表达空间：

```text
/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad
```

该文件目前是 HVG-only 版本，保留 2000 HVGs 和完整 obs 字段，用于减少磁盘和 I/O 压力。

### 2.2 State ST+SE

ST+SE 使用 SE-600M 生成的 cell embedding，并将 gene space 过滤到 SE protein-coding gene vocabulary 后训练：

```text
/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad
```

本次已完成结果：

```text
/data/zyfeng/State/results/state/parse_pbmc_donorctx_st_se/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_st_se_protein_safe80k_sorted_consecutive
```

### 2.3 CellFlow state-matched

CellFlow 旧结果已迁移到：

```text
/data_fast/zyfeng/results/cellflow/Parse_PBMC
```

这里使用的是此前的 state-matched stabilized 流程，评估文件来自 `cell_eval_minimal`。该 CellFlow 流程与 State 使用相同 split，但模型实现使用 CellFlow 的低维/PCA 表示和 covariate embedding 体系。

## 3. 训练状态

![State training curves](state_training_loss_with_st_se.png)

{chr(10).join(train_table)}

主要观察：

- ST+HVG 的两个 zero-shot 任务完整跑到 80k steps；两个 few-shot 任务中途停止后使用已有 `best.ckpt` 完成预测。
- ST+SE donor zero-shot 目前已生成 `best.ckpt` 和 `last.ckpt`，并已基于 `best.ckpt` 完成 predict + cell-eval。
- ST+SE 的输出 gene space 更大，训练与预测的 I/O 和内存压力明显高于 ST+HVG。

## 4. 综合指标对比

完整组图如下：

![integrated metrics](integrated_selected_metric_grid.png)

### 4.1 六个共同指标表

{table_for_methods(['state_st_hvg','state_st_se','cellflow','perturbation_mean','context_mean'])}

### 4.2 donor zero-shot 中 ST+HVG 与 ST+SE 对比

![donor zeroshot ST comparison](donor_zeroshot_st_hvg_st_se_comparison.png)

在 `donor zero-shot Donor1` 上：

- ST+SE 的 `overlap_at_N` 和 `precision_at_N` 高于 ST+HVG。
- ST+SE 的 `pearson_delta` 也高于 ST+HVG。
- ST+SE 的 `mse/mae` 与 ST+HVG 接近，但需要注意 ST+SE 评估 gene space 更大，不能简单视为完全同一输入空间。
- 这更像是 State 的另一个模型变体：`Foundation encoder + perturbation predictor`，而不是 ST+HVG 的等价替换。

## 5. State 相对 CellFlow 与 baseline 的方向性优势

正值表示 State 更好。对 `mse/mae` 已取反处理，因此正值同样表示误差更低。

### 5.1 ST+HVG

![ST HVG directional advantage](state_st_hvg_directional_advantage_heatmap.png)

### 5.2 ST+SE

![ST SE directional advantage](state_st_se_directional_advantage_heatmap.png)

主要结论：

- ST+HVG 在四个任务上相对 CellFlow state-matched 结果整体占优，尤其是 donor-context 任务。
- ST+HVG 对 `perturbation_mean` baseline 通常也有优势，说明模型不只是复用 perturbation 全局平均效应。
- `context_mean` 在 `mse/mae` 上有时非常强，这是因为平均表达误差容易被保守预测拉低；但它在 DE overlap/precision 上基本没有解释力。
- ST+SE 当前只完成 donor zero-shot，因此只能在该任务中比较；从 DE-based 指标看它明显值得继续扩展到 few-shot 和 celltype 任务。

## 6. CellFlow 训练现象

![CellFlow training loss](cellflow_state_matched_training_loss.png)

CellFlow 训练 loss 会下降，但波动明显。结合之前的诊断，主要风险点仍是：

- state-matched 流程不是 CellFlow 官方 Parse-PBMC 的完全复现。
- 旧 CellFlow 结果使用 PCA 反投影，gene-level DE 指标可能受到 reconstruction 和 scale 问题影响。
- 早期结果中 `de_nsig_counts_pred` 接近评估基因总数，提示预测表达分布可能有整体偏移。

因此 CellFlow 当前结果可以作为 state-matched 工程基线，但不能直接等同于 CellFlow 论文最佳复现。

## 7. Perturbation 难度对结果的影响

综合图：

![perturbation DE vs precision](perturbation_de_strength_vs_state_precision.png)

已有详细报告：

```text
/data/zyfeng/State/results/summary/parse_pbmc_perturbation_difficulty/perturbation_difficulty_report_zh.md
```

关键结论：

- 真实 DE 强度是影响 State DE-based 指标的主要因素。
- `de_nsig_counts_real` 与 `precision_at_N` / `overlap_at_N` 呈强正相关，尤其在 donor zero-shot 中最明显。
- 细胞数也有影响，但整体弱于真实 perturbation effect 的强度。
- pDC celltype-context 中单个 perturbation 的细胞数很少，真实 DE gene set 更不稳定，因此任务天然更难。

## 8. 当前结论

1. **State ST+HVG 是当前四任务中最稳定的主线结果。**

   它在四个任务中均已完成 cell-eval，并且整体优于 CellFlow state-matched 和 mean baselines。

2. **donor-context 比 celltype-context 更容易得到高 DE overlap/precision。**

   这不是单纯模型更强，而是 donor task 中每个 perturbation 的细胞数更多、DE 信号更强。

3. **ST+SE 在 donor zero-shot 上显示出潜在优势。**

   ST+SE 的 donor zero-shot DE-based 指标优于 ST+HVG，建议下一步补齐 donor few-shot、celltype few-shot、celltype zero-shot。

4. **CellFlow 当前结果仍需要区分“state-matched 工程对齐”和“官方流程复现”。**

   当前放在 `/data_fast` 的 CellFlow 结果可用于横向参考，但如果要严肃比较 CellFlow 方法本身，需要继续用官方处理数据和官方 condition 定义复现。

## 9. 建议下一步

1. 补齐 ST+SE 四任务，尤其是 donor few-shot 和 celltype zero-shot。
2. 对 donor-cytokine coverage 的 k1/k2/k4/k8 结果单独出一份 coverage scaling 报告。
3. CellFlow 继续使用 `X_pca -> reconstruct_pca` 的原流程跑 coverage，避免与直接 `X` 版本混淆。
4. 汇报时重点展示 DE-based 指标，不要只看 `mse/mae`。
'''
(OUT / 'parse_pbmc_integrated_summary_report_zh.md').write_text(report)

slides = '''# Parse-PBMC Benchmark Slides 大纲

## Slide 1. 标题与问题定义

内容：

- 标题：Parse-PBMC perturbation prediction benchmark: State, ST+SE, CellFlow, baselines
- 核心问题：模型能否在 held-out cell context / donor context 中预测 cytokine perturbation effect？
- 数据：Parse-PBMC 12 donors, 90 cytokines, PBS control

建议图片：无，或放数据流程简图。

## Slide 2. Benchmark 任务设计

内容：

- 四任务表：celltype few-shot/zero-shot, donor few-shot/zero-shot。
- held-out context：pDC / Donor1。
- few-shot vs zero-shot 定义。

建议图片：报告第 1/3 节中的任务表。

## Slide 3. 数据处理与模型版本

内容：

- State ST+HVG：2000 HVG expression space。
- State ST+SE：SE-600M embedding + protein gene space。
- CellFlow state-matched：相同 split，CellFlow covariate embeddings。
- Baselines：perturbation mean / context mean。

建议图片：画一个三分支流程图：ST+HVG、ST+SE、CellFlow。

## Slide 4. 训练状态

内容：

- 哪些任务完整训练，哪些任务用 best checkpoint。
- ST+SE donor zero-shot 已完成。

建议图片：

- `state_training_loss_with_st_se.png`

## Slide 5. 四任务主结果总览

内容：

- 六个共同指标：Overlap@N, Precision@N, Pearson delta, MSE, MAE, Discrimination L1。
- 强调 DE-based 指标比单纯 MSE/MAE 更符合 perturbation prediction 目标。

建议图片：

- `integrated_selected_metric_grid.png`

## Slide 6. donor zero-shot: ST+HVG vs ST+SE

内容：

- ST+SE 在 donor zero-shot 上的提升。
- 说明 ST+SE 不是简单换输入，而是 foundation encoder + perturbation predictor。

建议图片：

- `donor_zeroshot_st_hvg_st_se_comparison.png`

## Slide 7. State 相对 baseline/CellFlow 优势

内容：

- 正值代表 State 更好。
- State 相对 CellFlow 与 perturbation_mean 多数指标占优。
- context_mean 在 MSE/MAE 上强，但 DE 指标弱。

建议图片：

- `state_st_hvg_directional_advantage_heatmap.png`
- 可选：`state_st_se_directional_advantage_heatmap.png`

## Slide 8. CellFlow 结果与诊断

内容：

- loss 会下降但噪声大。
- state-matched 版本不是官方最佳复现。
- PCA reconstruction/scale 问题可能影响 gene-level cell-eval。

建议图片：

- `cellflow_state_matched_training_loss.png`

## Slide 9. Perturbation 难度影响

内容：

- 真实 DE gene 数越多，State 的 Precision/Overlap 越高。
- pDC 任务细胞数少、DE 信号弱，因此更难。
- donor 任务细胞数多、DE 信号强，因此指标更高。

建议图片：

- `perturbation_de_strength_vs_state_precision.png`
- 可补充原 difficulty report 中单任务散点图。

## Slide 10. 结论

内容：

- ST+HVG 是目前稳定主线。
- ST+SE donor zero-shot 显示潜在优势，应补齐四任务。
- CellFlow 需要区分 state-matched 对齐实验和官方流程复现。
- 后续 donor-cytokine coverage k0/k1/k2/k4/k8 用来评估 visible donor coverage 对 unseen donor cytokine prediction 的影响。

建议图片：

- 简洁 conclusion bullets，无需复杂图。

## Slide 11. 下一步计划

内容：

- 补 ST+SE 四任务。
- 跑 donor-cytokine coverage scaling：State 与 CellFlow 都按 k=1/2/4/8；k0 作为 baseline。
- 统一生成 coverage scaling plot：metric vs visible donor count。
- 对 CellFlow 官方 PBMC 数据流程单独做复现实验。
'''
(OUT / 'parse_pbmc_integrated_slides_outline_zh.md').write_text(slides)

print(f'Wrote outputs to {OUT}')
print(status_df.to_string(index=False))
