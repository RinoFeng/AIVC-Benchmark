#!/usr/bin/env python3
"""Analyze how perturbation cell counts and effect size relate to prediction quality.

The script summarizes four Parse-PBMC State tasks:
- celltype few-shot pDC
- celltype zero-shot pDC
- donor few-shot Donor1
- donor zero-shot Donor1

Outputs are written under:
/data/zyfeng/State/results/summary/parse_pbmc_perturbation_difficulty
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

STATE_ROOT = Path('/data/zyfeng/State')
OUTDIR = STATE_ROOT / 'results' / 'summary' / 'parse_pbmc_perturbation_difficulty'
PERT_COL = 'cytokine'
CONTROL_PERT = 'PBS'
CHUNK_SIZE = 32768

TASKS = [
    {
        'task': 'celltype_fewshot_pDC_alpha0.3',
        'context_axis': 'cell_type',
        'protocol': 'fewshot',
        'context': 'pDC',
        'alpha': '0.3',
        'state_results': STATE_ROOT / 'results/state/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/celltype_pdc_alpha03_hf_like/eval_best.ckpt/pDC_results.csv',
        'adata_real': STATE_ROOT / 'results/state/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/celltype_pdc_alpha03_hf_like/eval_best.ckpt/adata_real.h5ad',
        'perturbation_mean_results': STATE_ROOT / 'results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/perturbation_mean/pDC_results.csv',
        'context_mean_results': STATE_ROOT / 'results/baselines/parse_pbmc/celltype_context/fewshot/pDC/alpha_0.3/seed_42/context_mean/pDC_results.csv',
    },
    {
        'task': 'celltype_zeroshot_pDC',
        'context_axis': 'cell_type',
        'protocol': 'zeroshot',
        'context': 'pDC',
        'alpha': 'NA',
        'state_results': STATE_ROOT / 'results/state/parse_pbmc/zeroshot/pDC/alpha_na/seed_42/celltype_pdc_zeroshot_hf_like/eval_best.ckpt/pDC_results.csv',
        'adata_real': STATE_ROOT / 'results/state/parse_pbmc/zeroshot/pDC/alpha_na/seed_42/celltype_pdc_zeroshot_hf_like/eval_best.ckpt/adata_real.h5ad',
        'perturbation_mean_results': STATE_ROOT / 'results/baselines/parse_pbmc/celltype_context/zeroshot/pDC/seed_42/perturbation_mean/pDC_results.csv',
        'context_mean_results': STATE_ROOT / 'results/baselines/parse_pbmc/celltype_context/zeroshot/pDC/seed_42/context_mean/pDC_results.csv',
    },
    {
        'task': 'donor_fewshot_Donor1_alpha0.3',
        'context_axis': 'donor',
        'protocol': 'fewshot',
        'context': 'Donor1',
        'alpha': '0.3',
        'state_results': STATE_ROOT / 'results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/eval_best.ckpt/Donor1_results.csv',
        'adata_real': STATE_ROOT / 'results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/eval_best.ckpt/adata_real.h5ad',
        'perturbation_mean_results': STATE_ROOT / 'results/baselines/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/perturbation_mean/Donor1_results.csv',
        'context_mean_results': STATE_ROOT / 'results/baselines/parse_pbmc/donor_context/fewshot/Donor1/alpha_0.3/seed_42/context_mean/Donor1_results.csv',
    },
    {
        'task': 'donor_zeroshot_Donor1',
        'context_axis': 'donor',
        'protocol': 'zeroshot',
        'context': 'Donor1',
        'alpha': 'NA',
        'state_results': STATE_ROOT / 'results/state/parse_pbmc_donorctx/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_hf_like/eval_best.ckpt/Donor1_results.csv',
        'adata_real': STATE_ROOT / 'results/state/parse_pbmc_donorctx/zeroshot/Donor1/alpha_na/seed_42/donor1_zeroshot_hf_like/eval_best.ckpt/adata_real.h5ad',
        'perturbation_mean_results': STATE_ROOT / 'results/baselines/parse_pbmc/donor_context/zeroshot/Donor1/seed_42/perturbation_mean/Donor1_results.csv',
        'context_mean_results': STATE_ROOT / 'results/baselines/parse_pbmc/donor_context/zeroshot/Donor1/seed_42/context_mean/Donor1_results.csv',
    },
]

QUALITY_METRICS = [
    'overlap_at_N',
    'precision_at_N',
    'pearson_delta',
    'mse',
    'mae',
    'discrimination_score_l1',
]
DIFFICULTY_METRICS = [
    'n_cells',
    'log10_n_cells',
    'de_nsig_counts_real',
    'log10_de_nsig_counts_real_plus1',
    'real_mean_abs_delta',
    'real_l2_delta',
    'real_control_perturbation_cosine_distance',
]
LOWER_IS_BETTER = {'mse', 'mae', 'mse_delta', 'mae_delta'}


def ensure_numeric(df: pd.DataFrame, skip: Iterable[str] = ('perturbation',)) -> pd.DataFrame:
    out = df.copy()
    for col in out.columns:
        if col in skip:
            continue
        out[col] = pd.to_numeric(out[col], errors='coerce')
    return out


def read_results(path: Path, prefix: str) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame(columns=['perturbation'])
    df = ensure_numeric(pd.read_csv(path))
    rename = {c: f'{prefix}_{c}' for c in df.columns if c != 'perturbation'}
    return df.rename(columns=rename)


def to_dense_array(x) -> np.ndarray:
    if hasattr(x, 'toarray'):
        return x.toarray()
    return np.asarray(x)


def compute_real_counts_and_effects(adata_path: Path, pert_col: str = PERT_COL, control_pert: str = CONTROL_PERT) -> pd.DataFrame:
    """One-pass group mean computation over adata.X.

    This avoids loading the full donor h5ad into RAM. It computes true perturbation
    cell counts plus mean-vector effect size relative to the control cells present
    in the real evaluation h5ad.
    """
    if not adata_path.exists():
        raise FileNotFoundError(adata_path)

    a = ad.read_h5ad(adata_path, backed='r')
    try:
        labels = a.obs[pert_col].astype(str).to_numpy()
        groups = sorted(pd.unique(labels).tolist())
        if control_pert not in groups:
            raise ValueError(f'{adata_path} has no control perturbation {control_pert!r}')
        group_to_idx = {g: i for i, g in enumerate(groups)}
        n_groups = len(groups)
        n_vars = a.n_vars
        sums = np.zeros((n_groups, n_vars), dtype=np.float64)
        counts = np.zeros(n_groups, dtype=np.int64)

        for start in range(0, a.n_obs, CHUNK_SIZE):
            end = min(start + CHUNK_SIZE, a.n_obs)
            x = to_dense_array(a.X[start:end])
            chunk_labels = labels[start:end]
            for g in pd.unique(chunk_labels):
                mask = chunk_labels == g
                gi = group_to_idx[g]
                sums[gi] += x[mask].sum(axis=0)
                counts[gi] += int(mask.sum())

        means = sums / np.maximum(counts[:, None], 1)
        ctrl_mean = means[group_to_idx[control_pert]]
        ctrl_norm = np.linalg.norm(ctrl_mean)
        rows = []
        for g in groups:
            if g == control_pert:
                continue
            gi = group_to_idx[g]
            delta = means[gi] - ctrl_mean
            l2 = float(np.linalg.norm(delta))
            mean_abs = float(np.mean(np.abs(delta)))
            denom = float(np.linalg.norm(means[gi]) * ctrl_norm)
            cosine_dist = float(1.0 - (np.dot(means[gi], ctrl_mean) / denom)) if denom > 0 else np.nan
            rows.append({
                'perturbation': g,
                'n_cells': int(counts[gi]),
                'log10_n_cells': math.log10(max(int(counts[gi]), 1)),
                'real_mean_abs_delta': mean_abs,
                'real_l2_delta': l2,
                'real_control_perturbation_cosine_distance': cosine_dist,
            })
        return pd.DataFrame(rows)
    finally:
        a.file.close()


def add_baseline_deltas(df: pd.DataFrame, baseline_prefix: str) -> pd.DataFrame:
    out = df.copy()
    for metric in QUALITY_METRICS:
        state_col = f'state_{metric}'
        base_col = f'{baseline_prefix}_{metric}'
        if state_col not in out.columns or base_col not in out.columns:
            continue
        delta_col = f'state_vs_{baseline_prefix}_{metric}_directional_delta'
        if metric in LOWER_IS_BETTER:
            out[delta_col] = out[base_col] - out[state_col]
        else:
            out[delta_col] = out[state_col] - out[base_col]
    return out


def build_task_table(task: dict) -> pd.DataFrame:
    print(f"[task] {task['task']}")
    state = read_results(task['state_results'], 'state')
    perturbation_mean = read_results(task['perturbation_mean_results'], 'perturbation_mean')
    context_mean = read_results(task['context_mean_results'], 'context_mean')
    effects = compute_real_counts_and_effects(task['adata_real'])

    df = effects.merge(state, on='perturbation', how='left')
    df = df.merge(perturbation_mean, on='perturbation', how='left')
    df = df.merge(context_mean, on='perturbation', how='left')
    df['task'] = task['task']
    df['context_axis'] = task['context_axis']
    df['protocol'] = task['protocol']
    df['context'] = task['context']
    df['alpha'] = task['alpha']

    if 'state_de_nsig_counts_real' in df.columns:
        df['de_nsig_counts_real'] = df['state_de_nsig_counts_real']
        df['log10_de_nsig_counts_real_plus1'] = np.log10(df['de_nsig_counts_real'].fillna(0) + 1.0)

    df = add_baseline_deltas(df, 'perturbation_mean')
    df = add_baseline_deltas(df, 'context_mean')
    return df


def spearman_summary(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    candidate_outcomes = [f'state_{m}' for m in QUALITY_METRICS]
    candidate_outcomes += [c for c in df.columns if c.startswith('state_vs_') and c.endswith('_directional_delta')]
    for task, sub in df.groupby('task', sort=False):
        for x in DIFFICULTY_METRICS:
            if x not in sub.columns:
                continue
            for y in candidate_outcomes:
                if y not in sub.columns:
                    continue
                tmp = sub[[x, y]].replace([np.inf, -np.inf], np.nan).dropna()
                if len(tmp) < 5 or tmp[x].nunique() < 2 or tmp[y].nunique() < 2:
                    continue
                rho = tmp[x].corr(tmp[y], method='spearman')
                rows.append({'task': task, 'difficulty_metric': x, 'outcome_metric': y, 'n': len(tmp), 'spearman_rho': rho})
    return pd.DataFrame(rows)


def plot_scatter_grid(df: pd.DataFrame, outdir: Path) -> None:
    x_metrics = ['log10_n_cells', 'log10_de_nsig_counts_real_plus1', 'real_mean_abs_delta', 'real_l2_delta']
    y_metrics = ['state_overlap_at_N', 'state_precision_at_N', 'state_pearson_delta', 'state_mse', 'state_mae', 'state_discrimination_score_l1']
    for task, sub in df.groupby('task', sort=False):
        fig, axes = plt.subplots(len(y_metrics), len(x_metrics), figsize=(4.0 * len(x_metrics), 3.0 * len(y_metrics)), squeeze=False)
        for i, y in enumerate(y_metrics):
            for j, x in enumerate(x_metrics):
                ax = axes[i, j]
                if x not in sub.columns or y not in sub.columns:
                    ax.axis('off')
                    continue
                tmp = sub[[x, y, 'perturbation']].replace([np.inf, -np.inf], np.nan).dropna()
                ax.scatter(tmp[x], tmp[y], s=28, alpha=0.75, color='#1b4d89')
                if len(tmp) >= 5 and tmp[x].nunique() > 1 and tmp[y].nunique() > 1:
                    rho = tmp[x].corr(tmp[y], method='spearman')
                    ax.text(0.03, 0.95, f'Spearman={rho:.2f}', transform=ax.transAxes, va='top', fontsize=9)
                if i == len(y_metrics) - 1:
                    ax.set_xlabel(x)
                if j == 0:
                    ax.set_ylabel(y)
                ax.grid(alpha=0.25)
        fig.suptitle(f'{task}: perturbation difficulty vs State metrics', fontsize=14, fontweight='bold')
        fig.tight_layout(rect=[0, 0, 1, 0.98])
        fig.savefig(outdir / f'{task}_difficulty_vs_state_metrics.png', dpi=220)
        plt.close(fig)


def plot_delta_grid(df: pd.DataFrame, outdir: Path) -> None:
    x_metrics = ['log10_n_cells', 'log10_de_nsig_counts_real_plus1', 'real_mean_abs_delta', 'real_l2_delta']
    y_metrics = [
        'state_vs_perturbation_mean_overlap_at_N_directional_delta',
        'state_vs_perturbation_mean_pearson_delta_directional_delta',
        'state_vs_perturbation_mean_mse_directional_delta',
        'state_vs_context_mean_overlap_at_N_directional_delta',
        'state_vs_context_mean_pearson_delta_directional_delta',
        'state_vs_context_mean_mse_directional_delta',
    ]
    for task, sub in df.groupby('task', sort=False):
        present_y = [y for y in y_metrics if y in sub.columns]
        if not present_y:
            continue
        fig, axes = plt.subplots(len(present_y), len(x_metrics), figsize=(4.0 * len(x_metrics), 3.0 * len(present_y)), squeeze=False)
        for i, y in enumerate(present_y):
            for j, x in enumerate(x_metrics):
                ax = axes[i, j]
                tmp = sub[[x, y]].replace([np.inf, -np.inf], np.nan).dropna()
                ax.axhline(0, color='black', lw=0.8, alpha=0.5)
                ax.scatter(tmp[x], tmp[y], s=28, alpha=0.75, color='#7a3e2f')
                if len(tmp) >= 5 and tmp[x].nunique() > 1 and tmp[y].nunique() > 1:
                    rho = tmp[x].corr(tmp[y], method='spearman')
                    ax.text(0.03, 0.95, f'Spearman={rho:.2f}', transform=ax.transAxes, va='top', fontsize=9)
                if i == len(present_y) - 1:
                    ax.set_xlabel(x)
                if j == 0:
                    ax.set_ylabel(y.replace('state_vs_', 'vs_'))
                ax.grid(alpha=0.25)
        fig.suptitle(f'{task}: difficulty vs State-baseline directional advantage', fontsize=14, fontweight='bold')
        fig.tight_layout(rect=[0, 0, 1, 0.98])
        fig.savefig(outdir / f'{task}_difficulty_vs_state_baseline_delta.png', dpi=220)
        plt.close(fig)


def write_readme(outdir: Path, corr: pd.DataFrame) -> None:
    lines = [
        '# Parse-PBMC Perturbation Difficulty Analysis',
        '',
        'This analysis asks whether perturbation-level cell count and true expression-shift strength are associated with State prediction quality.',
        '',
        'Difficulty variables:',
        '- `n_cells`: number of real non-control cells for that perturbation in `adata_real.h5ad`.',
        '- `de_nsig_counts_real`: number of significant DE genes reported by cell-eval for the real perturbation.',
        '- `real_mean_abs_delta`: mean absolute difference between perturbation mean expression and control mean expression over the evaluated 2000 HVGs.',
        '- `real_l2_delta`: L2 norm of perturbation-control mean expression shift over the evaluated 2000 HVGs.',
        '- `real_control_perturbation_cosine_distance`: cosine distance between perturbation and control mean expression.',
        '',
        'Directional delta variables use positive values to mean State is better than the baseline. For `mse`/`mae`, this is `baseline - State`; for other selected metrics, this is `State - baseline`.',
        '',
        'Outputs:',
        '- `perturbation_difficulty_all_tasks.csv`',
        '- `spearman_correlation_summary.csv`',
        '- `top_abs_correlations.csv`',
        '- one scatter grid per task for State raw metrics',
        '- one scatter grid per task for State-vs-baseline directional advantage',
        '',
    ]
    if not corr.empty:
        top = corr.assign(abs_rho=corr['spearman_rho'].abs()).sort_values('abs_rho', ascending=False).head(20)
        lines.append('## Top Absolute Spearman Correlations')
        lines.append(top.to_csv(index=False))
    (outdir / 'README.md').write_text('\n'.join(lines))


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    tables = []
    missing = []
    for task in TASKS:
        required = ['state_results', 'adata_real']
        if any(not Path(task[k]).exists() for k in required):
            missing.append(task['task'])
            continue
        tables.append(build_task_table(task))
    if not tables:
        raise SystemExit('No task tables generated.')
    all_df = pd.concat(tables, ignore_index=True)
    all_df.to_csv(OUTDIR / 'perturbation_difficulty_all_tasks.csv', index=False)

    corr = spearman_summary(all_df)
    corr.to_csv(OUTDIR / 'spearman_correlation_summary.csv', index=False)
    if not corr.empty:
        corr.assign(abs_rho=corr['spearman_rho'].abs()).sort_values('abs_rho', ascending=False).to_csv(OUTDIR / 'top_abs_correlations.csv', index=False)

    plot_scatter_grid(all_df, OUTDIR)
    plot_delta_grid(all_df, OUTDIR)
    write_readme(OUTDIR, corr)

    with open(OUTDIR / 'run_metadata.json', 'w') as f:
        json.dump({'tasks': TASKS, 'missing_tasks': missing, 'chunk_size': CHUNK_SIZE, 'control_pert': CONTROL_PERT}, f, indent=2, default=str)
    print(f'Wrote perturbation difficulty analysis to {OUTDIR}')


if __name__ == '__main__':
    main()
