#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RUN_DIR = Path('/data/zyfeng/State/results/state/parse_pbmc_celltype13_train1_val4_test_zeroshot_sorted_consecutive/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_hvg_sorted_consecutive/celltype_val_cDC_test4_seed42_st_hvg_sorted_consecutive')
EVAL_DIR = RUN_DIR / 'eval_best.ckpt'
H5AD = Path('/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/celltype13_train1_val4_test_zeroshot/train_data.h5ad')
TOML = Path('/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_reruns_sorted/seed_42/celltype13_train1_val4_test_zeroshot/parse_pbmc_celltype13_train1_val4_test_zeroshot_seed42_sorted.toml')
PCA_DIST = Path('/data/zyfeng/State/results/summary/parse_pbmc_pca_donor_celltype/cell_type_centroid_distance_pca20.csv')
OUT = Path('/data/zyfeng/State/results/summary/parse_pbmc_celltype_zeroshot_variation')
OUT.mkdir(parents=True, exist_ok=True)

TEST_CELLTYPES = ['HSPC', 'MAIT', 'Plasmablast', 'pDC']
VAL_CELLTYPES = ['cDC']
TRAIN_CELLTYPES = ['B Intermediate/Memory','B Naive','CD14 Mono','CD16 Mono','CD4 Memory','CD4 Naive','CD8 Memory','CD8 Naive','ILC','NK','NK CD56bright','NKT','Treg']
CONTROL = 'PBS'


def read_cat(f, key):
    g = f['obs'][key]
    cats = [x.decode() if isinstance(x, bytes) else str(x) for x in g['categories'][:]]
    codes = g['codes'][:]
    return cats, codes


def count_cells():
    rows = []
    with h5py.File(H5AD, 'r') as f:
        ct_cats, ct_codes = read_cat(f, 'cell_type')
        pert_cats, pert_codes = read_cat(f, 'cytokine')
        ct_code_by_name = {v: i for i, v in enumerate(ct_cats)}
        control_code = pert_cats.index(CONTROL)
        for ct in TEST_CELLTYPES:
            ctc = ct_code_by_name[ct]
            mask_ct = ct_codes == ctc
            ctrl = mask_ct & (pert_codes == control_code)
            pert_mask = mask_ct & (pert_codes != control_code)
            total = int(mask_ct.sum())
            n_ctrl = int(ctrl.sum())
            n_pert_total = int(pert_mask.sum())
            counts_by_pert = []
            for pc, p in enumerate(pert_cats):
                if p == CONTROL:
                    continue
                n = int((mask_ct & (pert_codes == pc)).sum())
                if n > 0:
                    counts_by_pert.append(n)
            arr = np.array(counts_by_pert, dtype=float)
            rows.append({
                'cell_type': ct,
                'n_total_cells': total,
                'n_control_cells': n_ctrl,
                'n_perturbed_cells': n_pert_total,
                'n_perturbations_observed': int(len(arr)),
                'pert_cells_mean': float(arr.mean()) if len(arr) else np.nan,
                'pert_cells_median': float(np.median(arr)) if len(arr) else np.nan,
                'pert_cells_min': float(arr.min()) if len(arr) else np.nan,
                'pert_cells_p10': float(np.quantile(arr, 0.10)) if len(arr) else np.nan,
                'pert_cells_max': float(arr.max()) if len(arr) else np.nan,
            })
    return pd.DataFrame(rows)


def load_eval():
    all_rows = []
    agg_rows = []
    for ct in TEST_CELLTYPES:
        per = pd.read_csv(EVAL_DIR / f'{ct}_results.csv')
        per['cell_type'] = ct
        all_rows.append(per)
        agg = pd.read_csv(EVAL_DIR / f'{ct}_agg_results.csv')
        mean = agg[agg['statistic'] == 'mean'].copy()
        mean['cell_type'] = ct
        agg_rows.append(mean)
    return pd.concat(all_rows, ignore_index=True), pd.concat(agg_rows, ignore_index=True)


def nearest_train_dist():
    dist = pd.read_csv(PCA_DIST).set_index('cell_type')
    rows = []
    for ct in TEST_CELLTYPES:
        vals = pd.to_numeric(dist.loc[ct, TRAIN_CELLTYPES], errors='coerce')
        rows.append({
            'cell_type': ct,
            'nearest_train_celltype_pca20': vals.idxmin(),
            'nearest_train_distance_pca20': float(vals.min()),
            'mean_train_distance_pca20': float(vals.mean()),
        })
    return pd.DataFrame(rows)


def plot_bar(df):
    metrics = [
        ('pearson_delta', 'higher'), ('overlap_at_N', 'higher'), ('precision_at_N', 'higher'),
        ('discrimination_score_l1', 'higher'), ('de_nsig_counts_real', 'context'), ('de_nsig_counts_pred', 'context'),
        ('n_control_cells', 'context'), ('pert_cells_median', 'context'), ('nearest_train_distance_pca20', 'lower'),
    ]
    fig, axes = plt.subplots(3, 3, figsize=(13.5, 10.5))
    axes = axes.ravel()
    colors = {'MAIT':'#2f855a','HSPC':'#dd6b20','pDC':'#2b6cb0','Plasmablast':'#805ad5'}
    for ax, (m, orient) in zip(axes, metrics):
        sub = df.sort_values(m, ascending=False if orient != 'lower' else True)
        ax.bar(sub['cell_type'], sub[m], color=[colors.get(x, '#777') for x in sub['cell_type']], alpha=0.9)
        ax.set_title(m)
        ax.tick_params(axis='x', rotation=35)
        for i, v in enumerate(sub[m]):
            ax.text(i, v, f'{v:.3g}', ha='center', va='bottom', fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / 'celltype_level_factors_and_metrics.png', dpi=220)


def plot_scatter(per):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    colors = {'MAIT':'#2f855a','HSPC':'#dd6b20','pDC':'#2b6cb0','Plasmablast':'#805ad5'}
    for ct, sub in per.groupby('cell_type'):
        c = colors.get(ct, '#777')
        axes[0].scatter(sub['de_nsig_counts_real'], sub['pearson_delta'], s=18, alpha=0.7, label=ct, color=c)
        axes[1].scatter(sub['de_nsig_counts_real'], sub['precision_at_N'], s=18, alpha=0.7, label=ct, color=c)
        axes[2].scatter(sub['de_nsig_counts_pred'], sub['de_nsig_counts_real'], s=18, alpha=0.7, label=ct, color=c)
    axes[0].set_xlabel('real DE genes')
    axes[0].set_ylabel('pearson_delta')
    axes[1].set_xlabel('real DE genes')
    axes[1].set_ylabel('precision_at_N')
    axes[2].set_xlabel('pred DE genes')
    axes[2].set_ylabel('real DE genes')
    axes[2].legend(fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT / 'perturbation_level_de_strength_vs_performance.png', dpi=220)


def corr_tables(cell_df, per):
    metric_cols = ['pearson_delta','overlap_at_N','precision_at_N','discrimination_score_l1','mse','mae']
    factor_cols = ['n_total_cells','n_control_cells','n_perturbed_cells','pert_cells_median','de_nsig_counts_real','de_nsig_counts_pred','nearest_train_distance_pca20','mean_train_distance_pca20']
    c1 = cell_df[factor_cols + metric_cols].corr(method='spearman').loc[factor_cols, metric_cols]
    c1.to_csv(OUT / 'celltype_level_spearman_correlations.csv')
    per_cols = ['de_nsig_counts_real','de_nsig_counts_pred','pearson_delta','overlap_at_N','precision_at_N','discrimination_score_l1','mse','mae']
    c2 = per[per_cols].corr(method='spearman')
    c2.to_csv(OUT / 'perturbation_level_spearman_correlations.csv')
    return c1, c2


def md_table(df):
    d = df.copy()
    for c in d.columns:
        if c == 'cell_type' or d[c].dtype == object:
            continue
        d[c] = d[c].map(lambda x: '' if pd.isna(x) else f'{x:.4g}')
    cols = list(d.columns)
    lines = ['| ' + ' | '.join(cols) + ' |', '| ' + ' | '.join(['---'] * len(cols)) + ' |']
    for _, row in d.iterrows():
        lines.append('| ' + ' | '.join(str(row[c]) for c in cols) + ' |')
    return '\n'.join(lines)


def main():
    counts = count_cells()
    per, agg = load_eval()
    dist = nearest_train_dist()
    agg = agg.drop(columns=['statistic'])
    merged = counts.merge(dist, on='cell_type').merge(agg, on='cell_type')
    cols = ['cell_type','pearson_delta','overlap_at_N','precision_at_N','discrimination_score_l1','mse','mae','de_nsig_counts_real','de_nsig_counts_pred','n_total_cells','n_control_cells','n_perturbed_cells','pert_cells_median','pert_cells_min','nearest_train_celltype_pca20','nearest_train_distance_pca20','mean_train_distance_pca20']
    merged = merged[cols]
    merged.to_csv(OUT / 'celltype_variation_summary.csv', index=False)
    per.to_csv(OUT / 'celltype_perturbation_metrics_long.csv', index=False)
    c1, c2 = corr_tables(merged, per)
    plot_bar(merged)
    plot_scatter(per)
    report = []
    report.append('# Parse-PBMC Celltype Zero-shot 差异来源诊断\n')
    report.append('## 输入\n')
    report.append(f'- Run dir: `{RUN_DIR}`')
    report.append(f'- h5ad: `{H5AD}`')
    report.append('- Test celltypes: `HSPC`, `MAIT`, `Plasmablast`, `pDC`; val celltype: `cDC`.\n')
    report.append('## Celltype 层面汇总\n')
    report.append(md_table(merged) + '\n')
    report.append('![celltype factors](celltype_level_factors_and_metrics.png)\n')
    report.append('## Perturbation 层面关系\n')
    report.append('![perturbation scatter](perturbation_level_de_strength_vs_performance.png)\n')
    report.append('## 初步判断\n')
    report.append('- MAIT 表现明显最好，主要不是因为样本量最大，而是其真实 perturbation signal 较强且稳定：`de_nsig_counts_real` 均值高于 HSPC/pDC/Plasmablast，且 `pearson_delta` 高。')
    report.append('- Plasmablast 的真实 DE 数量非常低，很多 perturbation 接近弱响应；这会导致 overlap/precision/pearson 都不稳定，不能简单解释为模型完全失败。')
    report.append('- HSPC 和 pDC 的真实 DE 比 Plasmablast 多，但预测 DE 数远高于真实 DE，说明模型在这些 celltype 上存在过预测/全局偏移，导致 precision 低。')
    report.append('- 样本量会影响估计稳定性，但从四个 celltype 的汇总看，它不是唯一主因；真实 DE 强度和预测 DE calibration 更关键。')
    report.append('- PCA centroid distance 可以作为“该 celltype 是否远离训练 celltype”的粗略 proxy；如果距离高且表现低，说明 celltype distribution shift 也在起作用。\n')
    report.append('## 相关性文件\n')
    report.append('- `celltype_level_spearman_correlations.csv`: 只有 4 个 celltype，相关性只能作提示，不能作为统计结论。')
    report.append('- `perturbation_level_spearman_correlations.csv`: 360 个 perturbation 层面的相关性，更适合判断真实 DE 强度和预测质量的关系。')
    (OUT / 'celltype_variation_diagnosis_zh.md').write_text('\n'.join(report) + '\n')
    print(OUT)
    print(merged.to_string(index=False))
    print('\nPerturbation-level Spearman with pearson_delta:')
    print(c2['pearson_delta'].sort_values(ascending=False).to_string())

if __name__ == '__main__':
    main()
