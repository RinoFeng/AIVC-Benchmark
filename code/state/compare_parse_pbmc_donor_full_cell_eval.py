#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path
import json
import math
import os
import re
import textwrap

import numpy as np
import pandas as pd
os.environ.setdefault('MPLCONFIGDIR', '/data/zyfeng/State/tmp/matplotlib_cache')
Path(os.environ['MPLCONFIGDIR']).mkdir(parents=True, exist_ok=True)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path('/data/zyfeng/State/results/summary/parse_pbmc_donor_full_cell_eval_comparison_20260814')
OUT.mkdir(parents=True, exist_ok=True)

MODEL_DIRS = {
    'ST_HVG': Path('/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k/eval_best.ckpt'),
    'ST_SE': Path('/data/jin_he/benchmark/celleval/cell_eval_full_by_donor'),
    'CellFlow': Path('/data/zyfeng/State/results/cellflow/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/donor8_train1_val3_test_zeroshot/seed_42/state_matched_official_embeddings_pca/cell_eval_full_by_donor'),
    'PerturbDiff': Path('/data_fast/jin_he/projects/PerturbDiff/runs/pbmc_donor_zero_shot/from_scratch_pbmc_hvg2000_donor_zero_shot_8train_1val_3test_4gpu/cell_eval/full_by_donor'),
    'Stack': Path('/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval_by_donor/cell_eval_all_3donors_by_donor'),
    'Baseline_perturbation_mean': Path('/data/zyfeng/State/results/baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/perturbation_mean'),
    'Baseline_context_mean': Path('/data/zyfeng/State/results/baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/context_mean'),
}
STACK_CUSTOM_METRICS = Path('/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval_by_donor/donor_metric_summary/ALL_donors_metrics_by_cytokine.csv')
MODEL_ORDER = ['ST_HVG','ST_SE','CellFlow','PerturbDiff','Stack','Baseline_perturbation_mean','Baseline_context_mean']
DONOR_ORDER = ['Donor3','Donor4','Donor6']

METRIC_GROUPS = {
    'global': ['pearson_delta','mse','mae','mse_delta','mae_delta','discrimination_score_l1','discrimination_score_l2','discrimination_score_cosine','pearson_edistance','clustering_agreement'],
    'deg_overlap': ['overlap_at_N','overlap_at_50','overlap_at_100','overlap_at_200','overlap_at_500','precision_at_N','precision_at_50','precision_at_100','precision_at_200','precision_at_500'],
    'deg_stat': ['de_spearman_sig','de_direction_match','de_spearman_lfc_sig','de_sig_genes_recall','pr_auc','roc_auc','de_nsig_counts_real','de_nsig_counts_pred'],
}
SELECTED = ['pearson_delta','mae','mse_delta','overlap_at_N','overlap_at_100','precision_at_100','de_direction_match','pr_auc','roc_auc','discrimination_score_cosine']
RADAR_CORE = [
    ('PDS_cos', 'discrimination_score_cosine'),
    ('PDS_L1', 'discrimination_score_l1'),
    ('PDS_L2', 'discrimination_score_l2'),
    ('PearsonΔ', 'pearson_delta'),
    ('AUROC', 'roc_auc'),
    ('AUPRC', 'pr_auc'),
    ('DEPrec100', 'precision_at_100'),
    ('DEOverN', 'overlap_at_N'),
    ('LFCSp', 'de_spearman_lfc_sig'),
    ('DirAgr', 'de_direction_match'),
    ('MAE', 'mae'),
    ('MSEΔ', 'mse_delta'),
]
RADAR_STACK_SHARED = [
    ('DEOverN', 'overlap_at_N'),
    ('PDS_L1', 'discrimination_score_l1'),
    ('MAE', 'mae'),
]
RADAR_STACK_CUSTOM = [
    ('PDS_L1', 'discrimination_score_l1'),
    ('PearsonΔ', 'pearson_delta'),
    ('AUROC', 'roc_auc'),
    ('AUPRC', 'pr_auc'),
    ('DEPrec100', 'precision_at_100'),
    ('DEOverN', 'overlap_at_N'),
    ('LFCSp', 'de_spearman_lfc_sig'),
    ('DirAgr', 'de_direction_match'),
    ('MAE', 'mae'),
]
HIGHER_BETTER = {
    'pearson_delta', 'overlap_at_N','overlap_at_50','overlap_at_100','overlap_at_200','overlap_at_500',
    'precision_at_N','precision_at_50','precision_at_100','precision_at_200','precision_at_500',
    'de_spearman_sig','de_direction_match','de_spearman_lfc_sig','de_sig_genes_recall','pr_auc','roc_auc',
    'discrimination_score_l1','discrimination_score_l2','discrimination_score_cosine','pearson_edistance','clustering_agreement'
}
LOWER_BETTER = {'mse','mae','mse_delta','mae_delta'}


def donor_from_name(p: Path) -> str | None:
    m = re.match(r'(Donor\d+)_results\.csv$', p.name)
    return m.group(1) if m else None


def read_model(model: str, root: Path) -> tuple[pd.DataFrame, list[str]]:
    rows=[]; missing=[]
    for donor in DONOR_ORDER:
        p=root/f'{donor}_results.csv'
        if not p.exists():
            missing.append(str(p))
            continue
        df=pd.read_csv(p)
        df['model']=model
        df['donor']=donor
        df['source_file']=str(p)
        rows.append(df)
    if not rows:
        return pd.DataFrame(), missing
    df=pd.concat(rows, ignore_index=True)
    df['metric_source_note']='native_cell_eval_results_csv'
    if model == 'Stack' and STACK_CUSTOM_METRICS.exists():
        custom=pd.read_csv(STACK_CUSTOM_METRICS)
        custom=custom.rename(columns={'target':'perturbation'})
        custom_cols=[
            'donor','perturbation','n_features_used','pearson_expression_target_mean',
            'pearson_delta_abs','pearson_delta_signed','mae_from_de_means','mse_from_de_means',
            'roc_auc_de','pr_auc_de','n_real_deg_fdr_lt_0_05','n_pred_deg_fdr_lt_0_05',
            'directionality_agreement','spearman_logfc_true_deg','de_overlap_at_N',
            'de_overlap_at_50','top50_precision','de_overlap_at_100','top100_precision',
            'de_overlap_at_200','top200_precision',
        ]
        custom=custom[[c for c in custom_cols if c in custom.columns]].copy()
        df=df.merge(custom, on=['donor','perturbation'], how='left', suffixes=('','_stack_custom'))
        # Keep minimal cell-eval metrics where available, but fill missing standard
        # slots from Stack's separately computed protein-coding summary. These
        # filled metrics are useful for plotting but are not native cell-eval.
        mapping={
            'pearson_delta':'pearson_delta_signed',
            'roc_auc':'roc_auc_de',
            'pr_auc':'pr_auc_de',
            'de_direction_match':'directionality_agreement',
            'de_spearman_lfc_sig':'spearman_logfc_true_deg',
            'de_nsig_counts_real':'n_real_deg_fdr_lt_0_05',
            'de_nsig_counts_pred':'n_pred_deg_fdr_lt_0_05',
            'overlap_at_50':'de_overlap_at_50',
            'precision_at_50':'top50_precision',
            'overlap_at_100':'de_overlap_at_100',
            'precision_at_100':'top100_precision',
            'overlap_at_200':'de_overlap_at_200',
            'precision_at_200':'top200_precision',
        }
        filled=[]
        for dst,src in mapping.items():
            if src not in df.columns:
                continue
            if dst not in df.columns:
                df[dst]=np.nan
            before=df[dst].notna().sum()
            df[dst]=df[dst].fillna(df[src])
            if df[dst].notna().sum() > before:
                filled.append(dst)
        df['metric_source_note']='Stack minimal cell-eval plus custom protein-coding metrics for: ' + ','.join(filled)
    return df, missing

frames=[]; manifest=[]
for model in MODEL_ORDER:
    root=MODEL_DIRS[model]
    df, missing=read_model(model, root)
    manifest.append({'model':model,'root':str(root),'exists':root.exists(),'n_rows':len(df),'missing_files':';'.join(missing),'columns':','.join(df.columns) if not df.empty else ''})
    if not df.empty:
        frames.append(df)
all_df=pd.concat(frames, ignore_index=True, sort=False)
# Normalize numeric columns.
for c in all_df.columns:
    if c not in ['model','donor','perturbation','source_file','metric_source_note']:
        all_df[c]=pd.to_numeric(all_df[c], errors='coerce')

all_df.to_csv(OUT/'donor_full_cell_eval_all_per_perturbation.csv', index=False)
pd.DataFrame(manifest).to_csv(OUT/'source_manifest.csv', index=False)

metric_cols=[c for c in all_df.columns if c not in ['model','donor','perturbation','source_file','metric_source_note']]
# Macro means per model/donor over perturbations.
per_donor=all_df.groupby(['model','donor'], dropna=False)[metric_cols].mean(numeric_only=True).reset_index()
per_model=all_df.groupby(['model'], dropna=False)[metric_cols].mean(numeric_only=True).reset_index()
# Count non-null per model metric.
counts=all_df.groupby('model')[metric_cols].count().reset_index()
per_donor.to_csv(OUT/'donor_full_cell_eval_per_model_donor_macro_mean.csv', index=False)
per_model.to_csv(OUT/'donor_full_cell_eval_per_model_macro_mean.csv', index=False)
counts.to_csv(OUT/'donor_full_cell_eval_nonnull_counts.csv', index=False)

donor_mean_sd_rows=[]
for metric in metric_cols:
    stats=per_donor.groupby('model', observed=False)[metric].agg(['mean','std','count']).reset_index()
    stats['metric']=metric
    donor_mean_sd_rows.append(stats[['model','metric','mean','std','count']])
pd.concat(donor_mean_sd_rows, ignore_index=True).to_csv(OUT/'donor_full_cell_eval_model_donor_mean_sd.csv', index=False)

# z-score style direction-normalized rank table among metrics available for at least 4 models.
rank_rows=[]
for m in metric_cols:
    vals=per_model[['model',m]].dropna()
    if len(vals) < 2:
        continue
    ascending = m in LOWER_BETTER
    vals['rank'] = vals[m].rank(ascending=ascending, method='min')
    vals['metric']=m
    rank_rows.append(vals[['metric','model',m,'rank']].rename(columns={m:'value'}))
rank_df=pd.concat(rank_rows, ignore_index=True) if rank_rows else pd.DataFrame()
rank_df.to_csv(OUT/'donor_full_cell_eval_model_metric_ranks.csv', index=False)

plt.rcParams.update({'font.size': 9, 'figure.dpi': 150})
colors={
    'ST_HVG':'#2f6f9f','ST_SE':'#00a6a6','CellFlow':'#d95f02','PerturbDiff':'#7570b3','Stack':'#66a61e',
    'Baseline_perturbation_mean':'#999999','Baseline_context_mean':'#444444'
}
donor_markers={'Donor3':'o','Donor4':'s','Donor6':'^'}
donor_offsets={'Donor3':-0.18,'Donor4':0.0,'Donor6':0.18}

def donor_stats(metric: str) -> pd.DataFrame:
    d=per_donor[['model','donor',metric]].dropna().copy()
    d['model']=pd.Categorical(d['model'], MODEL_ORDER, ordered=True)
    stats=d.groupby('model', observed=False)[metric].agg(['mean','std','count']).reset_index()
    stats=stats[stats['count'] > 0].copy()
    stats['std']=stats['std'].fillna(0.0)
    return stats.sort_values('model')

def add_donor_points(ax, metric: str, model_to_x: dict[str, float]) -> None:
    d=per_donor[['model','donor',metric]].dropna().copy()
    for donor in DONOR_ORDER:
        sub=d[d['donor'] == donor]
        xs=[model_to_x.get(m, np.nan) + donor_offsets[donor] for m in sub['model']]
        ax.scatter(
            xs,
            sub[metric],
            marker=donor_markers[donor],
            s=34,
            facecolor='white',
            edgecolor='black',
            linewidth=0.75,
            zorder=4,
            label=donor,
        )

def save_bar(metric: str):
    d=donor_stats(metric)
    models=d['model'].astype(str).tolist()
    x=np.arange(len(d))
    model_to_x={m:i for i,m in enumerate(models)}
    fig,ax=plt.subplots(figsize=(7.5,3.2))
    ax.bar(
        x,
        d['mean'],
        yerr=d['std'],
        capsize=3,
        color=[colors.get(m,'#999999') for m in models],
        edgecolor='black',
        linewidth=0.4,
        alpha=0.88,
        error_kw={'linewidth': 1.0},
    )
    add_donor_points(ax, metric, model_to_x)
    ax.set_title(f'Donor full cell-eval donor macro: {metric}')
    ax.set_ylabel(metric)
    ax.set_xticks(x)
    ax.set_xticklabels(models)
    ax.tick_params(axis='x', rotation=35, labelsize=8)
    ax.grid(axis='y', alpha=0.25)
    handles,labels=ax.get_legend_handles_labels()
    by_label=dict(zip(labels, handles))
    ax.legend(by_label.values(), by_label.keys(), fontsize=7, frameon=False, ncol=3, loc='best')
    fig.tight_layout()
    fig.savefig(OUT/f'bar_macro_{metric}.png')
    plt.close(fig)

for metric in SELECTED:
    if metric in metric_cols:
        save_bar(metric)

# Multi-panel selected metrics.
avail=[m for m in SELECTED if m in metric_cols]
fig,axes=plt.subplots(2,5,figsize=(17,6.2))
axes=axes.ravel()
for ax,metric in zip(axes, avail):
    d=donor_stats(metric)
    models=d['model'].astype(str).tolist()
    x=np.arange(len(d))
    model_to_x={m:i for i,m in enumerate(models)}
    ax.bar(
        x,
        d['mean'],
        yerr=d['std'],
        capsize=2,
        color=[colors.get(m,'#999999') for m in models],
        edgecolor='black',
        linewidth=0.35,
        alpha=0.88,
        error_kw={'linewidth': 0.8},
    )
    add_donor_points(ax, metric, model_to_x)
    ax.set_title(metric, fontsize=9)
    ax.set_xticks(x)
    ax.set_xticklabels(models)
    ax.tick_params(axis='x', rotation=45, labelsize=7)
    ax.grid(axis='y', alpha=0.2)
for ax in axes[len(avail):]:
    ax.axis('off')
fig.suptitle('Donor full cell-eval: bars are donor mean +- SD; points are Donor3/4/6', y=1.02)
fig.tight_layout()
fig.savefig(OUT/'selected_metrics_model_macro_bars.png', bbox_inches='tight')
plt.close(fig)

# Compact box/strip plot across donors for selected metrics.
fig,axes=plt.subplots(2,5,figsize=(17,6.2))
axes=axes.ravel()
for ax,metric in zip(axes, avail):
    series=[]
    labels=[]
    for model in MODEL_ORDER:
        vals=per_donor.loc[per_donor['model']==model, metric].dropna().to_numpy()
        if vals.size:
            series.append(vals)
            labels.append(model)
    if not series:
        ax.axis('off')
        continue
    pos=np.arange(len(series))
    bp=ax.boxplot(series, positions=pos, widths=0.45, patch_artist=True, showfliers=False)
    for patch,label in zip(bp['boxes'], labels):
        patch.set_facecolor(colors.get(label,'#999999'))
        patch.set_alpha(0.35)
        patch.set_edgecolor('black')
    for i,(label,vals) in enumerate(zip(labels,series)):
        donors=per_donor[(per_donor['model']==label) & per_donor[metric].notna()][['donor',metric]]
        for _,r in donors.iterrows():
            ax.scatter(i+donor_offsets.get(r['donor'],0), r[metric], marker=donor_markers.get(r['donor'],'o'), s=30, facecolor='white', edgecolor='black', linewidth=0.75, zorder=4)
    ax.set_title(metric, fontsize=9)
    ax.set_xticks(pos)
    ax.set_xticklabels(labels, rotation=45, ha='right', fontsize=7)
    ax.grid(axis='y', alpha=0.2)
for ax in axes[len(avail):]:
    ax.axis('off')
fig.suptitle('Donor full cell-eval: donor-level box/strip over Donor3/4/6', y=1.02)
fig.tight_layout()
fig.savefig(OUT/'selected_metrics_model_donor_boxpoints.png', bbox_inches='tight')
plt.close(fig)

# Radar / spider summaries. Values are min-max normalized so larger radius is better.
def normalize_for_radar(source: pd.DataFrame, metrics: list[tuple[str, str]], models: list[str]) -> tuple[pd.DataFrame, dict[str, tuple[float, float]]]:
    bounds: dict[str, tuple[float, float]] = {}
    sub=source[source['model'].isin(models)].copy()
    for _,metric in metrics:
        vals=pd.to_numeric(sub[metric], errors='coerce') if metric in sub else pd.Series(dtype=float)
        vals=vals.replace([np.inf, -np.inf], np.nan).dropna()
        if vals.empty:
            bounds[metric]=(np.nan, np.nan)
        else:
            bounds[metric]=(float(vals.min()), float(vals.max()))
    out=sub.copy()
    for _,metric in metrics:
        if metric not in out:
            out[metric+'_radar']=np.nan
            continue
        mn,mx=bounds[metric]
        vals=pd.to_numeric(out[metric], errors='coerce').astype(float)
        if not np.isfinite(mn) or not np.isfinite(mx) or mx == mn:
            norm=pd.Series(0.5, index=out.index)
        elif metric in LOWER_BETTER:
            norm=(mx - vals) / (mx - mn)
        else:
            norm=(vals - mn) / (mx - mn)
        out[metric+'_radar']=norm.clip(0, 1).fillna(0.0)
    return out, bounds


def draw_radar_panel(ax, data: pd.DataFrame, metrics: list[tuple[str, str]], models: list[str], title: str) -> None:
    labels=[x[0] for x in metrics]
    n=len(metrics)
    angles=np.linspace(0, 2*np.pi, n, endpoint=False).tolist()
    angles += angles[:1]
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)
    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(['0.25','0.50','0.75','1.00'], fontsize=6, color='#777777')
    ax.set_ylim(0, 1)
    for model in models:
        row=data[data['model'] == model]
        if row.empty:
            continue
        row=row.iloc[0]
        vals=[float(row.get(metric+'_radar', 0.0)) for _,metric in metrics]
        vals += vals[:1]
        ax.plot(angles, vals, color=colors.get(model, '#999999'), linewidth=1.8, marker='o', markersize=2.8, label=model)
        ax.fill(angles, vals, color=colors.get(model, '#999999'), alpha=0.08)
    ax.set_title(title, y=1.11, fontsize=10)


def plot_radar_figure(filename: str, metrics: list[tuple[str, str]], models: list[str], title: str, include_donor_panels: bool = True) -> None:
    metrics=[m for m in metrics if m[1] in metric_cols]
    if not metrics:
        return
    if include_donor_panels:
        fig,axes=plt.subplots(2,2,subplot_kw={'polar': True},figsize=(13.5,10.5))
        axes=axes.ravel()
        panel_defs=[('Overall', per_model)]
        for donor in DONOR_ORDER:
            panel_defs.append((donor, per_donor[per_donor['donor'] == donor]))
        # Use per-donor table for shared bounds across all panels.
        norm_source=per_donor[per_donor['model'].isin(models)]
        _, bounds=normalize_for_radar(norm_source, metrics, models)
        for ax,(panel,df_panel) in zip(axes, panel_defs):
            d=df_panel[df_panel['model'].isin(models)].copy()
            for _,metric in metrics:
                if metric not in d:
                    d[metric+'_radar']=np.nan
                    continue
                mn,mx=bounds[metric]
                vals=pd.to_numeric(d[metric], errors='coerce').astype(float)
                if not np.isfinite(mn) or not np.isfinite(mx) or mx == mn:
                    norm=pd.Series(0.5, index=d.index)
                elif metric in LOWER_BETTER:
                    norm=(mx - vals) / (mx - mn)
                else:
                    norm=(vals - mn) / (mx - mn)
                d[metric+'_radar']=norm.clip(0, 1).fillna(0.0)
            draw_radar_panel(ax, d, metrics, models, panel)
        handles,labels=axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5,1.02), ncol=min(len(models), 4), fontsize=9, frameon=True)
        fig.suptitle(title, y=0.965, fontsize=13)
        fig.tight_layout(rect=[0,0,1,0.94])
    else:
        fig,ax=plt.subplots(1,1,subplot_kw={'polar': True},figsize=(8.5,7.5))
        d,bounds=normalize_for_radar(per_model, metrics, models)
        draw_radar_panel(ax, d, metrics, models, title)
        handles,labels=ax.get_legend_handles_labels()
        fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5,1.02), ncol=min(len(models), 4), fontsize=9, frameon=True)
        fig.tight_layout(rect=[0,0,1,0.94])
    fig.savefig(OUT/filename, bbox_inches='tight')
    plt.close(fig)


HVG_MODELS=['ST_HVG','CellFlow','PerturbDiff','Baseline_perturbation_mean','Baseline_context_mean']
NATIVE_REFERENCE_MODELS=['ST_HVG','ST_SE','CellFlow','PerturbDiff','Baseline_perturbation_mean','Baseline_context_mean']
ALL_SHARED_MODELS=MODEL_ORDER
STACK_CUSTOM_REFERENCE_MODELS=['ST_HVG','ST_SE','CellFlow','PerturbDiff','Stack','Baseline_perturbation_mean','Baseline_context_mean']
plot_radar_figure(
    'radar_hvg2000_core_by_donor.png',
    RADAR_CORE,
    HVG_MODELS,
    'HVG2000 donor full cell-eval radar; normalized within HVG2000 models',
    include_donor_panels=True,
)
plot_radar_figure(
    'radar_native_reference_core_by_donor_no_stack.png',
    RADAR_CORE,
    NATIVE_REFERENCE_MODELS,
    'Native reference radar; ST_SE is protein-coding/native, others mostly HVG2000',
    include_donor_panels=True,
)
plot_radar_figure(
    'radar_reference_with_stack_custom_by_donor.png',
    RADAR_STACK_CUSTOM,
    STACK_CUSTOM_REFERENCE_MODELS,
    'Reference radar with Stack custom protein-coding metrics; not native cell-eval only',
    include_donor_panels=True,
)

# Per donor line/dot plots.
donor_metrics=['pearson_delta','overlap_at_N','overlap_at_100','pr_auc','roc_auc','discrimination_score_cosine','mae']
donor_metrics=[m for m in donor_metrics if m in metric_cols]
fig,axes=plt.subplots(2,4,figsize=(16,7))
axes=axes.ravel()
for ax,metric in zip(axes, donor_metrics):
    for model in MODEL_ORDER:
        d=per_donor[per_donor['model']==model]
        if d.empty or d[metric].notna().sum()==0:
            continue
        d=d.set_index('donor').reindex(DONOR_ORDER).reset_index()
        ax.plot(DONOR_ORDER, d[metric], marker='o', label=model, color=colors.get(model), linewidth=1.8)
    ax.set_title(metric)
    ax.grid(alpha=0.25)
    ax.tick_params(axis='x', rotation=25)
for ax in axes[len(donor_metrics):]:
    ax.axis('off')
handles,labels=axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc='center left', bbox_to_anchor=(1.0,0.5), fontsize=8)
fig.suptitle('Donor full cell-eval: per-donor macro means', y=1.02)
fig.tight_layout()
fig.savefig(OUT/'selected_metrics_by_donor_lines.png', bbox_inches='tight')
plt.close(fig)

# Heatmaps by groups. normalize each metric to 0..1 for visual; lower metrics inverted.
def plot_heatmap(group_name, metrics):
    metrics=[m for m in metrics if m in metric_cols and per_model[m].notna().sum()>=2]
    if not metrics: return
    mat=per_model.set_index('model').reindex(MODEL_ORDER)[metrics]
    norm=mat.copy()
    for m in metrics:
        s=mat[m]
        mn=s.min(skipna=True); mx=s.max(skipna=True)
        if pd.isna(mn) or pd.isna(mx) or mx==mn:
            norm[m]=np.nan
        elif m in LOWER_BETTER:
            norm[m]=(mx-s)/(mx-mn)
        else:
            norm[m]=(s-mn)/(mx-mn)
    fig,ax=plt.subplots(figsize=(max(8,0.42*len(metrics)+3),3.6))
    im=ax.imshow(norm.values, aspect='auto', cmap='viridis', vmin=0, vmax=1)
    ax.set_xticks(range(len(metrics)))
    ax.set_xticklabels(metrics, rotation=45, ha='right', fontsize=8)
    ax.set_yticks(range(len(MODEL_ORDER)))
    ax.set_yticklabels(MODEL_ORDER, fontsize=8)
    ax.set_title(f'{group_name}: normalized model comparison (higher color = better within metric)')
    for i in range(norm.shape[0]):
        for j in range(norm.shape[1]):
            val=mat.iloc[i,j]
            if pd.notna(val):
                ax.text(j,i,f'{val:.3g}',ha='center',va='center',fontsize=6,color='white' if (pd.notna(norm.iloc[i,j]) and norm.iloc[i,j]<0.45) else 'black')
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    fig.tight_layout()
    fig.savefig(OUT/f'heatmap_{group_name}.png', bbox_inches='tight')
    plt.close(fig)

for name,metrics in METRIC_GROUPS.items():
    plot_heatmap(name, metrics)

# Donor x model heatmap for selected metric.
for metric in ['pearson_delta','overlap_at_N','pr_auc','discrimination_score_cosine','mae']:
    if metric not in metric_cols: continue
    mat=per_donor.pivot(index='model', columns='donor', values=metric).reindex(MODEL_ORDER)[DONOR_ORDER]
    fig,ax=plt.subplots(figsize=(4.8,3.8))
    im=ax.imshow(mat.values, aspect='auto', cmap='magma_r' if metric in LOWER_BETTER else 'magma')
    ax.set_xticks(range(len(DONOR_ORDER))); ax.set_xticklabels(DONOR_ORDER)
    ax.set_yticks(range(len(MODEL_ORDER))); ax.set_yticklabels(MODEL_ORDER, fontsize=8)
    ax.set_title(metric + ' by donor')
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val=mat.iloc[i,j]
            if pd.notna(val): ax.text(j,i,f'{val:.3g}',ha='center',va='center',fontsize=7,color='white')
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    fig.tight_layout()
    fig.savefig(OUT/f'heatmap_by_donor_{metric}.png', bbox_inches='tight')
    plt.close(fig)

# Cytokine-level comparison across models. Each value is macro-averaged over donors.
per_cytokine=all_df.groupby(['model','perturbation'], dropna=False)[metric_cols].mean(numeric_only=True).reset_index()
per_cytokine.to_csv(OUT/'donor_full_cell_eval_per_model_cytokine_macro_mean.csv', index=False)

def plot_cytokine_metric_heatmap(metric: str, models: list[str], top_n: int = 35) -> None:
    if metric not in per_cytokine.columns:
        return
    mat=per_cytokine[per_cytokine['model'].isin(models)].pivot(index='model', columns='perturbation', values=metric)
    mat=mat.reindex(models)
    usable=mat.loc[:, mat.notna().sum(axis=0) >= max(2, min(3, len(models)))]
    if usable.empty:
        return
    variation=usable.std(axis=0, skipna=True).sort_values(ascending=False)
    selected=variation.head(top_n).index.tolist()
    plot_mat=usable[selected]
    fig,ax=plt.subplots(figsize=(max(11, 0.28*len(selected)+4), 4.5))
    cmap='magma_r' if metric in LOWER_BETTER else 'magma'
    im=ax.imshow(plot_mat.values, aspect='auto', cmap=cmap)
    ax.set_title(f'Cytokine-level model comparison: {metric} (top {len(selected)} variable cytokines)')
    ax.set_xticks(range(len(selected)))
    ax.set_xticklabels(selected, rotation=65, ha='right', fontsize=7)
    ax.set_yticks(range(len(models)))
    ax.set_yticklabels(models, fontsize=8)
    for i in range(plot_mat.shape[0]):
        for j in range(plot_mat.shape[1]):
            val=plot_mat.iloc[i,j]
            if pd.notna(val):
                ax.text(j, i, f'{val:.2g}', ha='center', va='center', fontsize=5.5, color='white')
    fig.colorbar(im, ax=ax, fraction=0.018, pad=0.015)
    fig.tight_layout()
    fig.savefig(OUT/f'cytokine_model_heatmap_{metric}_topvar.png', bbox_inches='tight')
    plt.close(fig)


def cytokine_difficulty_table(models: list[str]) -> pd.DataFrame:
    metrics=[m for m in ['pearson_delta','overlap_at_N','overlap_at_100','pr_auc','roc_auc','discrimination_score_l1','mae'] if m in metric_cols]
    sub=per_cytokine[per_cytokine['model'].isin(models)].copy()
    rows=[]
    for cytokine,grp in sub.groupby('perturbation'):
        row={'perturbation': cytokine, 'n_models': int(grp['model'].nunique())}
        for metric in metrics:
            row[f'{metric}_mean']=float(grp[metric].mean(skipna=True))
            row[f'{metric}_std_across_models']=float(grp[metric].std(skipna=True))
        # Composite only for ranking hard/easy cytokines. Higher is easier.
        scores=[]
        for metric in metrics:
            vals=sub[metric].dropna()
            if vals.empty or vals.max() == vals.min() or pd.isna(row[f'{metric}_mean']):
                continue
            if metric in LOWER_BETTER:
                scores.append((vals.max() - row[f'{metric}_mean']) / (vals.max() - vals.min()))
            else:
                scores.append((row[f'{metric}_mean'] - vals.min()) / (vals.max() - vals.min()))
        row['composite_ease_score']=float(np.mean(scores)) if scores else np.nan
        rows.append(row)
    out=pd.DataFrame(rows).sort_values('composite_ease_score')
    return out


CYTOKINE_HVG_MODELS=['ST_HVG','CellFlow','PerturbDiff','Baseline_perturbation_mean','Baseline_context_mean']
CYTOKINE_REFERENCE_MODELS=['ST_HVG','ST_SE','CellFlow','PerturbDiff','Stack','Baseline_perturbation_mean','Baseline_context_mean']
for metric in ['pearson_delta','overlap_at_N','overlap_at_100','pr_auc','roc_auc','mae','discrimination_score_l1']:
    plot_cytokine_metric_heatmap(metric, CYTOKINE_REFERENCE_MODELS)

cyto_hvg=cytokine_difficulty_table(CYTOKINE_HVG_MODELS)
cyto_ref=cytokine_difficulty_table(CYTOKINE_REFERENCE_MODELS)
cyto_hvg.to_csv(OUT/'cytokine_difficulty_hvg2000_models.csv', index=False)
cyto_ref.to_csv(OUT/'cytokine_difficulty_reference_models.csv', index=False)

def plot_cytokine_difficulty_bar(df: pd.DataFrame, filename: str, title: str, n: int = 20) -> None:
    if df.empty or 'composite_ease_score' not in df:
        return
    hard=df.head(n).copy()
    easy=df.tail(n).copy()
    hard['group']='hard'
    easy['group']='easy'
    plot_df=pd.concat([hard, easy], ignore_index=True)
    fig,ax=plt.subplots(figsize=(12, 4.8))
    labels=plot_df['perturbation'].astype(str).tolist()
    vals=plot_df['composite_ease_score'].to_numpy()
    bar_colors=['#b44e4e' if g=='hard' else '#3b7f5f' for g in plot_df['group']]
    ax.bar(range(len(plot_df)), vals, color=bar_colors, alpha=0.85)
    ax.set_xticks(range(len(plot_df)))
    ax.set_xticklabels(labels, rotation=65, ha='right', fontsize=7)
    ax.set_ylabel('composite ease score, normalized')
    ax.set_title(title)
    ax.grid(axis='y', alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT/filename, bbox_inches='tight')
    plt.close(fig)

plot_cytokine_difficulty_bar(cyto_hvg, 'cytokine_hard_easy_hvg2000_models.png', 'Hard/easy cytokines across HVG2000 models')
plot_cytokine_difficulty_bar(cyto_ref, 'cytokine_hard_easy_reference_models.png', 'Hard/easy cytokines across all reference models')

# Markdown report.
def fmt(x):
    if pd.isna(x): return 'NA'
    return f'{x:.4g}'

report=[]
report.append('# Parse-PBMC donor full Cell-Eval 阶段性比较报告\n')
report.append('生成时间：2026-08-14\n')
report.append('## 数据来源\n')
report.append('| model | directory | rows | available columns |\n|---|---|---:|---|')
for m in manifest:
    cols=m['columns'].split(',') if m['columns'] else []
    report.append(f"| {m['model']} | `{m['root']}` | {m['n_rows']} | {len(cols)} cols |")
report.append('\n## 可比性说明\n')
report.append('- donor 任务均按 Donor3/Donor4/Donor6 拆分，每个 donor 下 90 个 cytokine/perturbation 条目；主要汇总采用 donor x cytokine macro mean。')
report.append('- 聚合柱状图使用 3 个 donor 的 donor-level macro mean；柱高为 donor 均值，error bar 为 donor 间 SD，离散点为 Donor3/Donor4/Donor6。')
report.append('- Stack 的原始 cell-eval 输出是 minimal profile；本报告额外读取 `/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval_by_donor/donor_metric_summary`，将其中可映射的 protein-coding custom 指标补入汇总。')
report.append('- Stack 补充列不是原生 full cell-eval 输出；涉及这些列的图和表应作为 custom/native reference 解读，不应与其他模型的原生 full cell-eval 直接混为同一统计来源。')
report.append('- ST+SE 和 Stack 均属于 protein-coding/native-space 结果；ST_HVG、CellFlow、PerturbDiff 和两个 baseline 是 HVG2000 口径。')
report.append('- 因此 DEG overlap/precision/PR-AUC 等强依赖 gene universe 的指标不能把 protein-coding 与 HVG2000 结果直接当作严格公平比较；global error/score 可作为阶段性参考，但最终主表应补 common-HVG 或 common-gene-space 结果。')
report.append('- 更严格的跨模型结论应补充 common-HVG cell-eval 或使用已有 Cell-Eval+ common gene space 扩展指标。\n')
report.append('## Model macro mean 摘要\n')
show_cols=[c for c in ['pearson_delta','mae','mse_delta','overlap_at_N','overlap_at_100','precision_at_100','de_direction_match','pr_auc','roc_auc','discrimination_score_l1','discrimination_score_cosine'] if c in per_model.columns]
report.append('| model | ' + ' | '.join(show_cols) + ' |')
report.append('|---|' + '|'.join(['---:']*len(show_cols)) + '|')
pm=per_model.set_index('model').reindex(MODEL_ORDER)
for model,row in pm.iterrows():
    report.append('| ' + model + ' | ' + ' | '.join(fmt(row[c]) for c in show_cols) + ' |')
report.append('\n## 主要观察\n')
# Determine best models for selected metrics among available.
for metric in ['pearson_delta','mae','overlap_at_N','overlap_at_100','pr_auc','roc_auc','discrimination_score_cosine','discrimination_score_l1']:
    if metric not in per_model.columns: continue
    vals=per_model[['model',metric]].dropna()
    if vals.empty: continue
    if metric in LOWER_BETTER:
        best=vals.loc[vals[metric].idxmin()]
        report.append(f'- `{metric}`：最低/最好为 **{best.model}** ({best[metric]:.4g})。')
    else:
        best=vals.loc[vals[metric].idxmax()]
        report.append(f'- `{metric}`：最高/最好为 **{best.model}** ({best[metric]:.4g})。')
report.append('- Donor-specific 表现见 `selected_metrics_by_donor_lines.png`、`selected_metrics_model_donor_boxpoints.png` 和 `heatmap_by_donor_*.png`。')
report.append('- DEG 类指标需要同时参考 `de_nsig_counts_real/pred`；如果 gene space 不一致，不能只按 overlap 数值排序。\n')

report.append('## Donor-specific 观察\n')
report.append('| model | donor pattern |')
report.append('|---|---|')
report.append('| ST_HVG | Donor6 最强：`pearson_delta=0.419`, `overlap_at_N=0.447`, `pr_auc=0.523`；Donor3 相对最难。 |')
report.append('| ST_SE | 三个 donor 整体都强；Donor6 的 DEG recovery/PR-AUC 最高，但 `discrimination_score_cosine` 低于 Donor3/4。 |')
report.append('| CellFlow | Donor6 的 `pearson_delta` 明显高于 Donor3/4，但 `overlap_at_N` 在 Donor4 更高；整体 PR/ROC 低于 State。 |')
report.append('| PerturbDiff | Donor4 的 `pearson_delta` 和 discrimination 最好；Donor6 的 PR-AUC 略高。 |')
report.append('| Stack | 补入 custom protein-coding 指标后，`pr_auc=0.515`, `roc_auc=0.665`, `de_direction_match=0.639`；这些指标来自 Stack 自算 summary，需作为 custom/native reference 解读。 |')
report.append('| Baseline_perturbation_mean | `overlap_at_N` 三个 donor 接近，但 error 明显高于 State/CellFlow；Donor4 MAE 最大。 |')
report.append('| Baseline_context_mean | MAE 很低但不代表 perturbation response 好；`pearson_delta` 缺失/未定义，discrimination 接近随机或弱水平。 |\n')

if 'de_nsig_counts_real' in per_model.columns:
    report.append('## Gene-space / DEG 指标风险\n')
    report.append('ST+SE 和 Stack 是 protein-coding/native-space 结果；Stack 的补充指标来自 custom summary，ST+SE/Stack 的 `de_nsig_counts_real` 明显高于 HVG2000 模型，说明 gene universe 不同：\n')
    report.append('| model | mean real significant DE genes | mean predicted significant DE genes |')
    report.append('|---|---:|---:|')
    pm_counts=per_model.set_index('model').reindex(MODEL_ORDER)
    for model,row in pm_counts.iterrows():
        report.append(f"| {model} | {fmt(row.get('de_nsig_counts_real', np.nan))} | {fmt(row.get('de_nsig_counts_pred', np.nan))} |")
    report.append('\n因此当前阶段可以把 ST+SE/Stack 视为 native-space reference，但若要严格比较 DEG overlap/precision/PR-AUC，需要重新限制到 common 2000 HVG 或在报告中单独标注 native-space。\n')

report.append('## 图形汇总\n')
report.append('### 雷达图说明\n')
report.append('- 雷达图所有轴都做了 min-max 归一化，越外侧越好。')
report.append('- `MAE` / `MSEΔ` 属于越低越好的指标，绘图时已经反向归一化。')
report.append('- `radar_hvg2000_core_by_donor.png` 是主要公平比较图，只包含 HVG2000 口径模型。')
report.append('- `radar_native_reference_core_by_donor_no_stack.png` 加入 ST+SE 作为 protein-coding/native reference，但 DEG 轴不应和 HVG2000 严格等价比较。')
report.append('- `radar_reference_with_stack_custom_by_donor.png` 使用 Stack 补充目录中的 custom protein-coding 指标补齐更多轴，只作为 reference，不作为纯 cell-eval 主图。\n')
embedded_figures = [
    ('HVG2000 core radar by donor', 'radar_hvg2000_core_by_donor.png'),
    ('Native reference radar by donor', 'radar_native_reference_core_by_donor_no_stack.png'),
    ('Reference radar with Stack custom metrics', 'radar_reference_with_stack_custom_by_donor.png'),
    ('Selected metrics bars with donor points', 'selected_metrics_model_macro_bars.png'),
    ('Selected metrics donor-level box/strip', 'selected_metrics_model_donor_boxpoints.png'),
    ('Selected metrics by donor lines', 'selected_metrics_by_donor_lines.png'),
    ('Cytokine heatmap: pearson delta', 'cytokine_model_heatmap_pearson_delta_topvar.png'),
    ('Cytokine heatmap: overlap at N', 'cytokine_model_heatmap_overlap_at_N_topvar.png'),
    ('Cytokine heatmap: PR AUC', 'cytokine_model_heatmap_pr_auc_topvar.png'),
    ('Cytokine hard/easy HVG2000', 'cytokine_hard_easy_hvg2000_models.png'),
    ('Cytokine hard/easy reference', 'cytokine_hard_easy_reference_models.png'),
    ('Global metric heatmap', 'heatmap_global.png'),
    ('DE overlap heatmap', 'heatmap_deg_overlap.png'),
    ('DE statistic heatmap', 'heatmap_deg_stat.png'),
]
for title, fn in embedded_figures:
    report.append(f'### {title}\n')
    report.append(f'![{title}]({fn})\n')

report.append('## 输出图表\n')
deprecated_figure_patterns=('shared_three_metrics',)
for fn in sorted(OUT.glob('*.png')):
    if any(pattern in fn.name for pattern in deprecated_figure_patterns):
        continue
    report.append(f'- `{fn.name}`')
report.append('\n## 输出表格\n')
for fn in sorted(OUT.glob('*.csv')):
    report.append(f'- `{fn.name}`')
(OUT/'parse_pbmc_donor_full_cell_eval_stage_report_zh.md').write_text('\n'.join(report))
print('Wrote', OUT)
print('Rows', len(all_df), 'metrics', len(metric_cols))
print(per_model[['model']+[c for c in show_cols if c in per_model.columns]].round(4).to_string(index=False))
