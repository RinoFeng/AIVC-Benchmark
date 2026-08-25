#!/usr/bin/env python
from pathlib import Path
import pandas as pd
import numpy as np

OUTDIR = Path('/data/zyfeng/State/results/summary/parse_pbmc_nonstack_metrics_comparison_20260818')
FIGDIR = OUTDIR / 'figures'
MODEL_ORDER = ['Context mean', 'Perturbation mean', 'CellFlow', 'PerturbDiff', 'ST+HVG', 'ST+SE native']
MAIN = ['discrimination_score_cosine','pearson_delta','spearman_delta','delta_cosine_similarity','abs_log2_delta_norm_ratio','overlap_at_100','signed_recovery_at_100','recovery_at_N_real','energy_distance_pca','mmd_rbf_pca','covariance_corr_pca']
META = {
 'discrimination_score_cosine': ('Perturbation identity','PDS cos','high'),
 'pearson_delta': ('Global effect','Pearson delta','high'),
 'spearman_delta': ('Global effect','Spearman delta','high'),
 'delta_cosine_similarity': ('Global effect','Delta cosine','high'),
 'abs_log2_delta_norm_ratio': ('Global effect','|log2 norm ratio|','low'),
 'overlap_at_100': ('DEG recovery','Overlap@100','high'),
 'signed_recovery_at_100': ('DEG recovery','Signed recovery@100','high'),
 'recovery_at_N_real': ('DEG recovery','Recovery@Nreal','high'),
 'energy_distance_pca': ('Distribution recovery','Energy PCA','low'),
 'mmd_rbf_pca': ('Distribution recovery','MMD PCA','low'),
 'covariance_corr_pca': ('Distribution recovery','Covariance corr PCA','high'),
}

def model_key(x):
    return MODEL_ORDER.index(x) if x in MODEL_ORDER else 99

def table_to_md(df, max_rows=30):
    if df.empty:
        return '无可用数据。'
    sub = df.head(max_rows).copy()
    fmt = sub.copy()
    for c in fmt.columns:
        if pd.api.types.is_numeric_dtype(fmt[c]):
            fmt[c] = fmt[c].map(lambda x: '' if pd.isna(x) else f'{x:.4f}')
        else:
            fmt[c] = fmt[c].map(lambda x: '' if pd.isna(x) else str(x))
    headers = [str(c) for c in fmt.columns]
    rows = fmt.astype(str).values.tolist()
    widths = [len(h) for h in headers]
    for row in rows:
        widths = [max(w, len(v)) for w, v in zip(widths, row)]
    def line(vals): return '| ' + ' | '.join(str(v).ljust(w) for v,w in zip(vals,widths)) + ' |'
    sep = '| ' + ' | '.join('-'*w for w in widths) + ' |'
    return '\n'.join([line(headers), sep] + [line(r) for r in rows])

def best_model_table(summary):
    rows=[]
    sub=summary[(summary.gene_space=='hvg2000') & summary.metric.isin(MAIN)]
    for (task, metric), d in sub.groupby(['task','metric']):
        direction = META.get(metric, ('','', 'high'))[2]
        d=d.dropna(subset=['mean'])
        if d.empty: continue
        idx = d['mean'].idxmin() if direction=='low' else d['mean'].idxmax()
        r=d.loc[idx]
        rows.append({'task':task,'layer':META.get(metric, ('','', ''))[0],'metric':metric,'best_model':r['model'],'best_value':r['mean']})
    out=pd.DataFrame(rows)
    if not out.empty:
        out['metric_order']=out.metric.map(lambda m: MAIN.index(m) if m in MAIN else 999)
        out=out.sort_values(['task','metric_order']).drop(columns='metric_order')
    return out

def compact_wide(wide):
    cols=['task','model']+[c for c in MAIN if c in wide.columns]
    out=wide[cols].copy()
    out['model_order']=out.model.map(model_key)
    return out.sort_values(['task','model_order']).drop(columns='model_order')

summary=pd.read_csv(OUTDIR/'metric_task_model_context_macro_summary.csv')
wide=summary[(summary.gene_space=='hvg2000') & (summary.metric.isin(MAIN))].pivot_table(
    index=['task','model'], columns='metric', values='mean', aggfunc='mean'
).reset_index()
wide.to_csv(OUTDIR/'main_hvg2000_task_model_summary_wide.csv', index=False)
long=pd.read_csv(OUTDIR/'metric_long_preferred_nonstack.csv', usecols=['task','model','heldout','cytokine','gene_space','metric','value'])
coverage=pd.read_csv(OUTDIR/'metric_long_all_nonstack.csv', usecols=['task','model','gene_space','metric_source','value']).groupby(['task','model','gene_space','metric_source'], as_index=False).size().rename(columns={'size':'n_values'})
coverage['model_order']=coverage.model.map(model_key)
coverage=coverage.sort_values(['task','gene_space','model_order','metric_source']).drop(columns='model_order')
best=best_model_table(summary)
wide_compact=compact_wide(wide)
best.to_csv(OUTDIR/'main_hvg2000_best_model_by_metric.csv', index=False)

# Heterogeneity summaries.
het_rows=[]
for task in ['donor','celltype']:
    for metric in ['pearson_delta','delta_cosine_similarity','energy_distance_pca','covariance_corr_pca']:
        d=long[(long.task==task)&(long.gene_space=='hvg2000')&(long.metric==metric)]
        if d.empty: continue
        ctx=d.groupby(['model','heldout'])['value'].mean().reset_index()
        for model, dm in ctx.groupby('model'):
            het_rows.append({'task':task,'model':model,'metric':metric,'heldout_range':dm.value.max()-dm.value.min(),'heldout_sd':dm.value.std(),'n_heldout':dm.heldout.nunique()})
het=pd.DataFrame(het_rows)
het.to_csv(OUTDIR/'heldout_heterogeneity_spread_summary.csv', index=False)

corr_path=OUTDIR/'cytokine_strength_metric_spearman_correlations.csv'
corr=pd.read_csv(corr_path) if corr_path.exists() else pd.DataFrame()

md=[]
md.append('# Parse-PBMC 非 Stack 模型指标阶段性比较\n')
md.append('生成时间：2026-08-18\n')
md.append('## 数据范围与可比性\n')
md.append('本报告整理目前已完成的 donor 和 celltype 非 Stack 模型结果。主比较限定在 `hvg2000` common gene space：`ST+HVG`、`CellFlow`、`PerturbDiff`、`Perturbation mean`、`Context mean`。`ST+SE native` donor 的 Cell-Eval+ 是 full/protein native space，只能作为补充，不进入 hvg2000 主雷达图和主排名。\n')
md.append('同一指标若同时有 Cell-Eval 与 Cell-Eval+，优先使用 Cell-Eval+ 的修订口径；`discrimination_score_cosine`、经典 `overlap/precision/pr_auc/roc_auc` 等仍来自 Cell-Eval 原生输出。\n')
md.append('## 指标层次\n')
md.append('- Perturbation identity：`discrimination_score_cosine`，衡量预测响应在真实 perturbation response 库中能否找回正确扰动。\n')
md.append('- Global effect：`pearson_delta`、`spearman_delta`、`delta_cosine_similarity`、`abs_log2_delta_norm_ratio`，分别看 delta 的线性、排序、方向和强度缩放误差。\n')
md.append('- DEG recovery：`overlap_at_100`、`signed_recovery_at_100`、`recovery_at_N_real`，分别看 top DEG 找回、方向正确找回、按真实 DEG 数自适应找回。\n')
md.append('- Distribution recovery：`energy_distance_pca`、`mmd_rbf_pca`、`covariance_corr_pca`，看 frozen PCA 空间中单细胞分布距离和协方差结构一致性。\n')
md.append('## 覆盖情况\n')
md.append(table_to_md(coverage, 40)+'\n')
md.append('## hvg2000 主指标汇总\n')
md.append(table_to_md(wide_compact, 20)+'\n')
md.append('## 每个指标当前最优模型\n')
md.append(table_to_md(best, 30)+'\n')
md.append('## Held-out 异质性摘要\n')
md.append(table_to_md(het.sort_values(['task','metric','heldout_sd'], ascending=[True,True,False]), 30)+'\n')
if not corr.empty:
    md.append('## Cytokine response 强度相关性\n')
    md.append('`delta_norm_real` 用作 cytokine/context response strength。正相关表示强 response 条件下该指标数值更高；对 distance 类指标，正相关不一定是好事，可能表示强 response 更难恢复完整分布。\n')
    md.append(table_to_md(corr.sort_values(['task','metric','model']), 40)+'\n')
md.append('## 图形\n')
for fig in sorted(FIGDIR.glob('*.png')):
    rel=fig.relative_to(OUTDIR).as_posix()
    md.append(f'![{fig.stem}]({rel})\n')
md.append('## 阶段性结论\n')
md.append('- `hvg2000` 主比较中，donor 与 celltype 应分开解释；donor 主要检验 unseen donor 泛化，celltype 主要检验跨细胞类型结构迁移，后者通常更受 celltype composition 和 response strength 影响。\n')
md.append('- 如果一个模型在 `pearson_delta/delta_cosine` 较好但 `energy_distance_pca/MMD` 较差，说明平均响应方向较准，但单细胞分布形状没有恢复好。\n')
md.append('- 如果 `overlap_at_100` 较好而 `signed_recovery_at_100` 不高，说明找回了部分高效应基因，但方向恢复仍存在问题。\n')
md.append('- 不建议把 `ST+SE native` 和 hvg2000 模型直接放在同一排名里；需要等 ST+SE 提取到 hvg2000 后再做严格横向比较。\n')
md.append('- Cytokine 强度图用于判断强 response 是否更容易被模型捕捉；若 distance 随强度升高而升高，说明强扰动虽然信号明显，但细胞分布重塑更难。\n')

(OUTDIR/'parse_pbmc_nonstack_metric_stage_report_zh.md').write_text('\n'.join(md), encoding='utf-8')
print(OUTDIR/'parse_pbmc_nonstack_metric_stage_report_zh.md')
