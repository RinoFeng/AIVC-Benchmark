"""Steps 1-2: reuse all frozen PBMC predictions; no training or selection by test."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import ROOT, V2, cosine, mean_rmse, log, write_json

out = ROOT / 'steps123'
out.mkdir(exist_ok=True)
shared = V2 / 'PBMC/shared'
obs = pd.read_csv(shared / 'obs.tsv', sep='\t', index_col=0)
Y = np.load(shared / 'expression.npy', mmap_mode='r')
c = json.loads((shared / 'READY.json').read_text())
records, profiles = [], {}
status = pd.read_csv(V2 / 'report/status.csv')
for s in status[status.dataset == 'PBMC'].itertuples(index=False):
    if s.model == 'CellFlow' and s.budget != 'selected500k':
        continue
    from pathlib import Path
    run = Path(s.directory)
    assert (run / 'EVAL_COMPLETE.json').exists()
    tr = np.load(shared / s.fold / 'indices.npz')['train']
    manifest = pd.read_csv(run / 'prediction_manifest.csv')
    for row in manifest.itertuples(index=False):
        z = np.load(run / row.file)
        pair, context = row.pair, row.context
        B = next(v for v in pair.split('+') if v != 'IFNb')
        ids = {condition: (np.arange(len(obs)) if condition == pair else tr)[
            (obs.iloc[np.arange(len(obs)) if condition == pair else tr].context == context) &
            (obs.iloc[np.arange(len(obs)) if condition == pair else tr].condition == condition)]
            for condition in ['Nostimulation', 'IFNb', B, pair]}
        n = {k: len(v) for k, v in ids.items()}
        if min(n.values()) == 0:
            records.append(dict(model=s.model, task='singles' if s.fold == 'singles' else 'LOCO',
                pair=pair, context=context, representation='sampled', coverage='missing_arm'))
            continue
        mu = {k: Y[v].mean(0) for k, v in ids.items()}
        inc = mu[pair] - mu['IFNb']
        db = mu[B] - mu['Nostimulation']
        ir = inc - db
        idx = ids[pair][0]
        variants = ['sampled', 'conditional_mean'] if s.model == 'CODEX' else ['sampled']
        for variant in variants:
            suffix = '' if variant == 'sampled' else '__conditional_mean'
            pred = {k: z[k + suffix].mean(0) for k in ['IFNb', B, pair]}
            pi = pred[pair] - pred['IFNb']
            pir = pi - pred[B] + Y[z['control_rows']].mean(0)
            rec = dict(model=s.model, task='singles' if s.fold == 'singles' else 'LOCO', fold=s.fold,
                representation=variant, pair=pair, context=context, donor=obs.iloc[idx].donor,
                day=obs.iloc[idx].day, cell_type=obs.iloc[idx].cell_type,
                n_control=n['Nostimulation'], n_A=n['IFNb'], n_B=n[B], n_AB=n[pair],
                coverage='four_arms_ge20' if min(n.values()) >= 20 else 'low_cell',
                increment_rmse=mean_rmse(pi, inc), increment_cosine=cosine(pi, inc),
                zero_increment_rmse=mean_rmse(np.zeros_like(inc), inc), additive_increment_rmse=mean_rmse(db, inc),
                increment_norm_true=float(np.linalg.norm(inc)), increment_norm_pred=float(np.linalg.norm(pi)),
                interaction_rmse=mean_rmse(pir, ir), zero_interaction_rmse=mean_rmse(np.zeros_like(ir), ir),
                interaction_cosine=cosine(pir, ir),
                A_prediction_rmse=mean_rmse(pred['IFNb'], mu['IFNb']),
                AB_prediction_rmse=mean_rmse(pred[pair], mu[pair]))
            rec['gain_vs_ignore_B'] = rec['zero_increment_rmse'] - rec['increment_rmse']
            rec['gain_vs_additive_increment'] = rec['additive_increment_rmse'] - rec['increment_rmse']
            rec['interaction_gain'] = rec['zero_interaction_rmse'] - rec['interaction_rmse']
            for label, score in [('response_top100', np.abs(mu[pair]-mu['Nostimulation'])), ('increment_top100', np.abs(inc)), ('interaction_top100', np.abs(ir))]:
                top = np.argsort(-score, kind='stable')[:100]
                rec[label + '_increment_rmse'] = mean_rmse(pi[top], inc[top])
                rec[label + '_zero_rmse'] = mean_rmse(np.zeros(100), inc[top])
                valid = top[np.abs(inc[top]) > 1e-8]
                rec[label + '_sign_agreement'] = float((np.sign(pi[valid]) == np.sign(inc[valid])).mean()) if len(valid) else np.nan
            records.append(rec)
            key = '|'.join([s.model, rec['task'], variant, pair, context])
            profiles[key] = np.stack([inc, pi, db, ir, pir]).astype('float32')
    log(f'Analyzed {s.model}/{s.fold}')
frame = pd.DataFrame(records)
frame.to_csv(out / 'increment_all_groups.csv', index=False)
np.savez_compressed(out / 'gene_profiles.npz', **profiles)
main = frame[frame.coverage == 'four_arms_ge20']
keys = ['model', 'task', 'representation']
metrics = [x for x in frame.select_dtypes('number').columns if x not in ['day', 'n_control', 'n_A', 'n_B', 'n_AB']]
levels = main.groupby(keys + ['pair', 'donor', 'day'])[metrics].mean()
levels = levels.groupby(keys + ['pair', 'donor']).mean()
levels.reset_index().to_csv(out / 'increment_by_donor.csv', index=False)
pair = levels.groupby(keys + ['pair']).mean().reset_index()
pair.to_csv(out / 'increment_by_pair.csv', index=False)
macro = pair.groupby(keys)[metrics].mean().reset_index()
macro.to_csv(out / 'increment_macro.csv', index=False)
main.groupby(keys + ['cell_type'])[metrics].mean().reset_index().to_csv(out / 'increment_by_celltype.csv', index=False)
main.groupby(keys + ['day'])[metrics].mean().reset_index().to_csv(out / 'increment_by_day.csv', index=False)
plot = main[main.representation == 'sampled'].copy()
plot['label'] = plot.model + ' ' + plot.task
mat = plot.pivot(index=['pair', 'context'], columns='label', values='gain_vs_ignore_B')
fig, ax = plt.subplots(figsize=(10, 17), layout='constrained')
limit = float(np.nanquantile(np.abs(mat.to_numpy()), .98))
im = ax.imshow(mat, aspect='auto', cmap='RdBu', vmin=-limit, vmax=limit)
ax.set_xticks(range(len(mat.columns)), mat.columns, rotation=25, ha='right', fontsize=12)
ax.set_yticks(range(len(mat)), [f'{p} / {ctx}' for p, ctx in mat.index], fontsize=8)
ax.set_title('Second-factor increment: RMSE gain over ignoring B', fontsize=15)
fig.colorbar(im, ax=ax, label='Positive = better than zero increment', shrink=.5)
fig.savefig(out / 'increment_context_heatmap.png', dpi=180)
fig.savefig(out / 'increment_context_heatmap.pdf')
plt.close(fig)
fig, axes = plt.subplots(2, 3, figsize=(15, 9), layout='constrained')
for ax, (label, group) in zip(axes.flat, pair[pair.representation == 'sampled'].groupby(['model', 'task'], sort=True)):
    x = np.arange(len(group));w=.25
    for j, col in enumerate(['increment_rmse','zero_increment_rmse','additive_increment_rmse']):
        ax.bar(x+j*w, group[col], w, label=col.replace('_increment_rmse','').replace('_rmse',''))
    ax.set_xticks(x+w, group.pair, rotation=20, ha='right')
    ax.set_title(' '.join(label));ax.set_ylabel('Increment RMSE (lower better)');ax.legend(fontsize=9)
for ax in axes.flat[4:]: ax.set_visible(False)
fig.savefig(out / 'increment_baselines.png', dpi=180);fig.savefig(out / 'increment_baselines.pdf');plt.close(fig)
# Scatter uses donor/context-equal profile means, purely post-hoc, not a feature selector.
fig, axes = plt.subplots(2, 3, figsize=(15, 9), layout='constrained')
for i, model in enumerate(['CODEX','CellFlow']):
    for j, combo in enumerate(c['pairs']):
        selected=main[(main.model==model)&(main.task=='LOCO')&(main.representation=='sampled')&(main.pair==combo)]
        arrays=np.stack([profiles['|'.join([model,'LOCO','sampled',combo,ctx])] for ctx in selected.context])
        # Equal donor weighting (within donor, equal observed contexts).
        average=np.mean([arrays[selected.donor.to_numpy()==donor].mean(0) for donor in sorted(selected.donor.unique())],axis=0)
        ax=axes[i,j];ax.scatter(average[0],average[1],s=5,alpha=.35)
        lim=max(abs(average[:2]).max(),.01);ax.plot([-lim,lim],[-lim,lim],color='gray',lw=1)
        ax.set(title=f'{model} / {combo}',xlabel='Observed second-factor increment',ylabel='Predicted second-factor increment')
fig.savefig(out / 'increment_gene_scatter.png', dpi=180);fig.savefig(out / 'increment_gene_scatter.pdf');plt.close(fig)
write_json(out / 'STEPS12_COMPLETE.json', dict(groups=len(frame), main=len(main),
    definition='increment=AB-A; interaction=AB-A-B+control; source control exact input rows',
    diagnostic_gene_sets='real test top100 effect/increment/interaction for post-hoc diagnosis ONLY, never model selection',
    warning='different combinations in historical predictions used different control subsamples; cross-label diagnostics require fresh common-source predictions'))
log(macro[['model','task','representation','increment_rmse','zero_increment_rmse','gain_vs_ignore_B','interaction_gain']].to_string(index=False))
