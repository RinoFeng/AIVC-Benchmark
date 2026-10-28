"""Representation-only DE controls, including disjoint PBS null arms; no threshold tuning."""
import json

import joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

from common import ROOT, log, mean_rmse, seed_for, sha, write_json

shared = ROOT / 'PBMC/shared'
out = ROOT / 'audit/pca_de_calibration'
out.mkdir(parents=True, exist_ok=True)
if (out / 'COMPLETE.json').exists():
    log('Calibration already complete')
    raise SystemExit(0)
c = json.loads((shared / 'READY.json').read_text())
obs = pd.read_csv(shared / 'obs.tsv', sep='\t', index_col=0)
Y = np.load(shared / 'expression.npy', mmap_mode='r')
pc = joblib.load(shared / 'pca.joblib')
Z = np.load(shared / 'pca.npy', mmap_mode='r')
tr = np.load(shared / 'singles/indices.npz')['train']
control = tr[obs.iloc[tr].is_control]
rows = []


def deg(x, y):
    return multipletests(mannwhitneyu(x, y, axis=0, method='asymptotic').pvalue, method='fdr_bh')[1] < .05


def add(kind, pair, context, rep, raw_a, raw_b, dec_a, dec_b, reference=None):
    for label, x, y in [('raw_raw', raw_a, raw_b), ('decoded_raw', dec_a, raw_b), ('decoded_decoded', dec_a, dec_b)]:
        de = deg(x, y)
        rec = dict(kind=kind, pair=pair, context=context, repeat=rep, n_per_arm=len(x), representation=label,
                   n_de=int(de.sum()), gene_fraction=float(de.mean()),
                   negative_fraction_A=float((x < 0).mean()), negative_fraction_B=float((y < 0).mean()),
                   mean_roundtrip_rmse=mean_rmse(dec_a.mean(0), raw_a.mean(0)))
        if reference is not None:
            rec.update(raw_reference_n_de=int(reference.sum()),
                       overlap_with_raw=int((de & reference).sum()),
                       precision_to_raw=float((de & reference).sum() / de.sum()) if de.sum() else np.nan)
        rows.append(rec)


for context in sorted(obs.iloc[control].context.unique()):
    ids = control[obs.iloc[control].context == context]
    n = min(500, len(ids) // 2)
    if n < 20:
        continue
    for rep in range(3):
        rng = np.random.default_rng(seed_for('null', context, rep))
        chosen = rng.choice(ids, 2 * n, False)
        ia, ib = chosen[:n], chosen[n:]
        assert not set(ia) & set(ib)
        add('disjoint_PBS_null', 'PBS', context, rep, Y[ia], Y[ib], pc.inverse_transform(Z[ia]), pc.inverse_transform(Z[ib]))
    log(f'NULL {context} n={n}')
    pd.DataFrame(rows).to_csv(out / 'per_group.csv', index=False)
for pair in c['pairs']:
    for context in sorted(obs.loc[obs.condition == pair, 'context'].unique()):
        ids = np.flatnonzero((obs.condition == pair) & (obs.context == context))
        ctrl = control[obs.iloc[control].context == context]
        # Coverage is frozen from all four arms, regardless of model performance.
        single_n = [int(((obs.iloc[tr].condition == arm) & (obs.iloc[tr].context == context)).sum()) for arm in pair.split('+')]
        if min(len(ids), len(ctrl), *single_n) < 20:
            continue
        n = min(500, len(ids), len(ctrl))
        for rep in range(3):
            rng = np.random.default_rng(seed_for('effect', pair, context, rep))
            ia, ib = rng.choice(ids, n, False), rng.choice(ctrl, n, False)
            raw_a, raw_b = Y[ia], Y[ib]
            add('true_combo_roundtrip', pair, context, rep, raw_a, raw_b,
                pc.inverse_transform(Z[ia]), pc.inverse_transform(Z[ib]), deg(raw_a, raw_b))
        log(f'EFFECT {pair} {context} n={n}')
        pd.DataFrame(rows).to_csv(out / 'per_group.csv', index=False)
frame = pd.DataFrame(rows)
summary = frame.groupby(['kind', 'representation']).agg(n_tests=('n_de', 'size'), mean_de=('n_de', 'mean'), median_de=('n_de', 'median'),
           mean_gene_fraction=('gene_fraction', 'mean'), negative_fraction=('negative_fraction_A', 'mean')).reset_index()
summary.to_csv(out / 'summary.csv', index=False)
fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout='constrained')
for ax, kind, title in zip(axes, ['disjoint_PBS_null', 'true_combo_roundtrip'], ['Disjoint PBS null comparison', 'True combination: PCA round-trip']):
    labels = ['raw_raw', 'decoded_raw', 'decoded_decoded']
    values = [frame.loc[(frame.kind == kind) & (frame.representation == label), 'n_de'].to_numpy() for label in labels]
    ax.boxplot(values, tick_labels=['Raw / raw', 'Decoded / raw', 'Decoded / decoded'], showfliers=False)
    for i, v in enumerate(values):
        ax.scatter(np.random.default_rng(42).normal(i + 1, .04, len(v)), v, alpha=.3, s=8)
    ax.set(title=title, ylabel='DE genes (BH < 0.05)', ylim=(-30, 2030))
    ax.tick_params(axis='x', rotation=15, labelsize=11)
fig.savefig(out / 'pca_de_calibration.png', dpi=180)
fig.savefig(out / 'pca_de_calibration.pdf')
plt.close(fig)
write_json(out / 'COMPLETE.json', dict(ready_sha256=sha(shared / 'READY.json'), n_comparisons=len(frame),
    explained_variance_fraction=float(pc.explained_variance_ratio_.sum()), repeats=3, cap=500,
    method='Mann-Whitney asymptotic + per-test BH0.05; no logFC cutoff; no clipping',
    limitation='Null gene fractions are diagnostics, not an estimate of biological ground-truth FDR. No thresholds tuned on test combinations.',
    interpretation='PCA mean fidelity does not imply distribution/DE fidelity; decoded DE remains auxiliary only.'))
log(summary.to_string(index=False))
log('COMPLETE')
