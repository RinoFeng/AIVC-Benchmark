"""Train-only single-factor baselines; frozen test AB; separate intrinsic interaction."""
import argparse
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import mannwhitneyu, spearmanr, wasserstein_distance
from statsmodels.stats.multitest import multipletests

from common import ROOT, cosine, log, mean_rmse, seed_for, sha, write_json

p = argparse.ArgumentParser()
p.add_argument('--dataset', required=True)
p.add_argument('--fold', required=True)
p.add_argument('--run', required=True)
p.add_argument('--shared', required=True)
a = p.parse_args()
out = Path(a.run).resolve()
assert (out / 'PREDICT_COMPLETE.json').exists()
if (out / 'EVAL_COMPLETE.json').exists():
    log('Already evaluated')
    raise SystemExit(0)
shared = Path(a.shared).resolve()
c = json.loads((shared / 'READY.json').read_text())
Y = np.load(shared / 'expression.npy', mmap_mode='r')
obs = pd.read_csv(shared / 'obs.tsv', sep='\t', index_col=0)
pc = joblib.load(shared / 'pca.joblib')
manifest = pd.read_csv(out / 'prediction_manifest.csv')
split = np.load(shared / a.fold / 'indices.npz')
tr, te = split['train'], split['test']
rows = []


def deg(x, ctrl):
    return multipletests(mannwhitneyu(x, ctrl, axis=0, method='asymptotic').pvalue, method='fdr_bh')[1] < .05


for r in manifest.itertuples(index=False):
    z = np.load(out / r.file)
    pair, ctx = r.pair, r.context
    arms = ['Nostimulation', *pair.split('+'), pair]
    ix = {s: (te if s == pair else tr)[(obs.iloc[te if s == pair else tr].context == ctx) &
                   (obs.iloc[te if s == pair else tr].condition == s)] for s in arms}
    nr = {s: len(ids) for s, ids in ix.items()}
    assert nr[pair] > 0 and nr['Nostimulation'] > 0
    source_rows = z['control_rows']
    assert set(source_rows) <= set(ix['Nostimulation'])
    pred = z[pair]
    mu = {s: Y[ids].mean(0) for s, ids in ix.items() if len(ids)}
    ctrl = mu['Nostimulation']
    source_ctrl = Y[source_rows].mean(0)
    real_delta, pred_delta = mu[pair] - ctrl, pred.mean(0) - ctrl
    rec = dict(pair=pair, context=ctx, n_control=nr['Nostimulation'], n_A=nr[arms[1]], n_B=nr[arms[2]],
        n_real=nr[pair], n_pred=len(pred),
        coverage='missing_arm' if min(nr.values()) == 0 else 'low_cell' if min(nr.values()) < 20 else 'four_arms_ge20',
        delta_rmse=mean_rmse(pred_delta, real_delta), delta_cosine=cosine(pred_delta, real_delta),
        delta_spearman=float(spearmanr(pred_delta, real_delta).statistic),
        identity_rmse=mean_rmse(np.zeros_like(real_delta), real_delta),
        real_delta_norm=float(np.linalg.norm(real_delta)), pred_delta_norm=float(np.linalg.norm(pred_delta)),
        pred_negative_fraction=float((pred < 0).mean()),
        real_mean_pca_reconstruction_rmse=mean_rmse(pc.inverse_transform(pc.transform(Y[ix[pair]])).mean(0), mu[pair]),
        DE_primary_eligible=False, DE_role='auxiliary distribution-sensitive; NOT native cell-eval')
    for key in ['donor', 'day', 'cell_type']:
        rec[key] = obs.iloc[ix[pair][0]][key] if key in obs else 'not_applicable'
    if pair + '__conditional_mean' in z.files:
        rec['conditional_mean_delta_rmse'] = mean_rmse(z[pair + '__conditional_mean'].mean(0), mu[pair])
    for k in [100, 500]:
        rt = np.argsort(-np.abs(real_delta), kind='stable')[:k]
        pt = np.argsort(-np.abs(pred_delta), kind='stable')[:k]
        both = np.intersect1d(rt, pt)
        rec[f'signed_effect_recovery_at_{k}'] = float((np.sign(real_delta[both]) == np.sign(pred_delta[both])).sum() / k)
    if min(nr.values()) > 0:
        da, db = mu[arms[1]] - ctrl, mu[arms[2]] - ctrl
        ir = real_delta - da - db
        # Uses exactly the source controls supplied to A/B/AB predictions, not a different PBS pool.
        intrinsic = z[pair].mean(0) - z[arms[1]].mean(0) - z[arms[2]].mean(0) + source_ctrl
        oracle = pred_delta - da - db
        rec.update(additive_rmse=mean_rmse(da + db, real_delta), A_only_rmse=mean_rmse(da, real_delta), B_only_rmse=mean_rmse(db, real_delta),
            additive_cosine=cosine(da + db, real_delta), interaction_real_norm=float(np.linalg.norm(ir)),
            interaction_model_intrinsic_rmse=mean_rmse(intrinsic, ir), interaction_model_intrinsic_cosine=cosine(intrinsic, ir),
            interaction_oracle_reference_rmse=mean_rmse(oracle, ir), zero_interaction_rmse=mean_rmse(np.zeros_like(ir), ir),
            source_control_mean_difference_norm=float(np.linalg.norm(source_ctrl - ctrl)))
        if 'IFNb' in pair.split('+'):
            rec['IFNb_only_rmse'] = mean_rmse(mu['IFNb'] - ctrl, real_delta)
            rec['gain_vs_IFNb_only'] = rec['IFNb_only_rmse'] - rec['delta_rmse']
        rec['gain_vs_additive'] = rec['additive_rmse'] - rec['delta_rmse']
        rec['gain_vs_zero_interaction'] = rec['zero_interaction_rmse'] - rec['interaction_model_intrinsic_rmse']
    rng = np.random.default_rng(seed_for('eval_distribution', pair, ctx))
    n = min(500, len(pred), nr[pair])
    pr = pred[rng.choice(len(pred), n, False)]
    rr = Y[rng.choice(ix[pair], n, False)]
    P, Q = pc.transform(pr), pc.transform(rr)
    pq, pp, qq = cdist(P, Q), cdist(P, P), cdist(Q, Q)
    rec['energy_pca_biased'] = float(2 * pq.mean() - pp.mean() - qq.mean())
    g = c['gamma']
    rec['mmd_pca_biased'] = float(np.exp(-g * pp**2).mean() + np.exp(-g * qq**2).mean() - 2 * np.exp(-g * pq**2).mean())
    directions = np.random.default_rng(42).normal(size=(pc.n_components_, 64))
    directions /= np.linalg.norm(directions, axis=0)
    u, v = P @ directions, Q @ directions
    rec['sliced_wasserstein_pca'] = float(np.mean([wasserstein_distance(u[:, i], v[:, i]) for i in range(64)]))
    n = min(500, len(pred), nr[pair], nr['Nostimulation'])
    rec['de_n_per_arm'] = n
    if n >= 20:
        de_rows = []
        for rep in range(3):
            rng = np.random.default_rng(seed_for('eval_DE', pair, ctx, rep))
            rc = Y[rng.choice(ix['Nostimulation'], n, False)]
            rt = Y[rng.choice(ix[pair], n, False)]
            pt = pred[rng.choice(len(pred), n, False)]
            dr, dp = deg(rt, rc), deg(pt, rc)
            overlap = int((dr & dp).sum())
            de_rows.append(dict(real_deg=int(dr.sum()), pred_deg=int(dp.sum()),
                deg_precision=overlap / int(dp.sum()) if dp.sum() else np.nan,
                deg_recall=overlap / int(dr.sum()) if dr.sum() else np.nan))
        for key in de_rows[0]:
            rec[key] = float(np.mean([v[key] for v in de_rows]))
    rows.append(rec)
    pd.DataFrame(rows).to_csv(out / 'metrics.csv', index=False)
    log(f'EVAL {pair} {ctx} {rec["coverage"]} RMSE={rec["delta_rmse"]:.5f}')
write_json(out / 'EVAL_COMPLETE.json', dict(groups=len(rows), ready_sha256=sha(shared / 'READY.json'), runner_sha256=sha(__file__),
    baselines='TRAIN controls/singles only; no test/validation baseline fitting',
    primary='delta RMSE/cosine and gains against additive/IFNb-only/zero interaction; main four-arms>=20',
    de='AUXILIARY ONLY: 3 equal-n repetitions of MWU asymptotic BH.05; output distribution and sample size sensitive; not native cell-eval',
    interaction='ABhat - Ahat - Bhat + observed sampled source control; PBS is not model-generated',
    seed='42 training only; first-seed exploratory follow-up'))
log('EVAL COMPLETE')
