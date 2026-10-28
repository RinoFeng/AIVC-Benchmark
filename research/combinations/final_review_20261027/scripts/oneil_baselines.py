"""Frozen pair-holdout baselines; no downloaded pickle is executed."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import Ridge

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT.parent / 'data/ONeil'
OUT = ROOT / 'oneil'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair_rmse(frame, pred):
    errors = pd.DataFrame({'pair': frame.pair.to_numpy(),
                           'sq': (frame.synergy.to_numpy() - pred) ** 2})
    return float(np.sqrt(errors.groupby('pair').sq.mean()).mean())


def tied_top_precision(frame, n):
    """Fractionally include all cutoff ties instead of sorting by drug name."""
    cutoff = frame.predicted.nlargest(n).iloc[-1]
    above = frame.predicted > cutoff
    tied = frame.predicted == cutoff
    positive = frame.synergy > frame.high_score_train_threshold
    fraction = (n - int(above.sum())) / int(tied.sum())
    return float((positive[above].sum() + fraction * positive[tied].sum()) / n)


def run():
    OUT.mkdir(exist_ok=True)
    raw = pd.read_csv(DATA / 'labels.csv')
    required = ['drug_a_name', 'drug_b_name', 'cell_line', 'synergy', 'fold']
    assert not raw[required].isna().any().any()
    assert np.isfinite(raw.synergy).all()
    raw['pair'] = ['+'.join(sorted(p)) for p in zip(raw.drug_a_name, raw.drug_b_name)]
    assert raw.groupby('pair').fold.nunique().eq(1).all(), 'Pair leakage in supplied folds'
    # Repeated pair/cell-line labels are not independent test units.
    data = raw.groupby(['pair', 'cell_line', 'fold'], as_index=False).agg(
        synergy=('synergy', 'mean'), n_source_rows=('synergy', 'size'),
        label_min=('synergy', 'min'), label_max=('synergy', 'max'))
    drugs = sorted(set(raw.drug_a_name) | set(raw.drug_b_name))
    cells = sorted(raw.cell_line.unique())
    di = {s: i for i, s in enumerate(drugs)}
    ci = {s: i + len(di) for i, s in enumerate(cells)}
    x = np.zeros((len(data), len(di) + len(ci)), np.float32)
    for i, row in data.iterrows():
        a, b = row.pair.split('+')
        x[i, di[a]] += 1
        x[i, di[b]] += 1
        x[i, ci[row.cell_line]] = 1
    folds = sorted(data.fold.unique().tolist())
    contract = dict(date='2026-10-27', seed=42, input_sha256=sha(DATA / 'labels.csv'),
        code_sha256=sha(Path(__file__)), raw_rows=len(raw), unique_rows=len(data),
        pairs=data.pair.nunique(), drugs=len(drugs), cell_lines=len(cells),
        duplicate_policy='Average repeated unordered-pair/cell labels, retain min/max/count',
        features='Unordered drug multi-hot + cell-line one-hot; no expression or molecular features',
        task='Unseen drug pair in known drugs/cell lines; not unseen drug/cell',
        outer_folds=folds, validation='Next supplied fold cyclically; refit all non-test after selection',
        ridge_alphas=[1, 10, 100], tree_leaves=[5, 20], trees=200, tree_max_depth=16,
        selection='Validation pair-macro RMSE; no outer test selection',
        primary='Pair-macro RMSE', high_score='Above non-test training 90th percentile',
        scope='New simple baselines, NOT DeepSynergy reproduction; no Bliss curve reconstruction')
    cp = OUT / 'contract.json'
    if cp.exists():
        assert json.loads(cp.read_text()) == contract, 'Contract changed: use a new output directory'
    cp.write_text(json.dumps(contract, indent=2) + '\n')
    data.to_csv(OUT / 'deduplicated_labels_frozen_folds.csv', index=False)
    result, selections, split_rows = [], [], []
    for k, test_fold in enumerate(folds):
        val_fold = folds[(k + 1) % len(folds)]
        test = data.fold.eq(test_fold).to_numpy()
        val = data.fold.eq(val_fold).to_numpy()
        train = ~(test | val)
        fit = ~test
        assert not set(data.loc[train, 'pair']) & set(data.loc[val | test, 'pair'])
        assert not set(data.loc[val, 'pair']) & set(data.loc[test, 'pair'])
        assert (x[train].sum(axis=0) > 0).all(), 'Unseen ID outside the declared contract'
        split_rows.append(dict(test_fold=test_fold, validation_fold=val_fold,
            train_rows=int(train.sum()), val_rows=int(val.sum()), test_rows=int(test.sum()),
            train_pairs=data.loc[train, 'pair'].nunique(), val_pairs=data.loc[val, 'pair'].nunique(),
            test_pairs=data.loc[test, 'pair'].nunique()))
        pd.DataFrame(split_rows).to_csv(OUT / 'split_audit.csv', index=False)
        print(f'fold={test_fold} validation={val_fold} train={train.sum()} test={test.sum()}', flush=True)
        y = data.synergy.to_numpy()
        global_mean = np.repeat(y[fit].mean(), test.sum())
        cell_means = data.loc[fit].groupby('cell_line').synergy.mean()
        predictions = {'train_mean': global_mean,
            'train_cell_mean': data.loc[test, 'cell_line'].map(cell_means).to_numpy()}
        for model, params in [('Ridge_ID', [1, 10, 100]), ('ExtraTrees_ID', [5, 20])]:
            candidates = []
            for param in params:
                estimator = (Ridge(alpha=param) if model == 'Ridge_ID' else
                    ExtraTreesRegressor(n_estimators=200, max_depth=16, min_samples_leaf=param,
                                        random_state=42, n_jobs=4))
                estimator.fit(x[train], y[train])
                score = pair_rmse(data.loc[val], estimator.predict(x[val]))
                candidates.append((score, param, estimator))
                selections.append(dict(test_fold=test_fold, model=model, parameter=param,
                                       validation_pair_rmse=score))
            score, param, estimator = min(candidates, key=lambda z: (z[0], z[1]))
            estimator.fit(x[fit], y[fit])
            predictions[model] = estimator.predict(x[test])
            print(f'  {model} selected={param} validation_rmse={score:.4f}', flush=True)
        threshold = float(np.quantile(y[fit], .9))
        for model, pred in predictions.items():
            assert np.isfinite(pred).all()
            t = data.loc[test].copy()
            t['model'], t['predicted'], t['high_score_train_threshold'] = model, pred, threshold
            t['test_fold'] = test_fold
            result.append(t)
    pred = pd.concat(result, ignore_index=True)
    pred.to_csv(OUT / 'oof_predictions.csv', index=False)
    pd.DataFrame(selections).to_csv(OUT / 'validation_selection.csv', index=False)
    rows = []
    for (model, fold), t in pred.groupby(['model', 'test_fold']):
        n = int(np.ceil(.1 * len(t)))
        hit = t.synergy > t.high_score_train_threshold
        prevalence = float(hit.mean())
        precision = tied_top_precision(t, n)
        rows.append(dict(model=model, fold=fold, pair_macro_rmse=pair_rmse(t, t.predicted),
            rmse=float(np.sqrt(np.mean((t.synergy - t.predicted) ** 2))),
            mae=float(np.mean(abs(t.synergy - t.predicted))),
            spearman=float(spearmanr(t.synergy, t.predicted).statistic) if t.predicted.nunique() > 1 else np.nan,
            high_score_prevalence=prevalence, precision_top10pct=precision,
            enrichment_top10pct=precision/prevalence if prevalence else np.nan))
    fm = pd.DataFrame(rows)
    fm.to_csv(OUT / 'fold_metrics.csv', index=False)
    fm.groupby('model').mean(numeric_only=True).drop(columns='fold').to_csv(OUT / 'summary.csv')
    # Pair resampling preserves dependence of cell-line records within a combination.
    errors = pred.assign(sq=(pred.synergy-pred.predicted)**2).groupby(['model','pair']).sq.mean().pow(.5).unstack('model')
    cirows = []
    for model in errors.columns:
        gains = (errors.train_mean - errors[model]).to_numpy()
        rng = np.random.default_rng(42)
        boots = rng.choice(gains, (2000, len(gains)), replace=True).mean(axis=1)
        cirows.append(dict(model=model, gain_vs_train_mean=float(gains.mean()),
            ci_low=float(np.quantile(boots,.025)), ci_high=float(np.quantile(boots,.975)),
            note='Descriptive pair bootstrap; folds share training sets; not independent external validation'))
    pd.DataFrame(cirows).to_csv(OUT / 'paired_gain_ci.csv', index=False)
    (OUT / 'COMPLETE.json').write_text(json.dumps(dict(outer_folds=len(folds),
        models=sorted(pred.model.unique()), oof_rows=len(pred), contract_sha256=sha(cp)), indent=2)+'\n')
    print('COMPLETE', flush=True)


if __name__ == '__main__':
    run()
