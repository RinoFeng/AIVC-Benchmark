import hashlib
import numpy as np
import pandas as pd

from common import log, mean_rmse, seed_for, write_json


def validation(predict, groups, Y, path):
    rows = []
    for g in groups:
        ids = np.asarray(g['control_rows'])
        pred = predict(ids, g['condition'])
        assert np.isfinite(pred).all()
        # The same observed control mean is subtracted from both deltas.
        rows.append(dict(context=g['context'], condition=g['condition'],
                         delta_rmse=mean_rmse(pred.mean(0), Y[g['target_rows']].mean(0))))
    frame = pd.DataFrame(rows)
    frame.to_csv(path, index=False)
    return float(frame.groupby('condition').delta_rmse.mean().mean())


def predict_test(predict, shared, out, c, obs, fold, Y, mean_predict=None):
    if (out / 'PREDICT_COMPLETE.json').exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    pred_dir = out / 'predictions'
    pred_dir.mkdir(exist_ok=True)
    z = np.load(shared / fold / 'indices.npz')
    train, test = z['source'], z['test']
    assert obs.iloc[train].is_control.all()
    records = []
    for pair in c['test_pairs'][fold]:
        for context in sorted(obs.iloc[test].loc[obs.iloc[test].condition == pair, 'context'].unique()):
            ids = train[(obs.iloc[train].context == context) & obs.iloc[train].is_control]
            if not len(ids):
                raise ValueError(f'Missing query control: {context}')
            rng = np.random.default_rng(seed_for('test_source', pair, context))
            ids = np.sort(rng.choice(ids, min(c['prediction_cells_cap'], len(ids)), False))
            name = hashlib.sha256((pair + '|' + context).encode()).hexdigest()[:16]
            dest = pred_dir / (name + '.npz')
            if not dest.exists():
                values = {'control_rows': ids}
                for arm in [*pair.split('+'), pair]:
                    values[arm] = predict(ids, arm)
                    assert values[arm].shape == (len(ids), c['n_genes'])
                    assert np.isfinite(values[arm]).all()
                    if mean_predict is not None:
                        values[arm + '__conditional_mean'] = mean_predict(ids, arm)
                temp = dest.with_suffix('.partial.npz')
                np.savez_compressed(temp, **values)
                temp.replace(dest)
            records.append(dict(pair=pair, context=context, file=str(dest.relative_to(out))))
            log(f'PREDICTED {pair} {context} n={len(ids)}')
    pd.DataFrame(records).to_csv(out / 'prediction_manifest.csv', index=False)
    write_json(out / 'PREDICT_COMPLETE.json', dict(n_groups=len(records), source=c['target_control'],
               gene_hash=c['gene_hash'], control='observed source control, NOT a generated PBS condition'))
