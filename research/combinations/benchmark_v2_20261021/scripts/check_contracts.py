"""CPU regression checks; no performance-based tuning or model training."""
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from common import ROOT, sha, write_json
from inference import predict_test

checks = []
for dataset in ['PBMC', 'ComboSciPlex']:
    shared = ROOT / dataset / 'shared'
    c = json.loads((shared / 'READY.json').read_text())
    obs = pd.read_csv(shared / 'obs.tsv', sep='\t', index_col=0)
    Y = np.load(shared / 'expression.npy', mmap_mode='r')
    assert Y.shape == (len(obs), c['n_genes'])
    assert len(set((shared / 'genes.txt').read_text().splitlines())) == c['n_genes']
    for fold in c['folds']:
        z = np.load(shared / fold / 'indices.npz')
        tr, va, te = (set(z[key]) for key in ['train', 'validation', 'test'])
        assert not tr & va and not tr & te and not va & te
        assert not obs.iloc[z['train']].condition.isin(c['test_pairs'][fold]).any()
        for g in json.loads((shared / fold / 'validation_groups.json').read_text()):
            assert set(g['control_rows']) <= va and set(g['target_rows']) <= va
            assert obs.iloc[g['control_rows']].is_control.all()
            assert obs.iloc[g['control_rows']].context.eq(g['context']).all()
            assert obs.iloc[g['target_rows']].context.eq(g['context']).all()
            assert obs.iloc[g['target_rows']].condition.eq(g['condition']).all()
        checks.append(dict(dataset=dataset, fold=fold, disjoint=True, validation_contract=True))
    base = np.load(shared / 'base_fit_rows.npy')
    assert set(base) <= set(np.load(shared / 'singles/indices.npz')['train'])
    # Exercise shared prediction serialization with a no-change stub, not a trained model.
    out = ROOT / 'audit/engineering_evaluator' / dataset
    out.mkdir(parents=True, exist_ok=True)
    predict_test(lambda ids, condition: np.array(Y[ids]), shared, out, c, obs, 'singles', Y)
    (out / 'NOT_A_MODEL_RESULT.txt').write_text('Serialization/evaluator regression only: no-change stub. Never enters scientific reports.\n')
    m = pd.read_csv(out / 'prediction_manifest.csv')
    for r in m.itertuples(index=False):
        v = np.load(out / r.file)
        assert set(v['control_rows']) <= set(np.load(shared / 'singles/indices.npz')['train'])
        np.testing.assert_array_equal(v[r.pair], Y[v['control_rows']])
write_json(ROOT / 'audit/contract_checks.json', dict(checks=checks, passed=True,
           runner_sha256=sha(__file__), scope='split/input/serialization regression; not biological validation'))
print('ALL CONTRACT CHECKS PASS')
