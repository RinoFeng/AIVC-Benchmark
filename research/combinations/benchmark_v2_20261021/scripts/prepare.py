"""Freeze disjoint validation cells before PBMC genes/PCA; retain original test pairs."""
import argparse
import fcntl
import hashlib
import json
import shutil

import anndata as ad
import joblib
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial.distance import pdist
from sklearn.decomposition import PCA

from common import ROOT, RESOURCES, log, seed_for, sha, write_json

p = argparse.ArgumentParser()
p.add_argument('--dataset', choices=['PBMC', 'ComboSciPlex'], required=True)
a = p.parse_args()
dest = ROOT / a.dataset / 'shared'
dest.mkdir(parents=True, exist_ok=True)
lock = (dest.parent / 'prepare.lock').open('a')
fcntl.flock(lock, fcntl.LOCK_EX)
if (dest / 'READY.json').exists():
    log('Frozen data already prepared')
    raise SystemExit(0)
assert shutil.disk_usage(ROOT).free > 30 * 2**30
if a.dataset == 'ComboSciPlex':
    old = RESOURCES / 'execution_20261020/ComboSciPlex/shared'
    c = json.loads((old / 'READY.json').read_text())
    for source in old.iterdir():
        if source.name in ['READY.json']:
            continue
        target = dest / source.name
        if source.is_dir():
            shutil.copytree(source, target, dirs_exist_ok=True)
        elif not target.exists():
            shutil.copy2(source, target)
    c['parent_ready_sha256'] = sha(old / 'READY.json')
    c['version'] = 'v2_20261021'
    c['checkpoint_selection'] = 'minimum independent validation delta RMSE; no test selection'
    obs = pd.read_csv(dest / 'obs.tsv', sep='\t', index_col=0)
else:
    old = RESOURCES / 'pbmc_main_v1_20261019/shared'
    oldc = json.loads((old / 'READY.json').read_text())
    obs = pd.read_csv(old / 'obs.tsv', sep='\t', index_col=0)
    obs.to_csv(dest / 'obs.tsv', sep='\t')
    conditions = obs.condition.to_numpy()
    supported = obs.context.isin(obs.loc[obs.is_control, 'context']).to_numpy()
    validation = np.zeros(len(obs), dtype=bool)
    counts = []
    # Validation is within observed contexts, not held-out donor or an external cohort.
    for (ctx, cond), g in obs.loc[supported].groupby(['context', 'condition'], sort=True):
        ids = obs.index.get_indexer(g.index)
        n = min(128, max(20, round(.2 * len(ids)))) if len(ids) >= 50 else 0
        selected = np.random.default_rng(seed_for('validation42', ctx, cond)).choice(ids, n, replace=False)
        validation[selected] = True
        counts.append(dict(context=ctx, condition=cond, total=len(ids), validation=n))
    pd.DataFrame(counts).to_csv(dest / 'validation_cell_counts.csv', index=False)
    folds = ['singles', *oldc['pairs']]
    splits = {}
    for fold in folds:
        tests = oldc['pairs'] if fold == 'singles' else [fold]
        te = supported & obs.condition.isin(tests).to_numpy()
        allowed = supported & (~obs.condition.str.contains('+', regex=False).to_numpy() if fold == 'singles' else ~te)
        tr = allowed & ~validation
        va = allowed & validation
        assert not (tr & va).any() and not ((tr | va) & te).any()
        d = dest / fold
        d.mkdir(exist_ok=True)
        np.savez(d / 'indices.npz', train=np.flatnonzero(tr), validation=np.flatnonzero(va), test=np.flatnonzero(te))
        splits[fold] = dict(test_pairs=tests, train_cells=int(tr.sum()), validation_cells=int(va.sum()), test_cells=int(te.sum()))
    write_json(dest / 'frozen_splits.json', splits)
    base = np.load(dest / 'singles/indices.npz')['train']
    np.save(dest / 'base_fit_rows.npy', base)
    rawpath = RESOURCES.parent / 'cytokine_combinations_20261008/raw/Integrated_raw.h5ad'
    log(f'Load raw PBMC for training-only gene selection: {rawpath}')
    raw = ad.read_h5ad(rawpath)
    assert len(raw) == len(obs) and np.array_equal(obs.source_row, np.arange(len(obs)))
    x = raw.X.astype('float32').tocsr()
    assert np.isfinite(x.data).all() and (x.data >= 0).all() and np.allclose(x.data, np.round(x.data))
    library = np.asarray(x.sum(1)).ravel()
    assert (library > 0).all()
    y = (sparse.diags(10000 / library) @ x).tocsr()
    y.data = np.log1p(y.data)
    u = y[base]
    var = np.asarray(u.power(2).mean(0)).ravel() - np.asarray(u.mean(0)).ravel()**2
    cols = np.sort(np.argsort(var, kind='stable')[-2000:])
    genes = raw.var_names[cols].astype(str).tolist()
    assert len(set(genes)) == 2000
    (dest / 'genes.txt').write_text('\n'.join(genes) + '\n')
    np.save(dest / 'gene_columns.npy', cols)
    np.save(dest / 'library_full.npy', library)
    sparse.save_npz(dest / 'counts.npz', x[:, cols])
    Y = y[:, cols].toarray()
    np.save(dest / 'expression.npy', Y)
    log('Fit PCA100 on training controls/singles only')
    pc = PCA(100, svd_solver='randomized', random_state=42).fit(Y[base])
    joblib.dump(pc, dest / 'pca.joblib')
    Z = pc.transform(Y).astype('float32')
    np.save(dest / 'pca.npy', Z)
    sampled = np.random.default_rng(42).choice(base, min(1000, len(base)), False)
    distances = pdist(Z[sampled], 'sqeuclidean')
    gamma = float(1 / (2 * np.median(distances[distances > 0])))
    co = obs.copy()
    co['factor1'] = co.condition.map(lambda v: sorted(v.split('+'))[0] if v != 'Nostimulation' else 'NONE')
    co['factor2'] = co.condition.map(lambda v: sorted(v.split('+'))[1] if '+' in v else 'NONE')
    small = ad.AnnData(Z, obs=co)
    small.uns['factor_reps'] = {v: np.eye(len(oldc['factors']), dtype='float32')[i] for i, v in enumerate(oldc['factors'])}
    small.uns['factor_reps']['NONE'] = np.zeros(len(oldc['factors']), dtype='float32')
    contexts = sorted(obs.loc[supported, 'context'].unique())
    small.uns['context_reps'] = {v: np.eye(len(contexts), dtype='float32')[i] for i, v in enumerate(contexts)}
    small.write_h5ad(dest / 'pca_data.h5ad')
    c = dict(version='v2_20261021', dataset='PBMC', factors=oldc['factors'], pairs=oldc['pairs'],
        folds=folds, test_pairs={k: v['test_pairs'] for k, v in splits.items()}, gamma=gamma,
        prediction_cells_cap=500, n_genes=2000, n_cells=len(obs), seed=42,
        gene_hash=hashlib.sha256('\n'.join(genes).encode()).hexdigest(),
        parent_ready_sha256=sha(old / 'READY.json'), source=str(rawpath),
        feature_fit='train controls/singles only; no validation or combination cells',
        old_gene_overlap=len(set(genes) & set((old / 'genes.txt').read_text().splitlines())))
    del raw, x, y, u, small

# Freeze validation groups/rows before fitting either model. Use all supported groups for CODEX;
# fixed hash-selected max36 groups for expensive CellFlow validation, without test outcomes.
for fold in c['folds']:
    z = np.load(dest / fold / 'indices.npz')
    tr, va, te = (z[k] for k in ['train', 'validation', 'test'])
    assert not set(tr) & set(va) and not set(tr) & set(te) and not set(va) & set(te)
    assert not obs.iloc[tr].condition.isin(c['test_pairs'][fold]).any()
    groups = []
    for (ctx, cond), g in obs.iloc[va].groupby(['context', 'condition'], sort=True):
        if cond == 'Nostimulation':
            continue
        ctrl = va[(obs.iloc[va].context == ctx) & obs.iloc[va].is_control]
        ids = obs.index.get_indexer(g.index)
        if min(len(ctrl), len(ids)) < 20:
            continue
        rng = np.random.default_rng(seed_for('validation_group', ctx, cond))
        ctrl = np.sort(rng.choice(ctrl, min(128, len(ctrl)), False))
        ids = np.sort(rng.choice(ids, min(128, len(ids)), False))
        groups.append(dict(context=ctx, condition=cond, control_rows=ctrl.tolist(), target_rows=ids.tolist()))
    assert groups, f'No eligible independent validation groups: {fold}'
    # Round-robin across condition labels prevents a rare condition being silently absent.
    queues = {condition: sorted([g for g in groups if g['condition'] == condition], key=lambda g: seed_for(g['context'], condition)) for condition in sorted({g['condition'] for g in groups})}
    chosen = []
    while len(chosen) < min(36, len(groups)):
        for queue in queues.values():
            if queue and len(chosen) < 36:
                chosen.append(queue.pop(0))
    write_json(dest / fold / 'validation_groups.json', groups)
    write_json(dest / fold / 'cellflow_validation_groups.json', chosen)
    log(f'{a.dataset}/{fold}: train={len(tr)}, validation={len(va)}, test={len(te)}, validation_groups={len(groups)} CF={len(chosen)}')
c.update(codex_max_epochs=1000, codex_validation_every_epochs=25, codex_patience_checks=8,
    codex_min_epochs=100, cellflow_max_iterations=500000, cellflow_validation_every=50000,
    cellflow_selection='min validation delta RMSE across fixed checkpoints; ties favor earlier; test evaluated only after full 500k',
    validation_scope='disjoint cells in observed contexts; not independent donors; PBMC singles validation contains no combination',
    codex_input='same-context training control sampled independently; treated targets only; no treated input reconstruction',
    de_scope='diagnostic only for PCA-decoded predictions; not a primary biological ranking metric')
c['input_hashes'] = {str(p.relative_to(dest)): sha(p) for p in sorted(dest.rglob('*')) if p.is_file() and p.name != 'READY.json'}
write_json(dest / 'READY.json', c)
log('READY')
