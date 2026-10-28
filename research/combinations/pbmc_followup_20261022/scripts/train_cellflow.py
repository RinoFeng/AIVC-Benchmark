"""Fixed architecture/batch/optimizer; 100k versus independently selected <=500k."""
import argparse
import fcntl
import json
import sys
import time

import anndata as ad
import cloudpickle
import jax
import joblib
import numpy as np
import pandas as pd

from common import ROOT, RESOURCES, log, require_contract, sha, versioned_contract, write_json
from inference import predict_test, validation

p = argparse.ArgumentParser()
p.add_argument('--fold', required=True)
p.add_argument('--study', required=True)
p.add_argument('--seed', type=int, default=42)
p.add_argument('--smoke', action='store_true')
a = p.parse_args()
shared = ROOT / 'studies' / a.study
c = json.loads((shared / 'READY.json').read_text())
out = ROOT / ('engineering' if a.smoke else 'runs') / a.study / 'CellFlow' / f'seed_{a.seed}' / a.fold
out.mkdir(parents=True, exist_ok=True)
lock = (out / 'run.lock').open('a')
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
helper = RESOURCES.parent / 'cytokine_combinations_20261008/scripts/train_combo.py'
sys.path.insert(0, str(helper.parent))
from train_combo import atomic_pickle
from model_utils import build, load_study
from cellflow.data._dataloader import TrainSampler

require_contract(out / 'contract.json', versioned_contract(a.study, a.fold, 'CellFlow', shared / 'READY.json', dict(
    version='followup_20261022', seed=a.seed, inference_sha256=sha(__file__.replace('train_cellflow.py','inference.py')), model_utils_sha256=sha(__file__.replace('train_cellflow.py','model_utils.py')), engineering=a.smoke, runner_sha256=sha(__file__), helper_sha256=sha(helper),
    max_sampler_iterations=100000, fixed_budget=100000, gradient_accumulation=20,
    batch=1024, lr=5e-5, validation='36 preselected observed-context validation groups; condition-macro delta RMSE',
    validation_steps=c['cellflow_steps'], test='after100k only; no checkpoint selection by test',
    architecture='unchanged PBMC-scale: hidden2048x3 decoder4096x3, conditional embedding256',
    encoding='PCA100 on train base cells, onehot factors/context; not exact paper embedding reproduction')))
if (out / ('SMOKE_PASS.json' if a.smoke else 'COMPLETE.json')).exists():
    log('Already complete')
    raise SystemExit(0)
assert any(d.platform == 'gpu' for d in jax.devices()), 'GPU required'
_, _, small, Y, pc = load_study(a.study)
obs = small.obs
z = np.load(shared / a.fold / 'indices.npz')
tr = z['train']
assert not set(tr) & (set(z['validation']) | set(z['test']))
assert not obs.iloc[tr].condition.isin(c['test_pairs'][a.fold]).any()
groups = json.loads((shared / a.fold / 'cellflow_validation_groups.json').read_text())
rng = np.random.default_rng(a.seed)
key = jax.random.PRNGKey(a.seed)
start, best, best_step = 0, float('inf'), None
losses, checks = [], []
last = out / 'last.pkl'
if last.exists():
    with last.open('rb') as f:
        ck = cloudpickle.load(f)
    model, start, key = ck['model'], ck['step'], ck['key']
    rng.bit_generator.state = ck['rng']
    best, best_step, losses, checks = ck['best'], ck['best_step'], ck['losses'], ck['checks']
    log(f'RESUME step={start}')
else:
    model = build(small[tr].copy(), a.seed)
sampler = TrainSampler(model.train_data, batch_size=1024)
log(f'TRAIN CellFlow/{a.fold} devices={jax.devices()} train={len(tr)} validation_groups={len(groups)}')


def predict(ids, condition):
    fs = sorted(condition.split('+'))
    cov = pd.DataFrame([dict(context=obs.iloc[ids[0]].context, factor1=fs[0],
                            factor2=fs[1] if len(fs) > 1 else 'NONE', is_control=False, condition_id=condition)])
    values = model.predict(small[ids].copy(), cov, condition_id_key='condition_id')[condition]
    return pc.inverse_transform(np.asarray(values, dtype='float32')).astype('float32')


def checkpoint(step):
    return dict(model=model, step=step, key=key, rng=rng.bit_generator.state, losses=losses,
                checks=checks, best=best, best_step=best_step)


steps = 4 if a.smoke else max(c['cellflow_steps'])
tic = time.time()
for step in range(start + 1, steps + 1):
    key, sub = jax.random.split(key)
    loss = float(model.solver.step_fn(sub, sampler.sample(rng)))
    assert np.isfinite(loss)
    losses.append(loss)
    if step <= 4 or step % 1000 == 0:
        log(f'step={step}/{steps} loss={loss:.6f} elapsed_since_resume={time.time()-tic:.1f}s')
    if a.smoke and step == steps or step in c['cellflow_steps']:
        model.solver.is_trained = True
        score = validation(predict, groups[:1] if a.smoke else groups, Y, out / f'validation_step_{step}.csv')
        assert np.isfinite(score)
        checks.append(dict(step=step, optimizer_updates=step // 20, validation_delta_rmse=score))
        if score < best:
            best, best_step = score, step
            atomic_pickle(out / 'best.pkl', checkpoint(step))
        pd.DataFrame(checks).to_csv(out / 'validation_history.csv', index=False)
        log(f'VALIDATION step={step} score={score:.6f} best={best:.6f} best_step={best_step}')
    if step == 100000:
        atomic_pickle(out / 'budget100k.pkl', checkpoint(step))
    if step % 10000 == 0 or step == steps:
        model.solver.is_trained = True
        atomic_pickle(last, checkpoint(step))
        pd.DataFrame(dict(loss=losses)).to_csv(out / 'loss.csv', index=False)
write_json(out / 'TRAIN_COMPLETE.json', dict(iterations=steps, best_step=best_step, best_validation=best, engineering=a.smoke))
if a.smoke:
    pool=z['source']
    query=pool[obs.iloc[pool].context==obs.iloc[pool[0]].context][:3]
    assert len(set(obs.iloc[query].context))==1
    assert np.isfinite(predict(query,c['test_pairs'][a.fold][0])).all()
    write_json(out / 'SMOKE_PASS.json', dict(finite_training=True, validation_prediction=True, NOT_scientific_result=True))
else:
    # No test prediction is run until every candidate checkpoint is frozen.
    for label, filename in [('budget100k', 'budget100k.pkl'), ('selected100k', 'best.pkl')]:
        with (out / filename).open('rb') as f:
            ck = cloudpickle.load(f)
        model = ck['model']
        subout = out / label
        subout.mkdir(exist_ok=True)
        write_json(subout / 'selected_checkpoint.json', dict(step=ck['step'], selection=label, validation_best=ck['best']))
        predict_test(predict, shared, subout, c, obs, a.fold, Y)
    write_json(out / 'COMPLETE.json', dict(best_step=best_step, outputs=['budget100k', 'selected100k']))
log('DONE')
