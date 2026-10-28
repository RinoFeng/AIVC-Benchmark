"""Correct control-to-treated training; validation-selected, isolated from v1."""
import argparse
import fcntl
import json
import sys
import time

import numpy as np
import pandas as pd
import torch

from common import ROOT, RESOURCES, log, require_contract, seed_for, sha, versioned_contract, write_json
from inference import predict_test, validation

p = argparse.ArgumentParser()
p.add_argument('--study', required=True)
p.add_argument('--seed', type=int, default=42)
p.add_argument('--fold', required=True)
p.add_argument('--smoke', action='store_true')
a = p.parse_args()
shared = ROOT / 'studies' / a.study
c = json.loads((shared / 'READY.json').read_text())
out = ROOT / ('engineering' if a.smoke else 'runs') / a.study / 'CODEX' / f'seed_{a.seed}' / a.fold
out.mkdir(parents=True, exist_ok=True)
lock = (out / 'run.lock').open('a')
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
helper = RESOURCES / 'deployment_20261019/scripts/check_codex_fix.py'
contract = versioned_contract(a.study, a.fold, 'CODEX', shared / 'READY.json', dict(
    version='followup_20261022', seed=a.seed, inference_sha256=sha(__file__.replace('train_codex.py','inference.py')), engineering=a.smoke, runner_sha256=sha(__file__), helper_sha256=sha(helper),
    input='independent same-context TRAIN control', target='TRAIN treated only',
    validation='mean per-condition mean-context delta RMSE, conditional means, no test',
    epochs=1000, early_stop='min100 epochs; checks every25; patience8',
    architecture='2000 -> 1024,512,256; treatment-specific latent sum; Gaussian decoder',
    lr=.001, weight_decay=1e-7, batch=1024, dropout=.2))
require_contract(out / 'contract.json', contract)
if (out / ('SMOKE_PASS.json' if a.smoke else 'PREDICT_COMPLETE.json')).exists():
    log('Already complete')
    raise SystemExit(0)
sys.path.insert(0, str(helper.parent))
from check_codex_fix import SafeCODEX

torch.set_num_threads(8)
torch.manual_seed(a.seed)
torch.cuda.manual_seed_all(a.seed)
device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
if not a.smoke:
    assert device.type == 'cuda', 'Formal run requires GPU'
from model_utils import load_study
_, _, small, Y, pc = load_study(a.study)
obs = small.obs
split = np.load(shared / a.fold / 'indices.npz')
tr = split['train']
target = tr[~obs.iloc[tr].is_control]
ctrl = {ctx: g for ctx in obs.iloc[target].context.unique()
        if len(g := tr[(obs.iloc[tr].context == ctx) & obs.iloc[tr].is_control])}
assert obs.iloc[target].context.isin(ctrl).all()
assert not obs.iloc[tr].condition.isin(c['test_pairs'][a.fold]).any()
assert not set(tr) & (set(split['validation']) | set(split['test']))
factor_ids = np.arange(1, len(c['factors']) + 1, dtype='float32')
D = np.asarray([[float(f in v.split('+')) for f in c['factors']] for v in obs.condition], dtype='float32') * factor_ids
model = SafeCODEX(c['n_genes'], [1024, 512, 256], num_treatments=len(c['factors']), dropout=.2, random_seed=a.seed).to(device)
opt = torch.optim.Adam(model.parameters(), lr=.001, weight_decay=1e-7)
groups = json.loads((shared / a.fold / 'validation_groups.json').read_text())
rng = np.random.default_rng(a.seed)
best, bad, start = float('inf'), 0, 0
history = []
last = out / 'last.pt'
if last.exists():
    ck = torch.load(last, map_location='cpu', weights_only=False)
    model.load_state_dict(ck['model'])
    opt.load_state_dict(ck['optimizer'])
    rng.bit_generator.state = ck['numpy_rng']
    torch.set_rng_state(ck['torch_rng'])
    if device.type == 'cuda':
        torch.cuda.set_rng_state_all(ck['cuda_rng'])
    start, best, bad, history = ck['epoch'], ck['best'], ck['bad'], ck['history']
    log(f'RESUME epoch={start} best={best}')


def save(path, epoch):
    tmp = path.with_suffix('.partial')
    torch.save(dict(model=model.state_dict(), optimizer=opt.state_dict(), epoch=epoch,
                    best=best, bad=bad, history=history, numpy_rng=rng.bit_generator.state,
                    torch_rng=torch.get_rng_state(), cuda_rng=torch.cuda.get_rng_state_all() if device.type == 'cuda' else []), tmp)
    tmp.replace(path)


def predict(ids, condition, sampled=False):
    model.eval()
    d = np.asarray([float(f in condition.split('+')) for f in c['factors']], dtype='float32') * factor_ids
    noise = np.random.default_rng(seed_for('codex_predict', condition, *ids.tolist()))
    results = []
    with torch.no_grad():
        for begin in range(0, len(ids), 128):
            ii = ids[begin:begin + 128]
            v = model(torch.tensor(np.array(Y[ii]), device=device), torch.tensor(np.repeat(d[None], len(ii), 0), device=device)).cpu().numpy()
            result = v[:, :c['n_genes']]
            if sampled:
                result = result + noise.normal(size=result.shape).astype('float32') * np.sqrt(v[:, c['n_genes']:])
            results.append(result.astype('float32'))
    return np.concatenate(results)


write_json(out / 'architecture.json', dict(parameters=sum(v.numel() for v in model.parameters()), device=str(device),
           targets=len(target), control_cells=sum(map(len, ctrl.values())), source_target_cell_paired=False))
log(f'TRAIN {a.study}/{a.fold} device={device} treated_targets={len(target)} controls={sum(map(len, ctrl.values()))}')
max_epochs = 1 if a.smoke else c['codex_max_epochs']
if not (out / 'TRAIN_COMPLETE.json').exists():
    for epoch in range(start + 1, max_epochs + 1):
        if bad >= c['codex_patience_checks'] and start >= c['codex_min_epochs']:
            break
        model.train()
        order = rng.permutation(target)
        if a.smoke:
            order = order[:2048]
        losses = []
        tic = time.time()
        for begin in range(0, len(order), 1024):
            ids = order[begin:begin + 1024]
            contexts = obs.iloc[ids].context.to_numpy()
            sources = np.empty(len(ids), dtype=int)
            for context in np.unique(contexts):
                mask = contexts == context
                sources[mask] = rng.choice(ctrl[context], mask.sum(), replace=True)
            assert np.array_equal(obs.iloc[sources].context.to_numpy(), contexts)
            assert obs.iloc[sources].is_control.all() and not obs.iloc[ids].is_control.any()
            if epoch == 1 and begin == 0:
                pd.DataFrame(dict(source_row=sources, target_row=ids, context=contexts)).to_csv(out / 'first_batch_pairing_audit.csv', index=False)
            x = torch.tensor(np.array(Y[sources]), device=device)
            y = torch.tensor(np.array(Y[ids]), device=device)
            v = model(x, torch.tensor(D[ids], device=device))
            loss = torch.nn.functional.gaussian_nll_loss(v[:, :c['n_genes']], y, v[:, c['n_genes']:])
            assert torch.isfinite(loss)
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 100)
            opt.step()
            losses.append(float(loss.detach()))
        record = dict(epoch=epoch, nll=float(np.mean(losses)), seconds=time.time() - tic)
        if a.smoke or epoch % c['codex_validation_every_epochs'] == 0 or epoch == max_epochs:
            score = validation(predict, groups[:1] if a.smoke else groups, Y, out / f'validation_epoch_{epoch}.csv')
            assert np.isfinite(score)
            record['validation_delta_rmse'] = score
            if score < best:
                best, bad = score, 0
                history.append(record)
                save(out / 'best.pt', epoch)
                history.pop()
            else:
                bad += 1
            log(f'VALIDATION epoch={epoch} score={score:.6f} best={best:.6f} bad_checks={bad}')
        history.append(record)
        pd.DataFrame(history).to_csv(out / 'training_history.csv', index=False)
        if epoch <= 3 or epoch % 10 == 0 or a.smoke:
            log(f'epoch={epoch} NLL={record["nll"]:.6f} seconds={record["seconds"]:.1f}')
        if epoch % 5 == 0 or epoch == max_epochs or bad >= c['codex_patience_checks']:
            save(last, epoch)
        if epoch >= c['codex_min_epochs'] and bad >= c['codex_patience_checks']:
            break
    write_json(out / 'TRAIN_COMPLETE.json', dict(epochs=history[-1]['epoch'], best_validation=best, engineering=a.smoke))
if a.smoke:
    query=split['source'][:3]
    assert np.isfinite(predict(query, c['test_pairs'][a.fold][0])).all()
    write_json(out / 'SMOKE_PASS.json', dict(control_to_treated=True, independent_validation=True, finite=True, NOT_scientific_result=True))
else:
    ck = torch.load(out / 'best.pt', map_location='cpu', weights_only=False)
    model.load_state_dict(ck['model'])
    write_json(out / 'selected_checkpoint.json', dict(epoch=ck['epoch'], validation_delta_rmse=ck['best']))
    predict_test(lambda ids, cond: predict(ids, cond, sampled=True), shared, out, c, obs, a.fold, Y, mean_predict=predict)
log('DONE')
