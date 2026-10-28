"""Fold-isolated PerturbNet adaptation using official VAE/flow modules.

Only GO annotation encoder weights are reused. No response-trained weights,
test counts, or test library sizes enter fitting or generation.
"""
import argparse
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import torch
from scvi.core.modules import VAE
from scvi.core.distributions import ZeroInflatedNegativeBinomial
from perturbnet.genotypevae.genotypeVAE import GenotypeVAE
from perturbnet.net2net.modules.flow.flatflow import ConditionalFlatCouplingFlow
from common import ROOT, RESOURCES, log, sha, write_json, require_contract, seed_for


def save_pt(path, value):
    tmp = path.with_suffix('.partial.pt')
    torch.save(value, tmp)
    tmp.replace(path)


def batches(ids, size):
    parts = list(np.array_split(ids, max(1, int(np.ceil(len(ids) / size)))))
    if len(parts) > 1 and len(parts[-1]) == 1:
        parts[-2] = np.concatenate(parts[-2:])
        parts.pop()
    return parts


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--fold', required=True)
    p.add_argument('--smoke', action='store_true')
    a = p.parse_args()
    shared = RESOURCES / 'execution_20261020/Norman/shared'
    assets = RESOURCES / 'acquisition_20261022/assets/PerturbNet'
    out = ROOT / ('engineering' if a.smoke else 'runs') / 'PerturbNet' / a.fold
    out.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(8)
    torch.manual_seed(42)
    np.random.seed(42)
    assert torch.cuda.is_available(), 'Formal and engineering runs require CUDA'
    device = torch.device('cuda')
    cfg = dict(model='PerturbNet', dataset='Norman', fold=a.fold, seed=42,
        cell_epochs=2 if a.smoke else 700, flow_epochs=2 if a.smoke else 50,
        cell_batch=128, flow_batch=128, cell_lr=1e-3, flow_lr=4.5e-6,
        cell_latent=10, cell_hidden=128, cell_layers=1, n_flows=20,
        flow_hidden=1024, flow_depth=2, condition_dim=10,
        cell_selection='minimum validation negative ELBO with full KL',
        flow_selection='minimum validation NLL, fixed posterior RNG',
        genotype='frozen author GO-only GenotypeVAE; OR-union of single GO features',
        batch='no technical batch covariate, consistent with author Norman default',
        normalization='sampled selected-gene ZINB counts / source control full library * 10000, log1p',
        inference='conditional generation; source control library only, NOT control-state translation',
        smoke=a.smoke, ready_hash=sha(shared/'READY.json'),
        split_hash=sha(shared/a.fold/'indices.npz'), code_hash=sha(__file__),
        genotype_hash=sha(assets/'pretrained_model/genotypeVAE/model_params.pt'))
    require_contract(out/'contract.json', cfg)
    if (out/'PREDICT_COMPLETE.json').exists():
        log(f'Already complete: {out}')
        return
    obs = pd.read_csv(shared/'obs.tsv', sep='\t', index_col=0)
    split = np.load(shared/a.fold/'indices.npz')
    train, val, test = (split[k] for k in ['train', 'validation', 'test'])
    assert not (set(train)&set(val) or set(train)&set(test) or set(val)&set(test))
    if a.smoke:
        train, val = train[:256], val[:128]
    # Feature annotations only: no example expression is loaded or used.
    example = ad.read_h5ad(assets/'example_data/Norman_example.h5ad', backed='r')
    def canonical(s):
        return 'NOSTIMULATION' if s == 'ctrl' else '+'.join(sorted(v.upper() for v in s.split('/') if v != 'ctrl'))
    feature_names = [canonical(s) for s in example.uns['ordered_all_trt']]
    assert len(set(feature_names)) == len(feature_names)
    features = np.asarray(example.uns['ordered_all_onehot'], dtype='float32')
    lookup = dict(zip(feature_names, features))
    conditions = sorted(obs.condition.unique())
    onehot = []
    for name in conditions:
        key = '+'.join(sorted(name.upper().split('+')))
        x = lookup[key]
        if '+' in key:
            parts = key.split('+')
            assert np.array_equal(x, np.maximum(lookup[parts[0]], lookup[parts[1]]))
        onehot.append(x)
    example.file.close()
    labels = {s: i for i, s in enumerate(conditions)}
    cond_ids = obs.condition.map(labels).to_numpy()
    genotype = GenotypeVAE().to(device)
    genotype.load_state_dict(torch.load(assets/'pretrained_model/genotypeVAE/model_params.pt', map_location=device, weights_only=True))
    genotype.eval()
    with torch.no_grad():
        _, cm, cv, _ = genotype(torch.tensor(np.stack(onehot), device=device))
        cs = torch.exp(cv * .5) * .01
    del genotype
    counts = sparse.load_npz(shared/'counts.npz').tocsr()
    library_full = np.load(shared/'library_full.npy')
    assert counts.shape == (len(obs), 2000) and np.isfinite(counts.data).all() and (counts.data >= 0).all()
    assert np.allclose(counts.data, np.round(counts.data)), 'VAE needs raw integer counts'
    selected_library = np.asarray(counts.sum(1)).ravel()
    assert np.all(library_full >= selected_library - 1)
    loglib = np.log(np.maximum(selected_library[train], 1))
    prior_mean, prior_var = float(loglib.mean()), max(float(loglib.var()), 1e-4)
    write_json(out/'input_audit.json', dict(train=len(train), validation=len(val), test=len(test),
        genes=2000, annotations=len(conditions), annotation_union_verified=True,
        library_prior_train_only=[prior_mean, prior_var],
        selected_library_median=float(np.median(selected_library[train])),
        source_library_median=float(np.median(library_full[train]))))
    # Preload train/validation selected counts only (~1 GiB); no test tensors.
    fit_ids = np.concatenate([train, val])
    xfit = torch.tensor(counts[fit_ids].toarray(), dtype=torch.float32, device=device)
    pos = np.full(len(obs), -1, dtype=np.int64)
    pos[fit_ids] = np.arange(len(fit_ids))
    cell = VAE(n_input=2000).to(device)
    flow = ConditionalFlatCouplingFlow(conditioning_dim=10, embedding_dim=10, conditioning_depth=2,
        n_flows=20, in_channels=10, hidden_dim=1024, hidden_depth=2,
        activation='none', conditioner_use_bn=True).to(device)
    write_json(out/'parameter_counts.json', dict(cell=sum(v.numel() for v in cell.parameters()),
        flow=sum(v.numel() for v in flow.parameters()), gpu=torch.cuda.get_device_name()))
    log(f'START {a.fold} train={len(train)} val={len(val)} device={torch.cuda.get_device_name()}')
    cache = {}
    for stage, model in [('cell', cell), ('flow', flow)]:
        if stage == 'flow':
            cell.eval()
            with torch.no_grad():
                qm, qs = [], []
                for ids in batches(np.arange(len(fit_ids)), 1024):
                    v = cell.inference(xfit[ids])
                    qm.append(v['qz_m']); qs.append(v['qz_v'].sqrt())
                cache['qm'], cache['qs'] = torch.cat(qm), torch.cat(qs)
        epochs = cfg[stage+'_epochs']
        opt = torch.optim.Adam(model.parameters(), lr=cfg[stage+'_lr'],
            **(dict(betas=(.5,.9), amsgrad=True) if stage == 'flow' else {}))
        last, bestpath = out/f'{stage}_last.pt', out/f'{stage}_best.pt'
        start, best = 1, float('inf')
        if last.exists():
            ck = torch.load(last, map_location=device, weights_only=False)
            model.load_state_dict(ck['model']); opt.load_state_dict(ck['optimizer'])
            start, best = ck['epoch']+1, ck['best']
        def objective(ids, kl_weight):
            ip = pos[ids]
            if stage == 'cell':
                x = xfit[ip]
                rec, kl, _ = cell(x, torch.full((len(ids),1), prior_mean, device=device),
                    torch.full((len(ids),1), prior_var, device=device))
                return (rec + kl_weight * kl).mean()
            z = cache['qm'][ip] + torch.randn_like(cache['qs'][ip]) * cache['qs'][ip]
            ci = cond_ids[ids]
            cond = cm[ci] + torch.randn_like(cs[ci])*cs[ci]
            zz, ld = flow(z[:,:,None,None], cond)
            return (.5 * zz.flatten(1).square().sum(1) - ld).mean()
        for epoch in range(start, epochs+1):
            begun = time.time()
            torch.manual_seed(seed_for(stage, epoch))
            order = np.random.default_rng(seed_for(stage, epoch)).permutation(train)
            model.train()
            total = 0.
            for ids in batches(order, cfg[stage+'_batch']):
                loss = objective(ids, min(epoch/400., 1.) if stage == 'cell' else 1.)
                assert torch.isfinite(loss), f'Nonfinite {stage} epoch={epoch}'
                opt.zero_grad(); loss.backward(); opt.step()
                total += loss.item()*len(ids)
            model.eval()
            torch.manual_seed(424242)
            with torch.no_grad():
                vl = sum(objective(ids, 1.).item()*len(ids) for ids in batches(val, 512))/len(val)
            assert np.isfinite(vl)
            if vl < best:
                best = vl
                save_pt(bestpath, dict(epoch=epoch, model=model.state_dict(), val=vl))
            save_pt(last, dict(epoch=epoch, model=model.state_dict(), optimizer=opt.state_dict(), best=best))
            record = dict(stage=stage, epoch=epoch, train=total/len(train), val=vl, best=best, seconds=time.time()-begun)
            with (out/'history.jsonl').open('a') as f:
                f.write(json.dumps(record)+'\n')
            log(json.dumps(record))
        model.load_state_dict(torch.load(bestpath, map_location=device, weights_only=False)['model'])
        model.eval()
    write_json(out/'TRAIN_COMPLETE.json', dict(smoke=a.smoke, contract_hash=sha(out/'contract.json')))
    with torch.no_grad():
        def predict(condition, ids, seed):
            torch.manual_seed(seed)
            ci = labels[condition]
            cond = cm[ci].expand(len(ids),-1) + torch.randn(len(ids),10,device=device)*cs[ci]
            z = flow.sample(cond).reshape(len(ids),10)
            # Observed library from the supplied control, not held-out treated cells.
            lib = torch.tensor(np.log(np.maximum(selected_library[ids],1))[:,None],device=device,dtype=torch.float32)
            _, _, rate, dropout = cell.decoder('gene',z,lib,None,None)
            raw = ZeroInflatedNegativeBinomial(mu=rate,theta=cell.px_r.exp(),zi_logits=dropout).sample()
            pred = np.log1p(raw.cpu().numpy() * (10000/library_full[ids,None])).astype('float32')
            assert np.isfinite(pred).all() and (pred>=0).all()
            return pred
        if a.smoke:
            ids = train[:8]
            pred = predict(conditions[0],ids,42)
            write_json(out/'SMOKE_COMPLETE.json',dict(shape=list(pred.shape),finite=True,scope='2 epochs; NOT scientific results'))
            return
        manifests = []
        ready = json.loads((shared/'READY.json').read_text())
        groups = obs.iloc[test].groupby(['condition','context']).size()
        for (pair,ctx), _ in groups.items():
            assert '+' in pair
            ctrl = train[(obs.iloc[train].condition=='Nostimulation') & (obs.iloc[train].context==ctx)]
            assert len(ctrl)>0
            rng = np.random.default_rng(seed_for(pair,ctx))
            ids = rng.choice(ctrl, min(len(ctrl),ready['prediction_cells_cap']), replace=False)
            result = {'control_rows':ids}
            for arm in [*pair.split('+'),pair]:
                # Shared random seed improves variance of intrinsic AB-A-B residuals.
                result[arm] = predict(arm,ids,seed_for('prediction',pair,ctx))
            fn = f'pred_{len(manifests):04d}.npz'
            tmp = out/(fn+'.partial.npz')
            np.savez_compressed(tmp, **result); tmp.replace(out/fn)
            manifests.append(dict(pair=pair,context=ctx,file=fn))
            log(f'PREDICT {pair} {ctx} n={len(ids)}')
        pd.DataFrame(manifests).to_csv(out/'prediction_manifest.csv',index=False)
        write_json(out/'PREDICT_COMPLETE.json',dict(groups=len(manifests),contract_hash=sha(out/'contract.json')))


if __name__ == '__main__':
    main()
