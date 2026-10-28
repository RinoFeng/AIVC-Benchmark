"""Read-only audit of frozen runs and new paired summaries; no retraining."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1]
R = OUT.parent
N = R / 'new_models_benchmark_20261023'
V = R / 'benchmark_v2_20261021'
F = R / 'pbmc_followup_20261022'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def check_payloads(run, expected_genes=2000):
    manifest = pd.read_csv(run / 'prediction_manifest.csv')
    assert not manifest.duplicated(['pair', 'context']).any()
    paths = [run / name for name in manifest.file]
    assert all(p.is_file() and p.stat().st_size > 0 for p in paths), run
    # All paths are checked; first/last payloads are checked, not every cell array.
    for i in sorted(set([0, len(paths)-1])):
        with np.load(paths[i], allow_pickle=False) as z:
            pair = manifest.iloc[i].pair
            for key in [pair, *pair.split('+')]:
                x = z[key]
                assert x.ndim == 2 and x.shape[1] == expected_genes
                assert np.isfinite(x).all(), paths[i]
            assert z[pair].shape[0] == len(z['control_rows'])
    return manifest


def main():
    for folder in ['audit', 'tables']:
        (OUT / folder).mkdir(exist_ok=True)
    records, failures, provenance, splits = [], [], [], []
    configurations = [('PBMC', V/'PBMC/shared', V/'PBMC/runs/CODEX', ['selected']),
        ('PBMC', V/'PBMC/shared', V/'PBMC/runs/CellFlow', ['budget100k','selected500k']),
        ('ComboSciPlex', V/'ComboSciPlex/shared', V/'ComboSciPlex/runs/CODEX', ['selected']),
        ('Norman', R/'execution_20261020/Norman/shared', R/'execution_20261020/Norman/runs/SAMS_VAE', ['selected']),
        ('Norman', R/'execution_20261020/Norman/shared', N/'runs/PerturbNet', ['selected']),
        ('ComboSciPlex', V/'ComboSciPlex/shared', N/'runs/scBalFlow', ['selected'])]
    checked_shared = set()
    for dataset, shared, base, outputs in configurations:
        ready = json.loads((shared/'READY.json').read_text())
        if shared not in checked_shared:
            obs = pd.read_csv(shared/'obs.tsv', sep='\t', index_col=0)
            for fold in ready['folds']:
                with np.load(shared/fold/'indices.npz') as z:
                    tr, va, te = (z[k] for k in ['train','validation','test'])
                    assert not (set(tr)&set(va) or set(tr)&set(te) or set(va)&set(te))
                    train_conditions = set(obs.iloc[tr].condition)
                    test_conditions = set(obs.iloc[te].condition)
                    assert not test_conditions & (train_conditions | set(obs.iloc[va].condition))
                    if fold == 'singles':
                        assert not any('+' in s for s in train_conditions)
                    assert all(set(p.split('+')) <= train_conditions for p in test_conditions)
                    splits.append(dict(dataset=dataset, fold=fold, train=len(tr), validation=len(va),
                                       test=len(te), test_pairs=len(test_conditions), gene_hash=ready['gene_hash']))
            checked_shared.add(shared)
            provenance.append(dict(path=str(shared/'READY.json'),sha256=sha(shared/'READY.json')))
        for fold in ready['folds']:
            for output in outputs:
                train_dir = base/fold
                run = train_dir/output if base.name == 'CellFlow' else train_dir
                rec = dict(dataset=dataset, model=base.name, fold=fold, output=output, path=str(run))
                try:
                    for p in [train_dir/'TRAIN_COMPLETE.json', run/'PREDICT_COMPLETE.json', run/'EVAL_COMPLETE.json']:
                        json.loads(p.read_text())
                    # SAMS historical evaluator predates the intrinsic-interaction fix.
                    metrics_run = N/'comparators/SAMS_VAE'/fold if base.name == 'SAMS_VAE' else run
                    json.loads((metrics_run/'EVAL_COMPLETE.json').read_text())
                    df = pd.read_csv(metrics_run/'metrics.csv')
                    manifest = check_payloads(run)
                    assert len(df) == len(manifest)
                    assert set(zip(df.pair,df.context)) == set(zip(manifest.pair,manifest.context))
                    assert not df.duplicated(['pair','context']).any()
                    main_rows = df.coverage.eq('four_arms_ge20')
                    for metric in ['delta_rmse','delta_cosine','gain_vs_additive','gain_vs_zero_interaction']:
                        assert np.isfinite(df.loc[main_rows, metric]).all(), metric
                    assert (df.delta_rmse.dropna() >= 0).all()
                    assert (df.delta_cosine.dropna().abs() <= 1.00001).all()
                    rec.update(status='verified', rows=len(df), main_rows=int(main_rows.sum()),
                               predicted_files=len(manifest), metrics_path=str(metrics_run/'metrics.csv'),
                               metrics_sha256=sha(metrics_run/'metrics.csv'))
                except Exception as e:
                    rec.update(status='failed_audit', error=f'{type(e).__name__}: {e}')
                    failures.append(rec)
                records.append(rec)
    pd.DataFrame(records).to_csv(OUT/'audit/main_run_audit.csv', index=False)
    pd.DataFrame(splits).to_csv(OUT/'tables/frozen_splits.csv', index=False)
    follow = []
    for study in ['early','donor_H1','donor_H2','donor_H3','known_type_day']:
        c = json.loads((F/'studies'/study/'READY.json').read_text())
        for model in ['CODEX','CellFlow']:
            if study == 'known_type_day' and model == 'CODEX':
                continue
            for seed in c['seeds']:
                for fold in c['folds']:
                    run = F/'runs'/study/model/f'seed_{seed}'/fold
                    rec = dict(study=study, model=model, seed=seed, fold=fold, path=str(run))
                    try:
                        json.loads((run/'TRAIN_COMPLETE.json').read_text())
                        done = json.loads((run/'EVALUATION_COMPLETE.json').read_text())
                        df = pd.read_csv(run/'metrics.csv')
                        assert len(df) == done['rows']
                        main_rows = df.main.fillna(False).astype(bool)
                        assert int(main_rows.sum()) == done['main_rows']
                        assert np.isfinite(df.loc[main_rows,['response_rmse','increment_rmse','interaction_rmse']]).all().all()
                        for output in (['budget100k','selected100k'] if model == 'CellFlow' else ['.']):
                            json.loads((run/output/'PREDICT_COMPLETE.json').read_text())
                            check_payloads(run/output)
                        rec.update(status='verified', rows=len(df), main_rows=int(main_rows.sum()),
                                   metrics_sha256=sha(run/'metrics.csv'))
                    except Exception as e:
                        rec.update(status='failed_audit', error=f'{type(e).__name__}: {e}')
                        failures.append(rec)
                    follow.append(rec)
    pd.DataFrame(follow).to_csv(OUT/'audit/followup_run_audit.csv',index=False)
    (OUT/'audit/failures.json').write_text(json.dumps(failures, indent=2)+'\n')
    if failures:
        raise RuntimeError(f'{len(failures)} failed audits; inspect audit/failures.json')

    # Recompute all/new comparisons from the same evaluator, on matched support.
    compare, pairs, comparisons, layers, coverage = [], [], [], [], []
    for dataset in ['Norman','ComboSciPlex']:
        source = N/'reports'/dataset/'all_models_conditions.csv'
        raw = pd.read_csv(source)
        provenance.append(dict(path=str(source),sha256=sha(source)))
        assert not raw.duplicated(['model','task','pair','context']).any()
        for (model,task), sub in raw.groupby(['model','task']):
            coverage.append(dict(dataset=dataset, model=model,task=task, total_groups=len(sub),
                main_groups=int(sub.coverage.eq('four_arms_ge20').sum()),
                all_pairs=sub.pair.nunique(),main_pairs=sub.loc[sub.coverage.eq('four_arms_ge20'),'pair'].nunique()))
        for scope in ['main','all']:
            df = raw[raw.coverage.eq('four_arms_ge20')] if scope == 'main' else raw
            measures = ['delta_rmse','delta_cosine','additive_rmse','A_only_rmse','B_only_rmse','identity_rmse',
                        'gain_vs_additive','gain_vs_zero_interaction','interaction_model_intrinsic_rmse',
                        'signed_effect_recovery_at_100','signed_effect_recovery_at_500','energy_pca_biased',
                        'mmd_pca_biased','sliced_wasserstein_pca','real_deg','pred_deg','deg_precision','deg_recall',
                        'pred_negative_fraction']
            means = df.groupby(['model','task','pair'])[measures].mean().reset_index()
            means['dataset'], means['scope'] = dataset, scope
            pairs.append(means)
            for (model,task), sub in means.groupby(['model','task']):
                row = dict(dataset=dataset,scope=scope,model=model,task=task,n_pairs=len(sub),**sub[measures].mean().to_dict())
                for metric in ['gain_vs_additive','gain_vs_zero_interaction']:
                    v = sub[metric].dropna().to_numpy()
                    rng = np.random.default_rng(42)
                    boot = rng.choice(v,(2000,len(v)),replace=True).mean(1)
                    row[metric+'_lo'],row[metric+'_hi'] = np.quantile(boot,[.025,.975])
                    row[metric+'_winning_pairs'] = int((v>0).sum())
                compare.append(row)
            if scope == 'main':
                new, old = ('PerturbNet','SAMS_VAE') if dataset=='Norman' else ('scBalFlow','CODEX')
                for task, t in df.groupby('task'):
                    a=t[t.model==new]; b=t[t.model==old]
                    assert set(zip(a.pair,a.context)) == set(zip(b.pair,b.context))
                    matched=a.merge(b,on=['pair','context'],suffixes=('_new','_old'),validate='one_to_one')
                    matched['improvement']=matched.delta_rmse_old-matched.delta_rmse_new
                    gain=matched.groupby('pair').improvement.mean().to_numpy()
                    boot=np.random.default_rng(42).choice(gain,(2000,len(gain)),replace=True).mean(1)
                    comparisons.append(dict(dataset=dataset,task=task,new_model=new,comparator=old,n_pairs=len(gain),
                        rmse_improvement_new=float(gain.mean()),lo=float(np.quantile(boot,.025)),hi=float(np.quantile(boot,.975)),
                        winning_pairs=int((gain>0).sum())))
    pd.DataFrame(compare).to_csv(OUT/'tables/new_models_all_layers.csv',index=False)
    pd.concat(pairs).to_csv(OUT/'tables/new_models_pair_metrics.csv',index=False)
    pd.DataFrame(comparisons).to_csv(OUT/'tables/paired_model_differences.csv',index=False)
    pd.DataFrame(coverage).to_csv(OUT/'tables/new_models_coverage.csv',index=False)
    provenance += [dict(path=str(p), sha256=sha(p)) for p in [
        R/'benchmark_plan_20261020/组合扰动预测测评方案_带教汇报简版_zh.md',
        V/'report/macro.csv', F/'report/followup_seed_macro.csv', F/'steps123/increment_macro.csv']]
    (OUT/'audit/source_hashes.json').write_text(json.dumps(provenance,indent=2)+'\n')
    status=dict(date='2026-10-27',main_outputs=len(records),followup_train_eval_runs=len(follow),
        failures=len(failures),scope='Read-only files, markers, split exclusion, metric finite/range and manifest coverage. All prediction paths checked; first/last NPZ per output checked, NOT all payloads.',
        MAP='Blocked: official components unavailable; not retrained or substituted',
        CINEMA_OT='Not a main predictor: native synergy needs AB; matched-additive ICA gate failed')
    (OUT/'audit/COMPLETE.json').write_text(json.dumps(status,indent=2)+'\n')
    print(json.dumps(status,indent=2),flush=True)


if __name__ == '__main__':
    main()
