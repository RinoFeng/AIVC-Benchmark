"""Validate final report links, coverage, OOF support, and tie handling."""
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from oneil_baselines import tied_top_precision

O = Path(__file__).resolve().parents[1]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    report=O/'组合扰动预测测评_最终汇总与完成审计_zh.md'
    text=report.read_text()
    assert not re.search(r'\bMAP\b',text), 'Unassessed model leaked back into report'
    assert all('Dong/CINEMA-OT PBMC' in line for line in text.splitlines() if 'CINEMA-OT' in line), 'Only the dataset name should remain'
    displayed=pd.read_csv(O/'tables/completed_evaluations.csv')
    assert len(displayed)==6 and displayed['状态'].isin(['完成','条件表达任务完成','本次补完首轮']).all()
    for model in ['CellFlow','CODEX','SAMS-VAE','PerturbNet','scBalFlow']:
        assert f'| {model} |' in text, f'Completed model removed: {model}'
    links=re.findall(r'\]\(([^)]+)\)',text)
    for link in links:
        if not link.startswith(('http://','https://','#')):
            assert (O/link.split('#')[0]).exists(), link
    assert len(list((O/'figures').glob('*.png')))==6
    assert len(list((O/'figures').glob('*.pdf')))==6
    audit=json.loads((O/'audit/COMPLETE.json').read_text())
    assert audit['failures']==0 and audit['main_outputs']==40 and audit['followup_train_eval_runs']==52
    c=json.loads((O/'oneil/contract.json').read_text())
    assert sha(O/'scripts/oneil_baselines.py')==c['code_sha256']
    assert sha(O.parent/'data/ONeil/labels.csv')==c['input_sha256']
    raw=pd.read_csv(O/'oneil/deduplicated_labels_frozen_folds.csv')
    pred=pd.read_csv(O/'oneil/oof_predictions.csv')
    assert len(raw)==22737 and raw.pair.nunique()==583
    for model, group in pred.groupby('model'):
        assert len(group)==len(raw)
        assert not group.duplicated(['pair','cell_line']).any()
        assert set(zip(group.pair,group.cell_line))==set(zip(raw.pair,raw.cell_line))
        assert (group.fold==group.test_fold).all()
        assert group.groupby('pair').test_fold.nunique().eq(1).all()
        assert np.isfinite(group.predicted).all()
    fm=pd.read_csv(O/'oneil/fold_metrics.csv')
    assert len(fm)==20
    assert np.allclose(fm[fm.model=='train_mean'].enrichment_top10pct,1)
    toy=pd.DataFrame({'predicted':[1,1,1,1],'synergy':[0,0,5,5],
                      'high_score_train_threshold':[2]*4})
    assert tied_top_precision(toy,1)==.5
    assert tied_top_precision(toy.sample(frac=1,random_state=1),2)==.5
    for ds in ['Norman','ComboSciPlex']:
        current=pd.read_csv(O/'tables/new_models_all_layers.csv')
        current=current[(current.dataset==ds)&(current.scope=='main')]
        old=pd.read_csv(O.parent/'new_models_benchmark_20261023/reports'/ds/'model_comparison.csv')
        joined=current.merge(old,on=['model','task'],validate='one_to_one',suffixes=('_current','_source'))
        assert len(joined)==4
        for m in ['delta_rmse','delta_cosine','gain_vs_additive','gain_vs_zero_interaction']:
            assert np.allclose(joined[m+'_current'],joined[m+'_source'],atol=1e-10)
    entries=[]
    for folder in ['scripts','audit','tables','figures','oneil']:
        for path in sorted((O/folder).glob('*')):
            if path.is_file() and path.name!='FINAL_VALIDATION.json':
                entries.append(dict(path=str(path.relative_to(O)),bytes=path.stat().st_size,sha256=sha(path)))
    entries += [dict(path=report.name,bytes=report.stat().st_size,sha256=sha(report))]
    pd.DataFrame(entries).to_csv(O/'artifact_manifest.csv',index=False)
    result=dict(status='pass',date='2026-10-28',results_audit_date='2026-10-27',
                report_scope='Completed formal evaluations only; historical blockers retained in audit ledger',
                local_links_checked=len(links),
                figure_pairs=6,expression_outputs=40,pbmc_followups=52,oneil_outer_folds=5,
                oneil_models=4,report=str(report),all_planned_extensions_complete=False,
                remaining=['MAP upstream blockers','CINEMA_OT numerical extension',
                           'drug dose/time provenance','additional seeds/new-component/dose/cell generalization',
                           'deep functional models/external validation'])
    (O/'audit/FINAL_VALIDATION.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
