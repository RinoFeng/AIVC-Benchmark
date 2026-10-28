from pathlib import Path
import json,time
import pandas as pd
E=Path(__file__).resolve().parents[1];R=E.parent;rows=[]
for dataset,O,models,folds in [('PBMC',R/'pbmc_main_v1_20261019',['SAMS_VAE','CODEX','CellFlow'],['singles','IFNb+IL-6','IFNb+TNFa','IFNb+IFNg']),('Norman',E/'Norman',['SAMS_VAE'],None),('ComboSciPlex',E/'ComboSciPlex',['CODEX'],None)]:
 if folds is None:
  ready=O/'shared/READY.json'
  if not ready.exists():continue
  folds=json.loads(ready.read_text())['folds']
 for model in models:
  for fold in folds:
   run=O/'runs'/model/fold;flags={k:(run/f'{tag}_COMPLETE.json').exists() for k,tag in [('trained','TRAIN'),('predicted','PREDICT'),('evaluated','EVAL')]}
   rows.append(dict(dataset=dataset,model=model,fold=fold,**flags,checkpoint_present=any(run.glob('last.*')),path=str(run)))
a=pd.DataFrame(rows);a.to_csv(E/'audit/status.tsv',sep='\t',index=False)
print(time.strftime('%F %T'));print(a[['dataset','model','fold','trained','predicted','evaluated','checkpoint_present']].to_string(index=False))
print('\nFinished / scheduled:');print(a.groupby('dataset').evaluated.agg(['sum','count']).to_string());print('Markers show completion, not process liveness. Running stage: logs/launch.log')
