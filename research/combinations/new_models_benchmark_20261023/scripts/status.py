"""Report completion evidence from files/logs, without process inspection."""
import json
from common import ROOT

for model, folds in [('PerturbNet',['singles',*[f'pair_fold_{i}' for i in range(1,6)]]),
                     ('scBalFlow',['singles',*[f'loco_{i}' for i in range(1,8)]])]:
    print('\n'+model)
    for fold in folds:
        p=ROOT/'runs'/model/fold
        if (p/'EVAL_COMPLETE.json').exists(): state='evaluation complete'
        elif (p/'PREDICT_COMPLETE.json').exists(): state='prediction complete; evaluation not complete'
        elif (p/'TRAIN_COMPLETE.json').exists(): state='training complete; prediction not complete'
        elif (p/'contract.json').exists(): state='started; no completion marker (not a liveness claim)'
        else: state='not started'
        last=''
        history=p/'history.jsonl'
        if history.exists():
            for line in reversed(history.read_text().splitlines()):
                try:
                    r=json.loads(line);last=f' last: {r["stage"]} epoch={r["epoch"]} val={r["val"]}'
                    break
                except (ValueError,KeyError):continue
        print(f'  {fold:15s} {state}{last}')
print('\nMAP: see audit/MAP/status.json; no formal training launched.')
last_exit=ROOT/'logs/last_exit.txt'
if last_exit.exists():print(last_exit.read_text())
