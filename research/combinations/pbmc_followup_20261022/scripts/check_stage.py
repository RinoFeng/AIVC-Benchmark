import argparse,json
from common import ROOT,write_json
p=argparse.ArgumentParser();p.add_argument('--stage',type=int,choices=[4,5],required=True);a=p.parse_args()
studies=['early'] if a.stage==4 else ['donor_H1','donor_H2','donor_H3','known_type_day']
done=[]
for study in studies:
    c=json.loads((ROOT/'studies'/study/'READY.json').read_text())
    for model in ['CODEX','CellFlow']:
        if study=='known_type_day' and model=='CODEX':continue
        for seed in c['seeds']:
            for fold in c['folds']:
                d=ROOT/'runs'/study/model/f'seed_{seed}'/fold
                assert (d/'TRAIN_COMPLETE.json').exists() and (d/'EVALUATION_COMPLETE.json').exists(),d
                done.append(str(d))
write_json(ROOT/f'STAGE{a.stage}_COMPLETE.json',dict(completed_runs=done,n=len(done)))
