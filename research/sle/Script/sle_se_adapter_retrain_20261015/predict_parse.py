"""All held-out Parse cells for group means and all PBS controls for prediction."""
import numpy as np,pandas as pd,torch
import runtime as p
from state_common import *

def infer(m,z,ct,pl,cl):
    out=np.zeros((len(pl),2058),dtype='float64');r=np.random.default_rng(42)
    # No duplicated padding during inference; all input controls are retained.
    parts=np.array_split(r.permutation(len(z)),int(np.ceil(len(z)/512)))
    with torch.inference_mode():
        for ids in parts:
            n=len(ids);m.cell_sentence_len=n
            for j,q in enumerate(pl):
                v=m(p.batch(z[ids][None],[ct],[q],cl,pl)).reshape(n,2058).cpu().numpy();out[j]+=v.sum(0)
    return out/len(z)

def main():
    m,c,mu,sd=p.load();o,z=p.data();g=p.groups(o);cl=c['cell_types'];pl=c['cytokines'];pbs=pl.index('PBS');means={}
    for k,ids in g.items():means[k]=(np.asarray(z[ids],dtype='float64').mean(0)-mu)/sd
    refs={}
    for ct in cl:
        for q in pl:
            v=[means[(d,ct,q)]-means[(d,ct,'PBS')] for d in sorted(TRAIN) if (d,ct,q) in g and (d,ct,'PBS') in g]
            if v:refs[(ct,q)]=np.mean(v,0)
    rows=[]
    for k,ids in g.items():
        d,ct,q=k
        if d not in TEST or q!='PBS':continue
        pred=infer(m,(np.asarray(z[ids])-mu)/sd,ct,pl,cl);delta=pred-pred[pbs]
        for j,q in enumerate(pl):
            if q=='PBS' or (d,ct,q) not in g or (ct,q) not in refs:continue
            real=means[(d,ct,q)]-means[k]
            for name,v in [('State_SE_Healthy',delta[j]),('Parse_train_transfer',refs[(ct,q)]),('No_change',np.zeros(2058))]:rows.append(dict(donor=d,cell_type=ct,cytokine=q,method=name,n_control=len(ids),n_real=len(g[(d,ct,q)]),**p.scores(real[:2048],v[:2048])))
        pd.DataFrame(rows).to_csv(ROOT/'parse_test_metrics.partial.csv',index=False);log(f'Parse full-control evaluation {d} {ct} complete')
    df=pd.DataFrame(rows);df.to_csv(ROOT/'parse_test_metrics.csv',index=False)
    df.groupby(['method','donor','cell_type'])[['cosine','distance_gain']].mean().groupby(['method','donor']).mean().groupby('method').mean().to_csv(ROOT/'parse_test_summary.csv')
    write_json(ROOT/'PARSE_TEST_COMPLETE.json',{'checkpoint_step':c['step'],'all_test_cells':True,'all_PBS_controls':True,'set_max':512})
if __name__=='__main__':
    if not (ROOT/'PARSE_TEST_COMPLETE.json').exists():main()
