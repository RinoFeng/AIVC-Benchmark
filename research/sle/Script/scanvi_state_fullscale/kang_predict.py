import os,sys,json
from pathlib import Path
import numpy as np,pandas as pd,torch
sys.path.insert(0,'/data/zyfeng/State/Script/scanvi_state_pilot')
import runtime as p
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831');K=BASE/'scanvi_state_kang_20261008';p.R=Path(os.environ.get('STATE_RUN',str(p.R)));out=p.R/'kang';out.mkdir(exist_ok=True)
m,c,mu,sd=p.load();cl=c['cell_types'];pl=c['cytokines'];o=pd.read_csv(K/'metadata.tsv.gz',sep='\t',index_col=0).reset_index(names='barcode');o.donor=o.donor.astype(str);lat=dict(np.load(K/'kang_latents.npz'));po,pz=p.data();px=(pz-mu)/sd;pg=p.groups(po);rows=[];cellpred=[];predmeta=[]
for domain in ['SLE','Parse']:
    x=(lat[domain]-mu)/sd
    for (d,ct),group in o.groupby(['donor','cell_type'],sort=True):
        ids=group.index[group.stim.eq('ctrl')].to_numpy();stim=group.index[group.stim.eq('stim')].to_numpy();assert len(ids)>0 and len(stim)>0
        parts=np.array_split(np.random.default_rng(42).permutation(ids),int(np.ceil(len(ids)/512)));pred=[]
        for part in parts:
            n=len(part);m.cell_sentence_len=n;b=p.batch(np.tile(x[part][None],(2,1,1)),[ct]*2,['PBS','IFN-beta'],cl,pl)
            # p.batch expects full vocabulary for valid onehot dimensions.
            with torch.inference_mode():v=m(b).reshape(2,n,128).cpu().numpy()
            pred.append(v)
            if domain=='SLE':
                for j,condition in enumerate(['PBS','IFN-beta']):
                    cellpred.extend(v[j]*sd+mu);predmeta.extend(dict(donor=d,cell_type=ct,condition=condition,barcode=o.iloc[i].barcode) for i in part)
        means=np.concatenate(pred,axis=1).mean(1);real=x[stim].mean(0)-x[ids].mean(0)
        ref=[]
        for k in pg:
            if k[1:]==(ct,'IFN-beta') and po.iloc[pg[k][0]].split=='train':ref.append(px[pg[k]].mean(0)-px[pg[(k[0],ct,'PBS')]].mean(0))
        assert len(ref)>0
        for method,delta in [('State_scANVI',means[1]-means[0]),('Parse_train_transfer',np.mean(ref,0)),('No_change',np.zeros(128))]:rows.append(dict(domain=domain,donor=d,cell_type=ct,method=method,n_ctrl=len(ids),n_stim=len(stim),eligible=min(len(ids),len(stim))>=20,n_parse_reference_donors=len(ref),**p.scores(real,delta)))
        p.log(f'Kang {domain} {d} {ct} done')
a=pd.DataFrame(rows);a.to_csv(out/'latent_metrics.csv',index=False);summary=a[a.eligible].groupby(['domain','method','donor'])[['cosine','distance_gain']].mean().groupby(['domain','method']).mean();summary.to_csv(out/'latent_summary.csv');np.save(out/'predicted_cell_latents.npy',np.asarray(cellpred,dtype='float32'));pd.DataFrame(predmeta).to_csv(out/'predicted_cell_metadata.csv',index=False);print(summary.to_string());(out/'PREDICTION_COMPLETE.json').write_text(json.dumps({'checkpoint_step':int(c['step']),'all_cells':4440,'set_size':512,'no_fit_on_Kang':True},indent=2))
