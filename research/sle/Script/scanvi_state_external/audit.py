"""Engineering audit, distinct from predictive-validity gates."""
import sys,json,hashlib,copy
from pathlib import Path
import numpy as np,pandas as pd,torch
sys.path.insert(0,'/data/zyfeng/State/Script/scanvi_state_pilot')
import pilot as p
B=Path('/data/zyfeng/State/results/sle_external_validation_20260831');K=B/'scanvi_state_kang_20261008';DEST=B/'scanvi_state_100k_20261008'
def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for v in iter(lambda:f.read(8*1024**2),b''):h.update(v)
    return h.hexdigest()
o,z=p.data();s=np.load(p.R/'scaler.npz');mask=o.split.eq('train').to_numpy();assert np.allclose(s['mean'],z[mask].mean(0));assert np.allclose(s['scale'],np.maximum(z[mask].std(0),1e-3));assert not set(o[o.split=='train'].donor)&set(o[o.split!='train'].donor)
refmanifest=json.load(open(p.REF/'COMPLETE.json'));assert refmanifest['n_parse_fit']==int(mask.sum());fit=pd.read_csv(p.REF/'sle_fit_selected_cells.tsv.gz',sep='\t');assert fit.analysis_state.eq('Healthy').all();assert fit.Processing_Cohort.astype(str).str.removesuffix('.0').isin(['1','2','3']).all()
meta=pd.read_csv(K/'metadata.tsv.gz',sep='\t',index_col=0);a=dict(np.load(K/'kang_latents.npz'));assert meta.index.is_unique and len(meta)==8977;assert meta.stim.eq('ctrl').sum()==4440;assert all(v.shape==(8977,128) and np.isfinite(v).all() for v in a.values())
m,c,mu,sd=p.load();assert isinstance(m.relu,torch.nn.Identity) and m.gene_decoder is None;ids=meta.index[meta.stim.eq('ctrl')&meta.cell_type.eq('CD14 Mono')][:32];ix=meta.index.get_indexer(ids);x=(a['SLE'][ix]-mu)/sd;m.cell_sentence_len=32;b=p.batch(np.tile(x[None],(2,1,1)),['CD14 Mono']*2,['PBS']*2,c['cell_types'],c['cytokines'])
with torch.inference_mode():v=m(b).reshape(2,32,128).cpu().numpy()
err=float(abs(v[0]-v[1]).max());assert err<1e-5 and np.isfinite(v).all();assert (v<0).any()
lf=pd.read_csv(p.R/'kang/latent_metrics.csv');gf=pd.read_csv(p.R/'kang/gene_metrics.csv');assert lf[lf.eligible].groupby(['domain','method']).size().eq(23).all();assert gf[gf.eligible].groupby('method').size().eq(23).all();assert np.isfinite(lf.distance_gain).all() and np.isfinite(gf.distance_gain).all();assert np.allclose(lf[lf.method.eq('No_change')].distance_gain,0,atol=1e-6)
ls=pd.read_csv(p.R/'kang/latent_summary.csv');gs=pd.read_csv(p.R/'kang/gene_summary.csv');out={'engineering_pass':True,'external_test_completed':True,'historical_mapping_gate_passed':False,'external_predictive_gate':'not pre-registered; descriptive results only','interpretation':'engineering correctness only; external performance descriptive; historical mapping gates still failed','same_condition_batch_max_error':err,'scaler_train_only':True,'reference_fit_healthy_only_c1_c3':True,'n_kang_cells':8977,'n_controls':4440,'primary_units':23,'checkpoint_step':int(c['step']),'latent_summary':ls.to_dict('records'),'gene_summary':gs.to_dict('records'),'reference_sha256':sha(p.REF/'scanvi_model/model.pt'),'checkpoint_sha256':sha(p.R/'best.pt'),'training_plan':'separate100k run from seed42; no Kang/SLE checkpoint selection; full Donor1 validation'}
(K/'AUDIT.json').write_text(json.dumps(out,indent=2,allow_nan=True));(DEST/'PREFLIGHT_PASS.json').write_text(json.dumps(out,indent=2,allow_nan=True));print('ENGINEERING AUDIT PASSED');print(gs.to_string(index=False))
