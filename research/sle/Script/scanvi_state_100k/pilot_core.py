"""Exploratory State training in frozen scANVI latent; no disease-based selection."""
import os,sys,json,time,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
sys.path.insert(0,'/data/zyfeng/State/git_clone/state/src')
from state.tx.models.state_transition import StateTransitionPerturbationModel
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_pilot_20261008')
REF=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_joint_reference_allpert_20260928/models/latent_128')
torch.set_num_threads(8);torch.manual_seed(42);torch.set_float32_matmul_precision('high')

def log(s):print(time.strftime('%F %T'),s,flush=True)
def data():
    o=pd.read_csv(REF/'parse_metadata.tsv.gz',sep='\t',index_col=0);z=np.load(REF/'parse_latent_scanvi.npy');assert len(o)==len(z)
    return o.reset_index(drop=True),z

def config():
    return dict(input_dim=128,output_dim=128,gene_dim=128,hidden_dim=256,pert_dim=91,batch_dim=6,embed_key='X_scanvi',output_space='embedding',cell_set_len=32,n_encoder_layers=2,n_decoder_layers=2,batch_encoder=True,predict_residual=True,loss='energy',distributional_loss='energy',gene_decoder_bool=False,dropout=.1,transformer_backbone_key='llama',transformer_backbone_kwargs=dict(bidirectional_attention=True,hidden_size=256,intermediate_size=1024,num_hidden_layers=4,num_attention_heads=4,num_key_value_heads=4,head_dim=64,max_position_embeddings=32,use_cache=False,attention_dropout=0.,hidden_dropout=0.,use_rotary_embeddings=False))

def model(cfg):
    m=StateTransitionPerturbationModel(**cfg)
    # Native no-decoder path applies ReLU. scANVI coordinates are signed.
    m.relu=torch.nn.Identity()
    log("signed latent output: native ReLU replaced with Identity; no gene decoder")
    return m.to('cuda')

def groups(o):return {k:v.index.to_numpy() for k,v in o.groupby(['donor','cell_type','cytokine'],sort=True)}
def batch(x,cts,perts,cl,pl):
    b,n,d=x.shape
    return {'ctrl_cell_emb':torch.tensor(x.reshape(-1,d),device='cuda'),'pert_emb':torch.eye(len(pl),device='cuda')[torch.tensor([pl.index(p) for p in perts],device='cuda')].repeat_interleave(n,0),'batch':torch.tensor([cl.index(c) for c in cts],device='cuda').repeat_interleave(n)}

def train():
    o,z=data();cl=sorted(o.cell_type.unique());pl=sorted(o.cytokine.unique());assert len(pl)==91
    tr=o.split.eq('train').to_numpy();mu=z[tr].mean(0);sd=np.maximum(z[tr].std(0),1e-3);x=(z-mu)/sd;np.savez(R/'scaler.npz',mean=mu,scale=sd)
    g=groups(o);keys=[k for k in g if o.iloc[g[k][0]].split=='train' and (k[0],k[1],'PBS') in g and len(g[k])>=32];vk=[k for k in g if o.iloc[g[k][0]].split=='val' and (k[0],k[1],'PBS') in g and len(g[k])>=32]
    assert len(vk)>0;cfg=config();m=model(cfg);opt=torch.optim.AdamW(m.parameters(),lr=3e-4,weight_decay=5e-4);rng=np.random.default_rng(42);vrng=np.random.default_rng(17)
    # Fixed validation subset, selected without SLE outcomes.
    vk=[vk[i] for i in vrng.choice(len(vk),min(128,len(vk)),replace=False)]
    def get(ks,r):
        src=np.stack([x[r.choice(g[(d,c,'PBS')],32,replace=False)] for d,c,p in ks]);tgt=np.stack([x[r.choice(g[k],32,replace=False)] for k in ks]);return batch(src,[k[1] for k in ks],[k[2] for k in ks],cl,pl),torch.tensor(tgt,device='cuda')
    vb=[get(vk[i:i+8],np.random.default_rng(100+i)) for i in range(0,len(vk),8)]
    contract=dict(reference=str(REF),exploratory_override_failed_domain_gate=True,previous_gate_files_unchanged=True,config=cfg,cell_types=cl,cytokines=pl,max_steps=int(os.environ.get('STEPS','3000')),seed=42,n_train_cells=int(tr.sum()),n_train_groups=len(keys),validation_groups=len(vk),selection='fixed Parse Donor1 validation energy loss only',signed_latent_fix='replace native no-decoder ReLU with Identity',output='latent only; not SE gene decoder',fit_disease=False)
    (R/'contract.json').write_text(json.dumps(contract,indent=2));best=float('inf');hist=[];start=time.time()
    for step in range(1,contract['max_steps']+1):
        m.train();ks=[keys[i] for i in rng.integers(len(keys),size=8)];b,t=get(ks,rng);opt.zero_grad(set_to_none=True);pred=m(b).reshape(-1,32,128);loss=m._compute_distribution_loss(pred,t).mean();assert torch.isfinite(loss);loss.backward();torch.nn.utils.clip_grad_norm_(m.parameters(),10);opt.step()
        if step%100==0:log(f'step={step} loss={loss.item():.5f} elapsed={time.time()-start:.1f}s')
        if step%250==0 or step==1:
            m.eval()
            with torch.inference_mode():val=np.mean([m._compute_distribution_loss(m(b).reshape(-1,32,128),t).mean().item() for b,t in vb])
            hist.append(dict(step=step,train_loss=loss.item(),validation_energy=val,elapsed_seconds=time.time()-start));pd.DataFrame(hist).to_csv(R/'training_history.csv',index=False)
            if val<best:
                best=val;torch.save(dict(state_dict=m.state_dict(),config=cfg,cell_types=cl,cytokines=pl,step=step,validation_loss=best),R/'best.pt')
            log(f'validation={val:.5f} best={best:.5f}')
    (R/'TRAIN_COMPLETE.json').write_text(json.dumps({'steps':step,'best_validation':best,'elapsed_seconds':time.time()-start},indent=2));log('TRAIN COMPLETE')

def load():
    c=torch.load(R/'best.pt',map_location='cpu',weights_only=False);m=model(c['config']);m.load_state_dict(c['state_dict']);m.eval();s=np.load(R/'scaler.npz');return m,c,s['mean'],s['scale']

def infer(m,z,ct,pl,cl):
    # Same controls and same sets for every cytokine, no duplicated padding.
    out=np.zeros((len(pl),128),dtype='float64');rng=np.random.default_rng(42);parts=np.array_split(rng.permutation(len(z)),int(np.ceil(len(z)/32)))
    with torch.inference_mode():
        for ids in parts:
            n=len(ids);m.cell_sentence_len=n
            for start in range(0,len(pl),16):
                pp=pl[start:start+16];b=batch(np.tile(z[ids][None],(len(pp),1,1)),[ct]*len(pp),pp,cl,pl);v=m(b).reshape(len(pp),n,128).cpu().numpy();out[start:start+len(pp)]+=v.sum(1)
    return out/len(z)

def scores(t,p):
    nt=np.linalg.norm(t);np_=np.linalg.norm(p)
    return dict(cosine=float(t@p/nt/np_) if nt>0 and np_>1e-12 else np.nan,distance_gain=float(1-np.linalg.norm(t-p)/nt) if nt>0 else np.nan,effect_norm=float(np_))

def predict():
    m,c,mu,sd=load();cl=c['cell_types'];pl=c['cytokines'];pbs=pl.index('PBS');o,z=data();x=(z-mu)/sd;g=groups(o)
    # Reference response baseline uses training donors only, equal donor weight.
    refs={}
    for ct in cl:
        for p in pl:
            dd=[x[g[k]].mean(0)-x[g[(k[0],ct,'PBS')]].mean(0) for k in g if k[1:]==(ct,p) and o.iloc[g[k][0]].split=='train' and (k[0],ct,'PBS') in g]
            assert dd,(ct,p);refs[(ct,p)]=np.mean(dd,0)
    rows=[]
    for (d,ct,p),ix in g.items():
        if p!='PBS' or o.iloc[ix[0]].split!='test':continue
        means=infer(m,x[ix],ct,pl,cl);delta=means-means[pbs]
        for j,p in enumerate(pl):
            if p=='PBS' or (d,ct,p) not in g:continue
            real=x[g[(d,ct,p)]].mean(0)-x[ix].mean(0)
            for name,v in [('State_scANVI',delta[j]),('Parse_train_transfer',refs[(ct,p)]),('No_change',np.zeros(128))]:rows.append(dict(donor=d,cell_type=ct,cytokine=p,method=name,**scores(real,v)))
        log(f'Parse test {d} {ct} complete')
    pd.DataFrame(rows).to_csv(R/'parse_test_metrics.csv',index=False)
    so=pd.read_csv(R/'sle_metadata.tsv.gz',sep='\t',index_col=0);sx=(np.load(R/'sle_latent.npy')-mu)/sd;so=so.reset_index(drop=True);so['cohort']=so.Processing_Cohort.astype(str).str.removesuffix('.0');so['donor']=so.donor.astype(str)
    meta=[];out=[];selected=[]
    for (co,d,ct),grp in so[so.analysis_state.eq('Healthy')&so.cohort.isin(['2','4'])].groupby(['cohort','donor','cell_type'],sort=True):
        ids=grp.index.to_numpy();rng=np.random.default_rng(42);ids=np.sort(rng.choice(ids,min(256,len(ids)),replace=False))
        means=infer(m,sx[ids],ct,pl,cl);out.append(means-means[pbs]);meta.append(dict(cohort=co,donor=d,cell_type=ct,n_controls=len(ids)));selected.extend(dict(row=int(i),cohort=co,donor=d,cell_type=ct) for i in ids);log(f'SLE {co} {d} {ct} complete')
    np.savez_compressed(R/'sle_predicted_deltas.npz',delta=np.asarray(out),cytokines=np.asarray(pl));pd.DataFrame(meta).to_csv(R/'sle_prediction_manifest.csv',index=False);pd.DataFrame(selected).to_csv(R/'sle_prediction_cells.csv',index=False)
    # Disease signatures are donor-macro differences within each cohort/type.
    rr=[];signatures=[];sigmeta=[]
    for co in ['2','4']:
        for ct in cl:
            means={}
            for state in ['Healthy','Managed']:
                pieces=[sx[v.index].mean(0) for d,v in so[(so.cohort==co)&(so.cell_type==ct)&(so.analysis_state==state)].groupby('donor')]
                assert pieces;means[state]=np.mean(pieces,0)
            t=means['Managed']-means['Healthy'];signatures.append(t);sigmeta.append(dict(cohort=co,cell_type=ct))
            for j,record in enumerate(meta):
                if record['cohort']!=co or record['cell_type']!=ct:continue
                for k,p in enumerate(pl):
                    if p=='PBS':continue
                    for name,v in [('State_scANVI',out[j][k]),('Parse_train_transfer',refs[(ct,p)])]:rr.append(dict(**record,cytokine=p,method=name,**scores(t,v)))
    np.savez_compressed(R/'disease_signatures.npz',delta=np.asarray(signatures));pd.DataFrame(sigmeta).to_csv(R/'disease_signature_manifest.csv',index=False)
    df=pd.DataFrame(rr);df.to_csv(R/'sle_scores.csv',index=False)
    # Equal weight per donor within type, then equal type weight.
    rank=df.groupby(['cohort','method','cytokine','cell_type'])[['cosine','distance_gain','effect_norm']].mean().groupby(['cohort','method','cytokine']).mean().reset_index();rank['disease_mimic_rank']=rank.groupby(['cohort','method']).cosine.rank(ascending=False,method='min');rank.to_csv(R/'rankings.csv',index=False)
    checks=[]
    for method in rank.method.unique():
        v=rank[rank.method==method].pivot(index='cytokine',columns='cohort',values='cosine');checks.append(dict(method=method,c2_c4_spearman=float(spearmanr(v['2'],v['4']).statistic)))
    pd.DataFrame(checks).to_csv(R/'rank_stability.csv',index=False);(R/'PREDICTION_COMPLETE.json').write_text(json.dumps({'status':'exploratory_complete','n_healthy_contexts':len(meta),'cytokines':90,'gene_space_ranking':False,'c4_previously_inspected':True},indent=2));log('PREDICT COMPLETE')
if __name__=='__main__':
    {'train':train,'predict':predict}[sys.argv[1]]()
