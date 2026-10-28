"""Direct frozen State paired-input stress and exploratory SLE pilot; no training."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='8'
import sys
sys.path.insert(0,'/data/zyfeng/State/git_clone/state/src')
import argparse,json,pickle,logging,hashlib
from pathlib import Path
import torch,numpy as np,pandas as pd,yaml
from validate_multicohort_se_biology import R,T,B,A,transform
from state.tx.models.state_transition import StateTransitionPerturbationModel
P=Path('/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k')
OLD=Path('/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_90_20260902')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--all-90',action='store_true');args=ap.parse_args()
    out=R/('state_output_stress_90_20260909' if args.all_90 else 'state_output_stress_pilot_20260909');out.mkdir(exist_ok=True)
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',force=True,handlers=[logging.FileHandler(out/'run.log'),logging.StreamHandler()])
    torch.set_num_threads(8);torch.manual_seed(42);np.random.seed(42)
    cfg=yaml.safe_load((P/'config.yaml').read_text());dims=pickle.load(open(P/'var_dims.pkl','rb'))
    kws={k:dims[k] for k in ['input_dim','gene_dim','hvg_dim','output_dim','pert_dim','batch_dim']};kws.update(cfg['model']['kwargs'])
    logging.info('Loading frozen model CPU')
    model=StateTransitionPerturbationModel.load_from_checkpoint(P/'checkpoints/best.ckpt',map_location='cpu',weights_only=False,**kws).eval()
    for q in model.parameters():q.requires_grad_(False)
    perts=torch.load(P/'pert_onehot_map.pt',map_location='cpu',weights_only=False);batches=torch.load(P/'batch_onehot_map.torch',map_location='cpu',weights_only=False)
    cond=(OLD/'design/conditions_pbs_plus_90.txt').read_text().splitlines() if args.all_90 else json.loads((R/'biology_stress_validation_20260909/contract.json').read_text())['stress_conditions']
    assert cond[0]=='PBS' and len(set(cond))==len(cond) and all(c in perts for c in cond)
    obs=pd.read_csv(R/'umap_fixed_manifest.csv',low_memory=False)
    pv=sorted(set(obs.loc[(obs.domain=='Parse PBS')&(obs.role=='validation'),'donor']))
    sv=sorted(set(obs.loc[(obs.domain=='SLE Healthy')&(obs.role=='validation'),'donor']))[:3]
    ev=sorted(A['donor_contract']['c4_excluded_globally'])[:3]
    assert not set(A['donor_contract']['calibration_donors'])&(set(sv)|set(ev))
    p=pd.read_csv(R/'parse_pbs_manifest.csv');s=pd.read_csv(R/'sle_all_healthy_manifest.csv',index_col=0,low_memory=False).reset_index(drop=True);s.cohort=pd.to_numeric(s.cohort).astype(int).astype(str)
    px=np.load(R/'parse_pbs_x_state.npy',mmap_mode='r');sx=np.load(R/'sle_all_healthy_x_state.npy',mmap_mode='r')
    inputs=[];manifest=[];rng=np.random.default_rng(42)
    for domain,o,x,ds,co in [('Parse',p,px,pv,'Parse'),('SLE_C2',s,sx,sv,'2'),('SLE_C4',s,sx,ev,'4')]:
        keep=o.donor.isin(ds)&o.mapped_cell_type.isin(T)
        if co!='Parse':keep&=o.cohort.eq(co)
        for (donor,ct),g in o[keep].groupby(['donor','mapped_cell_type'],sort=True):
            if len(g)==0:raise ValueError('Empty stratum')
            ix=np.sort(rng.choice(g.index,min(64,len(g)),replace=False));z=np.asarray(x[ix],dtype='float32')
            inputs.append((domain,donor,ct,z));manifest.extend(dict(domain=domain,cohort=co,donor=donor,cell_type=ct,latent_row=int(i)) for i in ix)
    pd.DataFrame(manifest).to_csv(out/'input_manifest.csv',index=False)
    genes=np.asarray(dims['gene_names']).astype(str);np.save(out/'genes.npy',genes)
    # Padded batches use the same fixed 64-cell sets as unpadded single-set inference.
    model.cell_sentence_len=64
    def infer(z,ct,conditions,padded):
        n=len(conditions);nc=len(z);model.cell_sentence_len=nc;batch={'ctrl_cell_emb':torch.from_numpy(np.tile(z,(n,1))), 'pert_emb':torch.cat([perts[c].repeat(nc,1) for c in conditions]),'batch':batches[ct].repeat(n*nc,1)}
        with torch.inference_mode():v=model.predict_step(batch,0,padded=padded)['pert_cell_counts_preds'].reshape(n,nc,len(genes))
        return v.numpy()
    first=inputs[0];single=infer(first[3],first[2],[cond[0]],False);batched=infer(first[3],first[2],cond[:2],True)[:1]
    err=float(np.max(np.abs(single-batched)))
    relative=float(np.linalg.norm(single-batched)/max(np.linalg.norm(single),1e-12))
    assert relative < 1e-3 and err < .01, (relative,err)
    logging.info('Unpadded vs batched numerical check max_abs=%g relative_L2=%g',err,relative)
    allmeta=[];allpred=[]
    for number,(domain,donor,ct,raw) in enumerate(inputs):
        for b in B:
            key=f'{domain}_{donor}_{ct.replace(" ","_")}_{b}';dest=out/f'{key}.npy'
            z=raw.copy();z[:,:2048]=transform(raw[:,:2048],ct,b);assert np.array_equal(z[:,2048:],raw[:,2048:])
            if dest.exists():pred=np.load(dest)
            else:
                blocks=[]
                for start in range(0,len(cond),4):
                    pp=infer(z,ct,cond[start:start+4],True);assert np.isfinite(pp).all()
                    blocks.append(np.clip(pp.mean(1),0,14))
                pred=np.concatenate(blocks);np.save(dest,pred)
            assert pred.shape==(len(cond),len(genes)) and np.isfinite(pred).all()
            allpred.extend(pred);allmeta.extend(dict(domain=domain,donor=donor,cell_type=ct,branch=b,cytokine=c) for c in cond)
        logging.info('Completed input stratum %s/%s %s %s %s',number+1,len(inputs),domain,donor,ct)
    np.save(out/'predicted_means.npy',np.stack(allpred));pd.DataFrame(allmeta).to_csv(out/'predicted_means_manifest.csv',index=False)
    contract=dict(checkpoint=str(P/'checkpoints/best.ckpt'),model_frozen=True,conditions=cond,seed=42,max_cells_per_set=64,parse_donors=pv,sle_c2_donors=sv,sle_c4_donors=ev,batch_equivalence_max_abs=err,adapter_sha256=hashlib.sha256((R/'frozen_multicohort_adapters.joblib').read_bytes()).hexdigest(),dataset_embedding='last 10 dimensions retained per original input cell',output='native 18308 genes; mean then clip [0,14], as CLI pseudobulk',scope='SLE sensitivity only, input gate not passed; no disease tuning')
    (out/'contract.json').write_text(json.dumps(contract,indent=2));(out/'PREDICTION_DONE').write_text('verified\n');logging.info('COMPLETE %s',out)
if __name__=='__main__':main()
