import os
os.environ['CUDA_VISIBLE_DEVICES']='6'
from analyze import *
import torch,yaml
from state.tx.models.state_transition import StateTransitionPerturbationModel
logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
torch.manual_seed(42);torch.set_num_threads(8);p=runpath('ST_SE');d=pickle.load(open(p/'var_dims.pkl','rb'));cfg=yaml.safe_load((p/'config.yaml').read_text());k={x:d[x] for x in ['input_dim','gene_dim','hvg_dim','output_dim','pert_dim','batch_dim']};k.update(cfg['model']['kwargs'])
m=StateTransitionPerturbationModel.load_from_checkpoint(p/'checkpoints/best.ckpt',map_location='cpu',weights_only=False,**k).to('cuda').eval().requires_grad_(False)
perts=torch.load(p/'pert_onehot_map.pt',map_location='cuda',weights_only=False);bs=torch.load(p/'batch_onehot_map.torch',map_location='cuda',weights_only=False)
root=Path('/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907');obs=pd.read_csv(root/'parse_pbs_manifest.csv');x=np.load(root/'parse_pbs_x_state.npy',mmap_mode='r');assert len(x)==len(obs)
genes=pd.read_csv(CACHE/'hvg2000_gene_map.tsv',sep='\t').sort_values('column_index').gene;idx=pd.Index(d['gene_names']).get_indexer(genes);assert (idx>=0).all();md=pd.read_csv(CACHE/'parse_delta_metadata.tsv',sep='\t');cache=np.load(CACHE/'parse_hvg2000_delta_matrices.npz');rows=[];rng=np.random.default_rng(42)
for donor in ['Donor3','Donor4','Donor6']:
 for ct in MAP.values():
  ids=np.flatnonzero(obs.donor.eq(donor)&obs.mapped_cell_type.eq(ct));ids=np.sort(rng.choice(ids,min(256,len(ids)),replace=False));z=np.asarray(x[ids],dtype='float32');n=len(z);m.cell_sentence_len=n
  batch={'ctrl_cell_emb':torch.as_tensor(np.tile(z,(2,1)),device='cuda'),'pert_emb':torch.cat([perts[c].repeat(n,1) for c in ['PBS','IFN-beta']]),'batch':bs[ct].repeat(2*n,1)}
  with torch.inference_mode():
   v=m.predict_step(batch,0,padded=True)['pert_cell_counts_preds'].reshape(2,n,-1).float().cpu().numpy();u=m.predict_step({k:a[:n] for k,a in batch.items()},0,padded=False)['pert_cell_counts_preds'].reshape(n,-1).float().cpu().numpy()
  error=float(np.max(abs(v[0]-u)));assert error<.01
  means=np.clip(v.mean(1),0,14);delta=(means[1]-means[0])[idx];i=md.index[(md.donor==donor)&(md.cell_type==ct)&(md.cytokine=='IFN-beta')][0]
  row=dict(donor=donor,cell_type=ct,n_controls=n,batch_max_error=error,**score(cache['parse_real'][i],delta));rows.append(row);logging.info('%s',row)
pd.DataFrame(rows).to_csv(R/'se_inference_positive_control.csv',index=False);logging.info('SE POSITIVE CONTROL COMPLETE')
