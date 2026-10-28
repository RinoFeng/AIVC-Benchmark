import os
os.environ['CUDA_VISIBLE_DEVICES']='6'
from analyze import *
import torch,yaml
from state.tx.models.state_transition import StateTransitionPerturbationModel
logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',handlers=[logging.FileHandler(R/'logs/inference_check.log'),logging.StreamHandler()])
p=runpath('ST_HVG');torch.manual_seed(42);torch.set_num_threads(8)
d=pickle.load(open(p/'var_dims.pkl','rb'));cfg=yaml.safe_load((p/'config.yaml').read_text())
k={x:d[x] for x in ['input_dim','gene_dim','hvg_dim','output_dim','pert_dim','batch_dim']};k.update(cfg['model']['kwargs'])
m=StateTransitionPerturbationModel.load_from_checkpoint(p/'checkpoints/best.ckpt',map_location='cpu',weights_only=False,**k).to('cuda').eval().requires_grad_(False)
perts=torch.load(p/'pert_onehot_map.pt',map_location='cuda',weights_only=False);bs=torch.load(p/'batch_onehot_map.torch',map_location='cuda',weights_only=False)
assert not torch.equal(perts['PBS'],perts['IFN-beta'])
mask_missing=os.environ.get('MASK_MISSING','0')=='1'
observed=pd.read_csv(R/'prepared/hvg_gene_coverage.tsv',sep='\t').observed.to_numpy(bool)
source=json.load(open(CACHE/'P0_PARSE_SIGNATURE_CACHE_COMPLETE.json'))['state_real'];logging.info('Reading metadata %s',source)
a=ad.read_h5ad(source,backed='r');obs=a.obs;md=pd.read_csv(CACHE/'parse_delta_metadata.tsv',sep='\t');cache=np.load(CACHE/'parse_hvg2000_delta_matrices.npz');rows=[]
rng=np.random.default_rng(42)
for donor in ['Donor3','Donor4','Donor6']:
 for ct in MAP.values():
  ix=np.flatnonzero((obs.donor.astype(str)==donor)&(obs.cell_type.astype(str)==ct)&(obs.cytokine.astype(str)=='PBS'));ix=np.sort(rng.choice(ix,min(256,len(ix)),replace=False));z=np.asarray(a.X[ix],dtype='float32');n=len(z);m.cell_sentence_len=n
  if mask_missing:z[:,~observed]=0
  batch={'ctrl_cell_emb':torch.as_tensor(np.tile(z,(2,1)),device='cuda'),'pert_emb':torch.cat([perts[c].repeat(n,1) for c in ['PBS','IFN-beta']]),'batch':bs[ct].repeat(2*n,1)}
  with torch.inference_mode():
   v=m.predict_step(batch,0,padded=True);v=v['preds'].reshape(2,n,-1).float().cpu().numpy()
   # Check batched vs unbatched execution on identical PBS input.
   single={key:value[:n] for key,value in batch.items()};u=m.predict_step(single,0,padded=False);u=u['preds'].reshape(n,-1).float().cpu().numpy()
  assert np.max(abs(u-v[0]))<.01
  means=np.clip(v.mean(1),0,14);delta=means[1]-means[0];i=md.index[(md.donor==donor)&(md.cell_type==ct)&(md.cytokine=='IFN-beta')][0]
  row=dict(donor=donor,cell_type=ct,n_controls=n,input_mean=float(z.mean()),batch_max_error=float(np.max(abs(u-v[0]))),cos_to_archived_state=score(cache['state_pred'][i],delta)['cosine'],**score(cache['parse_real'][i],delta));rows.append(row);logging.info('%s',row)
a.file.close();pd.DataFrame(rows).to_csv(R/('inference_missing_feature_stress.csv' if mask_missing else 'inference_positive_control.csv'),index=False)
logging.info('COMPLETE')
