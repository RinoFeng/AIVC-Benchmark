"""SLE Healthy reference -> Parse PBS query, independent-donor diagnostic only."""
import os,sys,json,time,gc,hashlib,shutil
from pathlib import Path
os.environ.setdefault('NUMBA_NUM_THREADS','4')
import numpy as np,pandas as pd,h5py,anndata as ad
from scipy import sparse
from anndata.io import read_elem
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831')
OUT=BASE/'parse_to_sle_scanvi_20261020'
SE=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/Parse_to_SLE_SE_mapping_20261020')
SCRIPT=Path(__file__).parent
OLD=BASE/'se_adapter_retrain_20261015'
FIT=BASE/'scanvi_state_alltypes_20261008/reference/fit.h5ad'
AUDIT=BASE/'sle_three_branch_20261013/joint/audit'
TRAIN={'Donor2','Donor5','Donor7','Donor8','Donor9','Donor10','Donor11','Donor12'}
TYPES=list(np.load(OLD/'adapter.npz')['cell_types'])
CONTRACT=json.loads((OLD/'contract.json').read_text())
def log(s): print(time.strftime('%F %T'),s,flush=True)
def js(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_suffix('.tmp');t.write_text(json.dumps(x,indent=2,default=str,ensure_ascii=False));t.replace(p)
def save(a,p):
 t=p.with_suffix('.partial.h5ad');a.write_h5ad(t,compression='lzf');t.replace(p)
def counts(path,key,rows,columns=None):
 """Read only short merged row spans; never materialize a complete source matrix."""
 path=Path(path)
 rows=np.asarray(rows,dtype=np.int64);assert len(np.unique(rows))==len(rows)
 order=np.argsort(rows);ids=rows[order];pieces=[]
 with h5py.File(path,'r',rdcc_nbytes=64*2**20) as f:
  g=f[key];assert g.attrs['encoding-type']=='csr_matrix';shape=tuple(g.attrs['shape'])
  ptr=np.asarray(g['indptr'][:],dtype=np.int64)
  nnz=int(np.sum(ptr[ids+1]-ptr[ids]));assert nnz*24<120*2**30,'Subset exceeds 120GiB memory budget'
  starts=np.r_[0,np.flatnonzero((np.diff(ids)>8)|(ids[1:]//1024!=ids[:-1]//1024))+1];ends=np.r_[starts[1:],len(ids)]
  log(f'Read {path.name}:{key} selected={len(ids):,} nnz={nnz:,} spans={len(starts):,}')
  for j,(l,r) in enumerate(zip(starts,ends)):
   left,right=int(ids[l]),int(ids[r-1])+1;a,b=int(ptr[left]),int(ptr[right]);ip=ptr[left:right+1]-a
   x=sparse.csr_matrix((np.asarray(g['data'][a:b],dtype=np.float32),np.asarray(g['indices'][a:b],dtype=np.int32),ip),shape=(right-left,shape[1]))
   x=x[ids[l:r]-left];x=x[:,columns] if columns is not None else x
   if not np.isfinite(x.data).all() or (x.data<0).any() or not np.allclose(x.data,np.round(x.data)):raise ValueError('Not raw finite nonnegative counts')
   pieces.append(x)
   if j%1000==0 or j==len(starts)-1:log(f'CSR spans {j+1}/{len(starts)} rows {r}/{len(ids)}')
 x=sparse.vstack(pieces,format='csr');del pieces
 return x[np.argsort(order)].tocsr()
def normalize_obs(o,domain):
 o=o.copy();o['reference_batch']=domain;o['scanvi_label']=pd.Categorical(o.cell_type.astype(str),categories=TYPES+['Unknown']);o['cytokine']='PBS';return o

def prepare():
 OUT.mkdir(parents=True,exist_ok=True)
 if (OUT/'PREPARED.json').exists():log('Reuse completed count preparation');return
 assert shutil.disk_usage(OUT).free>25*2**30,'Less than 25GiB disk headroom'
 with h5py.File(FIT) as f:o=read_elem(f['obs']);var=read_elem(f['var'])
 o=o.reset_index(names='barcode');o['fit_row']=np.arange(len(o));cols=pd.read_csv(AUDIT/'gene_columns.tsv',sep='\t');assert var.index.astype(str).tolist()==cols.gene.astype(str).tolist()
 masks={'reference':o.reference_batch.astype(str).eq('SLE')&o.cohort.astype(str).eq('2')&o.donor.astype(str).isin(CONTRACT['fit_healthy_donors'])&o.analysis_state.astype(str).eq('Healthy')&o.cell_type.astype(str).isin(TYPES),
 'query':o.reference_batch.astype(str).eq('Parse')&o.donor.astype(str).isin(TRAIN)&o.cytokine.astype(str).eq('PBS')&o.cell_type.astype(str).isin(TYPES)}
 records={}
 for name,mask in masks.items():
  sub=o.loc[mask].copy().set_index('barcode');records[name]={'cells':len(sub),'donors':sorted(sub.donor.astype(str).unique())};assert set(sub.cell_type.astype(str))==set(TYPES)
  log(f'{name} cells={len(sub):,} donors={records[name]["donors"]}');sub.groupby(['donor','cell_type'],observed=True).size().rename('cells').to_csv(OUT/f'{name}_counts.csv')
  p=OUT/f'{name}.h5ad'
  if not p.exists():
   x=counts(FIT,'X',sub.fit_row.to_numpy());a=ad.AnnData(x,obs=normalize_obs(sub,'SLE' if name=='reference' else 'Parse'),var=var.copy());save(a,p);del x,a;gc.collect()
 del o;gc.collect()
 m=pd.read_csv(SE/'heldout_display_manifest.csv',dtype={'cohort':str,'donor':str});assert set(m.loc[m.domain.eq('Parse'),'donor'])=={'Donor3','Donor4','Donor6'}
 assert not set(m.loc[m.domain.eq('SLE'),'donor'])&set(records['reference']['donors'])
 held=[]
 for domain in ['Parse','SLE']:
  mm=m.loc[m.domain.eq(domain)].copy();mm['display_row']=mm.index
  p=OUT/f'heldout_{domain}.h5ad'
  if p.exists():continue
  if domain=='Parse':
   sortedpath='/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad'
   with h5py.File(sortedpath) as f:
    key=f['obs'].attrs['_index'];ids=mm.source_row.to_numpy(dtype=int);order=np.argsort(ids);bc=f['obs'][key].asstr()[ids[order]];mm['barcode']=bc[np.argsort(order)]
   needed=set(mm.barcode);found=[]
   for chunk in pd.read_csv(AUDIT/'parse_metadata.tsv.gz',sep='\t',chunksize=300000,usecols=['barcode','source_row','donor','cell_type','cytokine']):
    hit=chunk[chunk.barcode.isin(needed)]
    if len(hit):found.append(hit)
   raw=pd.concat(found).set_index('barcode').loc[mm.barcode];assert len(raw)==len(mm)
   assert np.array_equal(raw.donor.astype(str).to_numpy(),mm.donor.to_numpy()) and raw.cytokine.eq('PBS').all()
   assert np.array_equal(raw.cell_type.astype(str).to_numpy(),mm.cell_type.to_numpy())
   mm['raw_row']=raw.source_row.to_numpy();src='/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad';matrix='X';cc=cols.parse_column.to_numpy()
  else:
   raw=pd.read_csv(AUDIT/'sle_metadata.tsv.gz',sep='\t',dtype={'cohort':str,'donor':str}).set_index('source_row').loc[mm.source_row]
   assert raw.analysis_state.eq('Healthy').all() and raw.cohort.eq('4').all()
   assert np.array_equal(raw.cell_type.to_numpy(),mm.cell_type.to_numpy()) and np.array_equal(raw.donor.to_numpy(),mm.donor.to_numpy())
   mm['raw_row']=mm.source_row;mm['barcode']=raw.barcode.to_numpy();src='/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad';matrix='raw/X';cc=cols.sle_column.to_numpy()
  mm=mm.set_index('barcode');x=counts(src,matrix,mm.raw_row.to_numpy(),cc);a=ad.AnnData(x,obs=normalize_obs(mm,domain),var=var.copy());save(a,p);del a,x;gc.collect()
 js(OUT/'PREPARED.json',records|{'genes':len(var),'heldout_cells':len(m),'fit':'All supported C2 Healthy and 8 Parse train donor PBS; no cell cap','disease_fit':False})

def train():
 import scvi,torch
 sys.path.insert(0,'/data/zyfeng/State/Script/sle_three_branch_20261013')
 from reference_branches import fit,split
 scvi.settings.seed=42;torch.set_num_threads(4);torch.set_float32_matmul_precision('high')
 a=ad.read_h5ad(OUT/'reference.h5ad');q=ad.read_h5ad(OUT/'query.h5ad')
 # Ensure an unused Unknown category comes last before SCANVI label registration.
 a.obs['scanvi_label']=pd.Categorical(a.obs.cell_type.astype(str),categories=TYPES+['Unknown'])
 q.obs['scanvi_label']=pd.Categorical(q.obs.cell_type.astype(str),categories=TYPES+['Unknown'])
 ix=split(a,np.ones(len(a),bool));scvi.model.SCVI.setup_anndata(a,batch_key='reference_batch',labels_key='scanvi_label')
 if (OUT/'reference_scanvi/COMPLETE.json').exists():m=scvi.model.SCANVI.load(OUT/'reference_scanvi/model',adata=a,accelerator='gpu')
 else:
  if (OUT/'reference_scvi/COMPLETE.json').exists():v=scvi.model.SCVI.load(OUT/'reference_scvi/model',adata=a,accelerator='gpu')
  else:v=fit(scvi.model.SCVI(a,n_hidden=256,n_latent=128,n_layers=2,gene_likelihood='nb',dispersion='gene',use_observed_lib_size=True,encode_covariates=True,deeply_inject_covariates=True),OUT/'reference_scvi',100,ix,False)
  a.obs['scanvi_label']=pd.Categorical(a.obs.cell_type.astype(str),categories=TYPES+['Unknown'])
  m=scvi.model.SCANVI.from_scvi_model(v,labels_key='scanvi_label',unlabeled_category='Unknown');assert m.n_labels==len(TYPES)
  m=fit(m,OUT/'reference_scanvi',30,ix,True);del v
 assert m.n_labels==len(TYPES)
 # Reference-only before query adaptation; no disease inputs anywhere in this pipeline.
 hp=ad.read_h5ad(OUT/'heldout_Parse.h5ad');hs=ad.read_h5ad(OUT/'heldout_SLE.h5ad')
 if not (OUT/'latent_before.npz').exists():
  bp=hp.copy();bp.obs['reference_batch']='SLE'
  np.savez_compressed(OUT/'latent_before.npz',Parse=m.get_latent_representation(bp,batch_size=1024),SLE=m.get_latent_representation(hs,batch_size=1024))
 scvi.model.SCANVI.prepare_query_anndata(q,m)
 if (OUT/'query_scanvi/COMPLETE.json').exists():mq=scvi.model.SCANVI.load(OUT/'query_scanvi/model',adata=q,accelerator='gpu')
 else:
  mq=scvi.model.SCANVI.load_query_data(q,m,accelerator='gpu',freeze_expression=True,freeze_classifier=True,freeze_batchnorm_encoder=True,freeze_batchnorm_decoder=True,freeze_dropout=True)
  assert mq.module.encode_covariates, 'Mapping needs batch inputs in the encoder'
  mq.module.train();mq.module.zero_grad()
  batch=next(iter(mq._make_data_loader(q,indices=np.arange(min(128,len(q))),batch_size=128)))
  batch={k:v.to(mq.device) for k,v in batch.items()}
  _,_,loss=mq.module(batch);loss.loss.backward()
  grads={n:float(p.grad.norm().detach().cpu()) for n,p in mq.module.named_parameters() if n.startswith('z_encoder') and p.grad is not None}
  assert all(np.isfinite(list(grads.values()))) and max(grads.values(),default=0)>0,'Encoder has no effective query gradients'
  js(OUT/'query_gradient_preflight.json',grads);mq.module.zero_grad()
  js(OUT/'query_parameters.json',{'freeze_expression':True,'freeze_classifier':True,'freeze_batchnorm_encoder':True,'freeze_batchnorm_decoder':True,'freeze_dropout':True,'trainable_names':[n for n,p in mq.module.named_parameters() if p.requires_grad],'note':'New Parse batch category; shared deeper weights may change. Reencode both domains.'})
  mq=fit(mq,OUT/'query_scanvi',15,split(q,np.ones(len(q),bool)),True,True)
 np.savez_compressed(OUT/'latent_after.npz',Parse=mq.get_latent_representation(hp,batch_size=1024),SLE=mq.get_latent_representation(hs,batch_size=1024))
 # Biological diagnostics: classification and within-domain geometry, not UMAP alone.
 for name,model in [('before',m),('after',mq)]:
  for domain,h in [('Parse',hp),('SLE',hs)]:
   h=h.copy()
   if name=='before' and domain=='Parse':h.obs['reference_batch']='SLE'
   pd.DataFrame({'display_row':h.obs.display_row.to_numpy(),'truth':h.obs.cell_type.astype(str).to_numpy(),'prediction':model.predict(h)}).to_csv(OUT/f'labels_{name}_{domain}.csv',index=False)
 js(OUT/'TRAINED.json',{'reference_epochs_max':[100,30],'query_epochs_max':15,'latent':128,'hidden':256,'layers':2,'gene_space':17517,'disease_fit':False});log('Training and held-out encoding complete')

if __name__=='__main__':
 stage=sys.argv[1] if len(sys.argv)>1 else 'all'
 if stage in ['all','prepare']:prepare()
 if stage in ['all','train']:train()
