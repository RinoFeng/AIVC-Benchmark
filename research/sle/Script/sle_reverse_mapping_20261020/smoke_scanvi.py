"""Engineering-only API/gradient test; never a biological result."""
from scanvi_reverse import *
import scvi,torch
scvi.settings.seed=42;torch.set_num_threads(4)
def mini(name,n=8):
 a=ad.read_h5ad(OUT/f'{name}.h5ad',backed='r');ids=[]
 for ct in TYPES:ids.extend(np.flatnonzero(a.obs.cell_type.astype(str).eq(ct))[:n])
 b=a[np.sort(ids)].to_memory();a.file.close();b.obs['scanvi_label']=pd.Categorical(b.obs.cell_type.astype(str),categories=TYPES+['Unknown']);return b
r=mini('reference');q=mini('query')
scvi.model.SCVI.setup_anndata(r,batch_key='reference_batch',labels_key='scanvi_label')
v=scvi.model.SCVI(r,n_hidden=32,n_latent=8,n_layers=2,gene_likelihood='nb',encode_covariates=True,deeply_inject_covariates=True)
v.train(max_epochs=1,batch_size=32,train_size=.8,accelerator='gpu',devices=1,enable_progress_bar=False,logger=False,enable_checkpointing=False)
m=scvi.model.SCANVI.from_scvi_model(v,labels_key='scanvi_label',unlabeled_category='Unknown');assert m.n_labels==14
m.train(max_epochs=1,batch_size=32,train_size=.8,accelerator='gpu',devices=1,enable_progress_bar=False,logger=False,enable_checkpointing=False,n_samples_per_label=None)
scvi.model.SCANVI.prepare_query_anndata(q,m)
mq=scvi.model.SCANVI.load_query_data(q,m,accelerator='gpu',freeze_expression=True,freeze_classifier=True,freeze_batchnorm_encoder=True,freeze_batchnorm_decoder=True,freeze_dropout=True)
batch=next(iter(mq._make_data_loader(q,indices=np.arange(64),batch_size=64)));batch={k:v.to(mq.device) for k,v in batch.items()}
mq.module.train();_,_,loss=mq.module(batch);loss.loss.backward()
g={n:float(p.grad.norm().detach().cpu()) for n,p in mq.module.named_parameters() if n.startswith('z_encoder') and p.grad is not None}
assert max(g.values(),default=0)>0
mq.module.zero_grad()
mq.train(max_epochs=1,batch_size=32,train_size=.8,accelerator='gpu',devices=1,enable_progress_bar=False,logger=False,enable_checkpointing=False,n_samples_per_label=None)
assert np.isfinite(mq.get_latent_representation(r)).all();assert len(mq.predict(q))==len(q)
js(OUT/'ENGINEERING_SMOKE_ONLY.json',{'not_scientific_result':True,'cells_per_type':8,'gradient_norms':g,'label_classes':m.n_labels,'encoder_batch_enabled':True});log('ENGINEERING SMOKE PASSED')
