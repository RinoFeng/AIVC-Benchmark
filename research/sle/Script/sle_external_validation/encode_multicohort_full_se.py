"""Frozen SE encoding only; no State perturbation predictor."""
import os, time, logging, json
from pathlib import Path
import numpy as np
import torch
from state.emb.inference import Inference
logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
root=Path('/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907')
assert torch.cuda.is_available(), 'CUDA required; refusing silent CPU fallback'
torch.manual_seed(42); np.random.seed(42)
class ProgressInference(Inference):
    def encode(self, dataloader, rda=None):
        start=time.time(); count=0
        for i,(bio,ds) in enumerate(super().encode(dataloader,rda)):
            count+=len(bio)
            if i==0 or (i+1)%50==0:
                logging.info('SE cells=%d/486418 elapsed_s=%.1f cells_per_s=%.2f gpu_peak_gib=%.2f',count,time.time()-start,count/(time.time()-start),torch.cuda.max_memory_allocated()/2**30)
            yield bio,ds
model=ProgressInference(protein_embeds=torch.load('/data/zyfeng/State/models/SE-600M/protein_embeddings.pt',map_location='cpu',weights_only=False))
model.load_model('/data/zyfeng/State/models/SE-600M/se600m_epoch16.ckpt')
model.model.to('cuda').eval().requires_grad_(False)
logging.info('Frozen encoder device=%s',model.model.device)
x=model.encode_adata(str(root/'sle_all_healthy_normalized.h5ad'),batch_size=48)
assert x.shape==(486418,2058) and np.isfinite(x).all(), x.shape
with open(root/'sle_all_healthy_x_state.partial.npy','wb') as f: np.save(f,x)
os.replace(root/'sle_all_healthy_x_state.partial.npy',root/'sle_all_healthy_x_state.npy')
(root/'SE_ENCODED.done').write_text(json.dumps({'shape':list(x.shape),'frozen':True,'state_prediction':False}))
logging.info('SE ENCODING COMPLETE shape=%s',x.shape)
