"""Encode C3 Flare only after the Healthy adapter has been frozen; never train on it."""
from common import *
import h5py,torch,anndata as ad
from sle_validation_utils import gene_symbols
from prepare_sle_state_hvg_pilot import build_projection,extract_normalized_rows
sys.path.insert(0,'/data/zyfeng/State/git_clone/state/src')
from state.emb.inference import Inference
SLE=Path('/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad')
def main():
 dest=R/'flare';dest.mkdir(exist_ok=True)
 if (dest/'COMPLETE.json').exists():return
 c=json.loads((R/'contract.json').read_text());obs=pd.read_csv(AUDIT/'sle_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False,dtype={'cohort':str,'donor':str})
 o=obs[obs.cohort.eq('3')&obs.analysis_state.eq('Flare')&obs.cell_type.isin(c['supported_sle_types'])&obs.donor.ne('ICC_control')].copy().sort_values('source_row');assert len(o)
 o.to_csv(dest/'metadata.tsv.gz',sep='\t',index=False);inp=dest/'c3_flare_se_input.h5ad'
 if not inp.exists():
  with h5py.File(OLD/'sle_all_healthy_normalized.h5ad') as f:genes=list(gene_symbols(f))
  with h5py.File(SLE) as f:
   sg=gene_symbols(f,'raw/var');proj,_=build_projection(sg,genes,{});gene_set=set(genes);lib=np.array([i for i,g in enumerate(sg) if g in gene_set]);log(f'Normalize C3 Flare {len(o)} cells; no adapter/State fitting')
   x=extract_normalized_rows(f,o.source_row.to_numpy(),proj,4096,10000,lib)
  a=ad.AnnData(X=x,obs=o.copy(),var=pd.DataFrame(index=genes));tmp=dest/'input.partial.h5ad';a.write_h5ad(tmp,compression='lzf');tmp.replace(inp);del a,x
 torch.manual_seed(42);np.random.seed(42)
 class Progress(Inference):
  def encode(self,dataloader,rda=None):
   n=0
   for bio,ds in super().encode(dataloader,rda):
    n+=len(bio)
    if n%4800==0:log(f'Flare frozen SE encoded {n}/{len(o)}')
    yield bio,ds
 e=Progress(protein_embeds=torch.load('/data/zyfeng/State/models/SE-600M/protein_embeddings.pt',map_location='cpu',weights_only=False));e.load_model('/data/zyfeng/State/models/SE-600M/se600m_epoch16.ckpt');e.model.to('cuda').eval().requires_grad_(False)
 z=e.encode_adata(str(inp),batch_size=48);assert z.shape==(len(o),2058) and np.isfinite(z).all();np.save(dest/'latent.npy',z)
 js(dest/'COMPLETE.json',{'cells':len(o),'encoder':'frozen SE600M','used_for_training':False,'adapter_contract':sha(R/'contract.json')});log('FLARE ENCODING COMPLETE; evaluation only')
if __name__=='__main__':main()
