#!/usr/bin/env python3
"""All healthy cells, fixed preprocessing and full Parse PBS latent reference."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='8'
import argparse,json,logging,hashlib
from pathlib import Path
import h5py,numpy as np,pandas as pd,anndata as ad
from sle_validation_utils import read_column,gene_symbols
from prepare_sle_state_hvg_pilot import build_projection,extract_normalized_rows,map_cell_types
BASE=Path('/data/zyfeng/State')
SLE=Path('/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--outdir',type=Path,required=True);a=ap.parse_args();out=a.outdir;out.mkdir(parents=True,exist_ok=True)
 logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
 path=out/'sle_all_healthy_normalized.h5ad'
 if not (out/'SLE_PREPARED.done').exists():
  with h5py.File(BASE/'Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad','r') as f:genes=list(gene_symbols(f))
  with h5py.File(SLE,'r') as f:
   keys=['donor_id','disease','disease_state','Processing_Cohort','cell_type','ct_cov','sample_uuid']
   obs=pd.DataFrame({k:read_column(f['obs'],k) for k in keys});obs=obs[obs.disease=='normal'].copy();obs['source_row']=obs.index;obs['original_cell_type']=obs.cell_type
   obs['mapped_cell_type']=map_cell_types(obs.cell_type.to_numpy(),obs.ct_cov.to_numpy());obs['analysis_state']='healthy';obs['domain']='SLE';obs['donor']=obs.donor_id;obs['cohort']=obs.Processing_Cohort
   assert len(obs)==486418 and obs.donor.nunique()==99
   sg=gene_symbols(f,'raw/var');proj,mapping=build_projection(sg,genes,{})
   lib=np.array([i for i,g in enumerate(sg) if g in set(genes)])
   x=extract_normalized_rows(f,obs.source_row.to_numpy(),proj,4096,10000,lib)
  obs.index=['SLE_'+str(i) for i in obs.source_row]
  assert np.isfinite(x.data).all() and (x.data>=0).all()
  obj=ad.AnnData(X=x,obs=obs,var=pd.DataFrame(index=genes));obj.uns['normalization']={'method':'normalize_total_log1p','target_sum':10000,'library_gene_universe':'observed intersection of SE protein reference','missing_genes':'zero; no positive imputation'}
  tmp=out/'sle_all_healthy_normalized.partial.h5ad';obj.write_h5ad(tmp,compression='lzf');tmp.replace(path)
  obs.to_csv(out/'sle_all_healthy_manifest.csv');mapping.to_csv(out/'se_gene_mapping.tsv',sep='\t',index=False)
  summary={'cells':len(obs),'healthy_donors':obs.donor.nunique(),'genes':len(genes),'observed_genes':int(mapping.observed.sum()),'gene_sha256':hashlib.sha256(('\n'.join(genes)+'\n').encode()).hexdigest(),'sampling':'none; all healthy rows, all original types, all cohorts','input':str(SLE)}
  (out/'preparation_summary.json').write_text(json.dumps(summary,indent=2));(out/'SLE_PREPARED.done').write_text('verified\n');logging.info('SLE PREPARED %s',summary)
  del obj,x
 if not (out/'PARSE_PREPARED.done').exists():
  source=BASE/'Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad'
  with h5py.File(source,'r') as f:
   obs=pd.DataFrame({k:read_column(f['obs'],k) for k in ['donor','cell_type','cytokine']});obs=obs[obs.cytokine=='PBS'].copy();obs['source_row']=obs.index;obs['domain']='Parse';obs['cohort']='Parse';obs['mapped_cell_type']=obs.cell_type
   ds=f['obsm/X_state'];assert ds.shape[1]==2058
   dest=np.lib.format.open_memmap(out/'parse_pbs_x_state.partial.npy',mode='w+',dtype='float32',shape=(len(obs),2058))
   positions=obs.source_row.to_numpy();block=ds.chunks[0] if ds.chunks else 8192
   # Bound read amplification while retaining sequential access to on-disk chunks.
   block=min(max(int(block),128),8192)
   for number,bid in enumerate(np.unique(positions//block)):
    start=int(bid*block);stop=min(start+block,ds.shape[0]);lo=np.searchsorted(positions,start);hi=np.searchsorted(positions,stop)
    dest[lo:hi]=ds[start:stop,:][positions[lo:hi]-start]
    if number%100==0:logging.info('Parse latent selected %s/%s',hi,len(obs))
   assert np.isfinite(dest).all();dest.flush();del dest
  (out/'parse_pbs_x_state.partial.npy').replace(out/'parse_pbs_x_state.npy');obs.to_csv(out/'parse_pbs_manifest.csv',index=False)
  (out/'parse_reference_contract.json').write_text(json.dumps({'source':str(source),'matrix':'obsm/X_state','rows':len(obs),'donors':obs.donor.nunique(),'dim':2058,'sampling':'all PBS, existing frozen SE encoding'},indent=2))
  (out/'PARSE_PREPARED.done').write_text('verified\n')
if __name__=='__main__':main()
