from common import *
import h5py,shutil
from sle_validation_utils import read_column

def main():
 R.mkdir(parents=True,exist_ok=True)
 if (R/'PREPARED.json').exists():log('Existing immutable preparation reused');return
 assert shutil.disk_usage(R).free>80*2**30
 log('Read sorted Parse metadata, not expression X')
 with h5py.File(PARSE) as f:
  po=pd.DataFrame({k:read_column(f['obs'],k) for k in ['donor','cell_type','cytokine']});assert f['obsm/X_state'].shape==(len(po),2058)
  source_stat={'path':str(PARSE),'size':PARSE.stat().st_size,'mtime_ns':PARSE.stat().st_mtime_ns,'matrix':'obsm/X_state','shape':[len(po),2058]}
 po['split']=np.where(po.donor.isin(TRAIN),'train',np.where(po.donor.eq('Donor1'),'val','test'));assert set(po.loc[po.split.eq('test'),'donor'])==TEST
 po['source_domain']='Parse';po['source_index']=np.arange(len(po));po['cohort']='Parse';types=sorted(po.cell_type.unique());assert len(types)==18
 log('Join full Healthy embeddings to audited all-type annotation by raw source_row')
 so=pd.read_csv(OLD/'sle_all_healthy_manifest.csv',index_col=0,low_memory=False).reset_index(drop=True);so['latent_row']=np.arange(len(so))
 meta=pd.read_csv(AUDIT/'sle_metadata.tsv.gz',sep='\t',index_col=0,keep_default_na=False,dtype={'donor':str,'cohort':str})
 so=so[['source_row','latent_row']].merge(meta[['source_row','cell_type','reference_eligible','analysis_state','donor','cohort']],on='source_row',validate='one_to_one').sort_values('latent_row').reset_index(drop=True)
 assert len(so)==486418 and so.analysis_state.eq('Healthy').all()
 sx=np.load(OLD/'sle_all_healthy_x_state.npy',mmap_mode='r');assert sx.shape==(len(so),2058)
 fit=so.reference_eligible & so.cohort.eq('2') & so.cell_type.isin(types) & so.donor.ne('ICC_control')
 c4=set(so.loc[so.cohort.eq('4'),'donor']);assert not set(so.loc[fit,'donor'])&c4
 # Independent tuning/validation identities were frozen by the prior all-type contract.
 po.to_csv(R/'parse_metadata.tsv.gz',sep='\t',index=False)
 pbs=pd.read_csv(OLD/'parse_pbs_manifest.csv');px=np.load(OLD/'parse_pbs_x_state.npy',mmap_mode='r')
 assert np.array_equal(po.iloc[pbs.source_row].donor.to_numpy(),pbs.donor.to_numpy())
 assert np.array_equal(po.iloc[pbs.source_row].cell_type.to_numpy(),pbs.mapped_cell_type.to_numpy())
 def moments(obs,z,ids):
  means=[];seconds=[]
  for _,g in obs.loc[ids].groupby('donor',sort=True):
   total=np.zeros(2048);ss=np.zeros(2048);n=0
   for st in range(0,len(g),4096):
    v=np.asarray(z[g.index[st:st+4096],:2048],dtype='float64');total+=v.sum(0);ss+=(v*v).sum(0);n+=len(v)
   means.append(total/n);seconds.append(ss/n)
  mu=np.mean(means,0);sd=np.sqrt(np.maximum(np.mean(seconds,0)-mu**2,1e-8));return mu,sd,len(means),len(ids)
 pars=[];counts=[];supported=[]
 for ct in sorted(set(so.loc[fit,'cell_type'])):
  si=so.index[fit&so.cell_type.eq(ct)];pi=pbs.index[pbs.donor.isin(TRAIN)&pbs.mapped_cell_type.eq(ct)]
  sm,ss,nd,nc=moments(so,sx,si);tm,ts,npd,npc=moments(pbs,px,pi)
  ok=min(nd,npd)>=3 and min(nc,npc)>=20
  counts.append(dict(cell_type=ct,healthy_donors=nd,healthy_cells=nc,parse_donors=npd,parse_cells=npc,supported=ok,low_support=nc<200))
  if ok:supported.append(ct);pars.append((sm,ss,tm,ts))
 pd.DataFrame(counts).to_csv(R/'adapter_fit_counts.csv',index=False);assert supported
 sm,ss,tm,ts=map(np.stack,zip(*pars));np.savez_compressed(R/'adapter.npz',cell_types=np.array(supported),source_mean=sm,source_sd=ss,target_mean=tm,target_sd=ts,scale=np.clip(ts/ss,.5,2),alpha=.25)
 so['adapter_supported']=so.cell_type.isin(supported);so.to_csv(R/'sle_metadata.tsv.gz',sep='\t',index=False)
 aux=so[so.reference_eligible&so.adapter_supported&so.donor.ne('ICC_control')].copy();assert aux.analysis_state.eq('Healthy').all() and not set(aux.donor)&c4
 aux['source_index']=aux.latent_row;aux['donor']='SLE_C'+aux.cohort+'_'+aux.donor;aux['cytokine']='PBS';aux['split']='train';aux['source_domain']='SLE'
 cols=['donor','cell_type','cytokine','split','source_domain','source_index','cohort'];o=pd.concat([po[cols],aux[cols]],ignore_index=True);o.to_csv(R/'train_metadata.tsv.gz',sep='\t',index=False)
 contract={'scope':'formal supported all-types, all Parse cells and all eligible supported Healthy, no fitting cell cap','types':types,'supported_sle_types':supported,'adapter':'C2-only donor-balanced diagonal alpha=.25 scales [.5,2], refit in frozen SE space','adapter_sha256':sha(R/'adapter.npz'),'parse':source_stat,'healthy_latent':str(OLD/'sle_all_healthy_x_state.npy'),'healthy_latent_sha256':sha(OLD/'sle_all_healthy_x_state.npy'),'fit_healthy_donors':sorted(so.loc[fit,'donor'].unique()),'healthy_auxiliary_donors':sorted(so.loc[so.reference_eligible&so.adapter_supported,'donor'].unique()),'exclude_c4_globally':True,'fit_disease':False,'data_dim':2058,'biological_dim':2048,'dataset_dims':'last10 preserved; no replacement','normalization':'native SE coordinates; no new latent scaling','encoder':'frozen SE600M existing embeddings','training':'original-size trunk, scratch, latent energy only; no gene decoder loss; distinct from original native gene-supervised ST+SE','no_scANVI':True,'selection':'Parse Donor1 only; test Donor3/4/6','min_adapter_donors':3,'min_adapter_cells':20,'n_parse':len(po),'n_aux':len(aux),'training_metadata_sha256':sha(R/'train_metadata.tsv.gz'),'sle_metadata_sha256':sha(R/'sle_metadata.tsv.gz')}
 js(R/'contract.json',contract)
 for b in ['unadapted','diagonal']:
  dest=R/b/'state/data';dest.mkdir(parents=True,exist_ok=True);js(dest/'contract.json',{'shared':sha(R/'contract.json'),'branch':b});js(dest/'COMPLETE.json',{'metadata_only':True,'expression_copied':False})
 js(R/'PREPARED.json',{'contract_sha256':sha(R/'contract.json')});log(f'PREPARED: {len(supported)} supported types; Parse={len(po)} Healthy auxiliary={len(aux)}')
if __name__=='__main__':main()
