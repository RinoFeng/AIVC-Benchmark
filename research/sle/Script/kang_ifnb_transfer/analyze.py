#!/usr/bin/env python3
"""Frozen, control-only Kang IFNB transfer pilot. No target-response fitting."""
import os
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:
    os.environ.setdefault(key,'8')
import argparse, gzip, hashlib, json, logging, pickle, sys
from pathlib import Path
import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse, stats
sys.path[:0]=['/data/zyfeng/State/git_clone/state/src','/data/zyfeng/State/Script/sle_external_validation']
from sle_validation_utils import gene_symbols
R=Path('/data/zyfeng/State/results/kang_ifnb_transfer_20261008')
S=Path('/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804')
CACHE=Path('/data/zyfeng/State/results/sle_external_validation_20260831/p0_delta_se_audit_20260901/parse_st_hvg_signature_cache')
REF=Path('/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad')
MAP={'CD14+ Monocytes':'CD14 Mono','FCGR3A+ Monocytes':'CD16 Mono','NK cells':'NK'}
def runpath(branch):
    x='st_hvg' if branch=='ST_HVG' else 'st_se'
    suffix='protein_hvg2000_sorted_consecutive_150k' if x=='st_hvg' else 'protein_sorted_consecutive_150k'
    return S/x/'donor8_train1_val3_test_zeroshot/seed_42'/f'donor8train_valDonor1_test3_seed42_{x}_{suffix}'
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''): h.update(b)
    return h.hexdigest()
def prepare():
    raw=R/'raw';out=R/'prepared';out.mkdir(exist_ok=True)
    meta=pd.read_csv(raw/'GSE96583_batch2.total.tsne.df.tsv.gz',sep='\t',index_col=0)
    assert meta.index.is_unique
    meta['donor']=meta['ind'].astype(str);meta['cell_type']=meta.cell.map(MAP).fillna('not_in_primary')
    meta.groupby(['donor','cell','stim','multiplets']).size().rename('n').to_csv(out/'all_cell_counts.csv')
    gf=pd.read_csv(raw/'GSE96583_batch2.genes.tsv.gz',sep='\t',header=None,names=['ensembl','symbol'])
    with h5py.File(REF) as f: protein=np.array(gene_symbols(f)).astype(str)
    assert len(set(protein))==len(protein)
    lookup={g:i for i,g in enumerate(protein)}
    rows=np.array([i for i,g in enumerate(gf.symbol) if g in lookup]);cols=np.array([lookup[gf.symbol.iloc[i]] for i in rows])
    projection=sparse.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(gf),len(protein)),dtype=np.float32)
    # Duplicate source symbols are summed in raw count space, before normalization.
    coverage=np.array(projection.sum(0)).ravel()>0
    pieces=[]
    for gsm,matrix,cond in [('GSM2560248','2.1','ctrl'),('GSM2560249','2.2','stim')]:
        logging.info('Reading %s %s',gsm,cond)
        with gzip.open(raw/f'{gsm}_{matrix}.mtx.gz') as f:x=io.mmread(f).T.tocsr().astype(np.float32)
        bc=pd.read_csv(raw/f'{gsm}_barcodes.tsv.gz',header=None)[0].astype(str)
        assert x.shape==(len(bc),len(gf)) and bc.is_unique
        o=meta.loc[meta.stim.eq(cond)].copy()
        source_bc=o.index.to_numpy().copy()
        ix=pd.Index(bc).get_indexer(source_bc)
        for j in np.flatnonzero(ix<0):
            old=str(source_bc[j])
            assert cond=='stim' and old.endswith('-11'), old
            original=old[:-1]
            assert original in meta.index[meta.stim.eq('ctrl')], original
            source_bc[j]=original
        ix=pd.Index(bc).get_indexer(source_bc)
        assert (ix>=0).all() and len(set(ix))==len(ix)==len(bc)
        o['source_barcode']=source_bc
        pd.DataFrame({'annotation_barcode':o.index,'source_barcode':source_bc,'matrix_row':ix}).to_csv(out/f'{cond}_barcode_crosswalk.csv',index=False)
        logging.info('%s barcode renames=%s; complete one-to-one mapping verified',cond,int(np.sum(source_bc!=o.index)))
        x=x[ix]
        assert len(o)==x.shape[0]
        keep=o.multiplets.eq('singlet').to_numpy();o=o.iloc[np.flatnonzero(keep)].copy();x=x[keep]@projection
        lib=np.asarray(x.sum(1)).ravel();assert (lib>0).all()
        x=sparse.diags(1e4/lib)@x;x=x.tocsr();x.data=np.log1p(x.data).astype(np.float32)
        o['protein_library_size']=lib;o['source_sample']=gsm
        pieces.append(ad.AnnData(x,obs=o,var=pd.DataFrame({'observed':coverage},index=protein)))
    allad=ad.concat(pieces,join='inner',merge='same');assert allad.obs_names.is_unique
    allad.write_h5ad(out/'kang_singlets_protein_log1p.h5ad',compression='lzf')
    a=allad[allad.obs.cell_type.isin(MAP.values())].copy()
    a.write_h5ad(out/'primary_protein.h5ad',compression='lzf')
    ctrl=a[a.obs.stim.eq('ctrl')].copy();ctrl.write_h5ad(out/'control_only_protein.h5ad',compression='lzf')
    dims=pickle.load(open(runpath('ST_HVG')/'var_dims.pkl','rb'));genes=np.asarray(dims['gene_names']).astype(str)
    assert set(genes)<=set(protein)
    hv=a[:,genes].copy();hv.write_h5ad(out/'primary_hvg.h5ad',compression='lzf')
    pd.DataFrame({'gene':genes,'observed':hv.var.observed.values}).to_csv(out/'hvg_gene_coverage.tsv',sep='\t',index=False)
    counts=a.obs.groupby(['donor','cell_type','stim'],observed=True).size().unstack(fill_value=0)
    counts['primary_eligible']=(counts.ctrl>=20)&(counts.stim>=20);counts.to_csv(out/'primary_context_counts.csv')
    meta_d=pd.read_csv(CACHE/'parse_delta_metadata.tsv',sep='\t');gm=pd.read_csv(CACHE/'hvg2000_gene_map.tsv',sep='\t').sort_values('column_index')
    assert gm.gene.tolist()==genes.tolist()
    cache=np.load(CACHE/'parse_hvg2000_delta_matrices.npz');base={}
    for ct in MAP.values():
        ix=meta_d.index[(meta_d.cell_type==ct)&(meta_d.cytokine=='IFN-beta')]
        assert len(ix)==3
        base[ct]=cache['parse_real'][ix].mean(0)
    np.savez(out/'parse_real_delta.npz',**base)
    contract={'dataset':'GSE96583 batch2','models':['ST_HVG','ST_SE'],'frozen':True,'adapter':'none','conditions':['PBS','IFN-beta'],
      'cell_type_map':MAP,'excluded':'B/CD4/CD8/DC labels are coarser than Parse; megakaryocytes unsupported; not filtered by performance',
      'normalization':'sum duplicate symbols in counts; protein-universe normalize_total 10000 then log1p; missing input genes zero-filled, evaluation observed genes only',
      'n_singlets':allad.n_obs,'n_primary_cells':a.n_obs,'n_control':ctrl.n_obs,'n_protein':len(protein),'n_observed_protein':int(coverage.sum()),
      'n_observed_hvg':int(hv.var.observed.sum()),'input_all_controls':True,'max_set_len':256,'group_shuffle_seed':42,
      'primary_min_cells_per_arm':20,'primary_delta':'pred_IFNB - pred_PBS; same input cells; means clipped [0,14] as prior pseudobulk',
      'secondary_delta':'pred_IFNB - measured_control_mean (includes basal reconstruction error)',
      'parse_baseline_donors':['Donor3','Donor4','Donor6'],'parse_baseline_aggregation':'equal donor mean per cell type; frozen before reading response scores',
      'potential_science_donor_id_overlap':['1015','1039','1256'],'overlap_status':'exact ID matches only; identity/cross-study provenance not confirmed',
      'se_pretraining_exposure':'unknown; cannot claim encoder never saw Kang','raw_sha256':{p.name:sha(p) for p in raw.glob('GSE96583*') if p.is_file()},
      'cache_sha256':sha(CACHE/'parse_hvg2000_delta_matrices.npz')}
    (R/'contract.json').write_text(json.dumps(contract,indent=2));logging.info('PREPARE COMPLETE %s',contract)
def control_signature():
    a=ad.read_h5ad(R/'prepared/control_only_protein.h5ad')
    h=hashlib.sha256()
    h.update('\n'.join(a.obs_names).encode());h.update('\n'.join(a.var_names).encode())
    x=a.X.tocsr()
    for array in [x.data,x.indices,x.indptr]:h.update(array.tobytes())
    return h.hexdigest()
def encode():
    import torch
    from state.emb.inference import Inference
    torch.manual_seed(42);np.random.seed(42);assert torch.cuda.is_available()
    dest=R/'prepared/control_x_state.npy'
    if dest.exists():
        meta=json.load(open(dest.with_suffix('.json')))
        assert meta['input_logical_sha256']==control_signature(), 'SE cache input mismatch; use a fresh output directory'
        assert meta['output_sha256']==sha(dest), 'SE cache output checksum mismatch'
        logging.info('Using existing verified encoder output');return
    encoder=Inference(protein_embeds=torch.load('/data/zyfeng/State/models/SE-600M/protein_embeddings.pt',map_location='cpu',weights_only=False))
    encoder.load_model('/data/zyfeng/State/models/SE-600M/se600m_epoch16.ckpt')
    encoder.model.to('cuda').eval().requires_grad_(False)
    z=encoder.encode_adata(str(R/'prepared/control_only_protein.h5ad'),batch_size=48)
    a=ad.read_h5ad(R/'prepared/control_only_protein.h5ad',backed='r');assert z.shape==(a.n_obs,2058) and np.isfinite(z).all();a.file.close()
    np.save(dest,z)
    dest.with_suffix('.json').write_text(json.dumps({'input_logical_sha256':control_signature(),'output_sha256':sha(dest),'shape':list(z.shape)},indent=2))
    logging.info('ENCODE COMPLETE %s',z.shape)
def predict(branch):
    import torch,yaml
    from state.tx.models.state_transition import StateTransitionPerturbationModel
    torch.set_num_threads(8);torch.manual_seed(42);np.random.seed(42)
    dev='cuda' if torch.cuda.is_available() else 'cpu';p=runpath(branch)
    cfg=yaml.safe_load((p/'config.yaml').read_text());dims=pickle.load(open(p/'var_dims.pkl','rb'))
    kws={k:dims[k] for k in ['input_dim','gene_dim','hvg_dim','output_dim','pert_dim','batch_dim']};kws.update(cfg['model']['kwargs'])
    model=StateTransitionPerturbationModel.load_from_checkpoint(p/'checkpoints/best.ckpt',map_location='cpu',weights_only=False,**kws).to(dev).eval().requires_grad_(False)
    perts=torch.load(p/'pert_onehot_map.pt',map_location=dev,weights_only=False)
    batches=torch.load(p/'batch_onehot_map.torch',map_location=dev,weights_only=False)
    genes=np.asarray(dims['gene_names']).astype(str)
    a=ad.read_h5ad(R/'prepared/control_only_protein.h5ad');o=a.obs.reset_index(names='barcode')
    x=a[:,genes].X.toarray().astype('float32') if branch=='ST_HVG' else np.load(R/'prepared/control_x_state.npy')
    assert x.shape==(len(o),dims['input_dim']);rng=np.random.default_rng(42)
    out=R/branch;out.mkdir(exist_ok=True);means=[];manifest=[];sample_manifest=[];clip=[]
    for (donor,ct),grp in o.groupby(['donor','cell_type'],sort=True):
        ids=rng.permutation(grp.index.to_numpy());acc=np.zeros((2,len(genes)),dtype='float64');n=0
        # Each cell is used once per condition. Array splits avoid tiny last sets.
        for set_id,ids_block in enumerate(np.array_split(ids,int(np.ceil(len(ids)/256)))):
            nc=len(ids_block);model.cell_sentence_len=nc
            batch={'ctrl_cell_emb':torch.as_tensor(np.tile(x[ids_block],(2,1)),device=dev),
              'pert_emb':torch.cat([perts[c].repeat(nc,1) for c in ['PBS','IFN-beta']]),'batch':batches[ct].repeat(2*nc,1)}
            with torch.inference_mode():
                v=model.predict_step(batch,0,padded=True)
                key='preds' if cfg['data']['kwargs']['embed_key']=='X_hvg' else 'pert_cell_counts_preds'
                v=v[key].reshape(2,nc,-1).float().cpu().numpy()
            assert v.shape==(2,nc,len(genes)) and np.isfinite(v).all()
            acc+=v.sum(1,dtype=np.float64);n+=nc
            sample_manifest.extend({'donor':donor,'cell_type':ct,'barcode':o.iloc[int(i)].barcode,'set_id':set_id} for i in ids_block)
        m=acc/n;clip.append({'donor':donor,'cell_type':ct,'fraction_means_outside_0_14':float(((m<0)|(m>14)).mean())})
        means.append(np.clip(m,0,14));manifest.append({'donor':donor,'cell_type':ct,'n_input_cells':n})
        logging.info('%s %s %s n=%s complete',branch,donor,ct,n)
    np.savez_compressed(out/'predicted_means.npz',means=np.asarray(means),genes=genes)
    pd.DataFrame(manifest).to_csv(out/'manifest.csv',index=False);pd.DataFrame(sample_manifest).to_csv(out/'input_cells.csv',index=False)
    pd.DataFrame(clip).to_csv(out/'clipping.csv',index=False)
    (out/'checkpoint.json').write_text(json.dumps({'path':str(p/'checkpoints/best.ckpt'),'sha256':sha(p/'checkpoints/best.ckpt'),'device':dev,'gene_hash':hashlib.sha256('\n'.join(genes).encode()).hexdigest()},indent=2))
    logging.info('PREDICT COMPLETE %s',branch)
def score(real,pred):
    nr=np.linalg.norm(real);npred=np.linalg.norm(pred);err=np.linalg.norm(real-pred)
    k=min(100,len(real));tr=np.argsort(-np.abs(real),kind='stable')[:k];tp=np.argsort(-np.abs(pred),kind='stable')[:k]
    inter=np.intersect1d(tr,tp)
    return {'cosine':float(real@pred/nr/npred) if nr>0 and npred>0 else np.nan,
      'spearman':float(stats.spearmanr(real,pred).statistic) if np.std(pred)>0 and np.std(real)>0 else np.nan,
      'relative_l2_gain':float(1-err/nr) if nr>0 else np.nan,'norm_ratio':float(npred/nr) if nr>0 else np.nan,
      'signed_top100_recovery':float(np.sum((np.sign(real[inter])==np.sign(pred[inter]))&(pred[inter]!=0))/k) if npred>0 else 0.,
      'mse_delta':float(np.mean((real-pred)**2))}
def evaluate():
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    a=ad.read_h5ad(R/'prepared/primary_hvg.h5ad');mask=a.var.observed.to_numpy(bool);genes=a.var_names.to_numpy()[mask].astype(str)
    baseline=np.load(R/'prepared/parse_real_delta.npz');branches=[b for b in ['ST_HVG','ST_SE'] if (R/b/'predicted_means.npz').exists()]
    predictions={};rows=[];vectors=[];vmeta=[];counts=pd.read_csv(R/'prepared/primary_context_counts.csv').set_index(['donor','cell_type']);counts.index=pd.MultiIndex.from_tuples([(str(d),ct) for d,ct in counts.index])
    for b in branches:
        v=np.load(R/b/'predicted_means.npz');idx=pd.Index(v['genes']).get_indexer(genes);assert (idx>=0).all()
        m=pd.read_csv(R/b/'manifest.csv',dtype={'donor':str});predictions[b]={(r.donor,r.cell_type):v['means'][i][:,idx] for i,r in m.iterrows()}
    for (d,ct),group in a.obs.groupby(['donor','cell_type'],observed=True):
        ctrl=a[(a.obs.donor==d)&(a.obs.cell_type==ct)&a.obs.stim.eq('ctrl')].X[:,mask]
        stim=a[(a.obs.donor==d)&(a.obs.cell_type==ct)&a.obs.stim.eq('stim')].X[:,mask]
        if min(ctrl.shape[0],stim.shape[0])==0:continue
        c=np.asarray(ctrl.mean(0)).ravel();s=np.asarray(stim.mean(0)).ravel();real=s-c
        methods={'No_change':np.zeros_like(real),'Parse_real_transfer':baseline[ct][mask]}
        for b in branches:
            means=predictions[b][(d,ct)];methods[b]=means[1]-means[0];methods[b+'_absolute']=means[1]-c
            rows.append(dict(donor=d,cell_type=ct,method=b+'_PBS_reconstruction',n_ctrl=ctrl.shape[0],n_stim=stim.shape[0],eligible=min(ctrl.shape[0],stim.shape[0])>=20,**score(real,means[0]-c)))
        vectors.append(real);vmeta.append(dict(donor=d,cell_type=ct,method='Real'))
        for method,delta in methods.items():
            rows.append(dict(donor=d,cell_type=ct,method=method,n_ctrl=ctrl.shape[0],n_stim=stim.shape[0],eligible=min(ctrl.shape[0],stim.shape[0])>=20,**score(real,delta)))
            vectors.append(delta);vmeta.append(dict(donor=d,cell_type=ct,method=method))
    out=R/'evaluation';out.mkdir(exist_ok=True);df=pd.DataFrame(rows);df.to_csv(out/'all_context_metrics.csv',index=False)
    np.savez_compressed(out/'delta_vectors.npz',delta=np.asarray(vectors),genes=genes);pd.DataFrame(vmeta).to_csv(out/'delta_manifest.csv',index=False)
    methods=['No_change','Parse_real_transfer']+branches
    primary=df[df.eligible & df.method.isin(methods)]
    metrics=['cosine','spearman','relative_l2_gain','norm_ratio','signed_top100_recovery']
    donor=primary.groupby(['method','donor'])[metrics].mean().reset_index();donor.to_csv(out/'donor_macro_metrics.csv',index=False)
    summary=donor.groupby('method')[metrics].mean().reindex(methods);summary.to_csv(out/'summary.csv')
    # Paired inference at donor level, not treating cell types as independent patients.
    rng=np.random.default_rng(20261008);comparisons=[]
    for b in branches:
        for metric in metrics:
            pivot=donor.pivot(index='donor',columns='method',values=metric)
            diff=(pivot[b]-pivot.Parse_real_transfer).dropna().to_numpy();n=len(diff)
            draws=diff[rng.integers(0,n,size=(10000,n))].mean(1)
            signs=np.array([[(1 if (j>>k)&1 else -1) for k in range(n)] for j in range(2**n)])
            p=float(np.mean(np.abs((signs*diff).mean(1))>=abs(diff.mean())-1e-12))
            comparisons.append(dict(model=b,metric=metric,mean_difference=diff.mean(),ci025=np.quantile(draws,.025),ci975=np.quantile(draws,.975),exact_signflip_p=p,n_donors=n,n_positive=int((diff>0).sum())))
    pd.DataFrame(comparisons).to_csv(out/'paired_donor_comparisons.csv',index=False)
    fig,axs=plt.subplots(2,3,figsize=(16,9),layout='constrained');colors=['#999999','#C58B37','#167A98','#AF4457']
    for ax,metric in zip(axs.flat,metrics):
        for i,method in enumerate(methods):
            vals=donor.loc[donor.method==method,metric].dropna().to_numpy()
            if not len(vals): ax.text(i,.05,'NA',ha='center',fontsize=12);continue
            ax.bar(i,vals.mean(),color=colors[i],alpha=.65,hatch='//' if i<2 else None)
            ax.scatter(np.linspace(i-.12,i+.12,len(vals)),vals,c='black',s=24,zorder=3)
            ax.errorbar(i,vals.mean(),yerr=vals.std(ddof=1),fmt='none',ecolor='black',capsize=5)
        ax.set_xlim(-.5,len(methods)-.5)
        if metric=='norm_ratio':ax.axhline(1,color='gray',ls='--',lw=1);ax.set_ylim(0,1.1)
        ax.set_xticks(range(len(methods)),[m.replace('_',' ') for m in methods],rotation=25,ha='right',fontsize=10);ax.set_title(metric.replace('_',' '),fontsize=14);ax.axhline(0,c='gray',lw=.6)
    axs.flat[-1].axis('off');axs.flat[-1].text(0,.8,'Dots: donor means (8 donors)\nError bars: donor SD\nPrimary: 3 matched cell types\nSame observed HVG space\nNo-change correlation is undefined\nNo response-informed fitting',fontsize=13)
    fig.suptitle('Kang IFN-beta: frozen external transfer',fontsize=20);fig.savefig(out/'donor_macro_comparison.png',dpi=180);plt.close(fig)
    fig,axs=plt.subplots(1,len(branches)+1,figsize=(6*(len(branches)+1),7),layout='constrained',squeeze=False)
    for ax,method in zip(axs.flat,['Parse_real_transfer']+branches):
        pv=primary[primary.method==method].pivot(index='donor',columns='cell_type',values='relative_l2_gain');im=ax.imshow(pv,vmin=-1,vmax=1,cmap='RdBu');ax.set_xticks(range(len(pv.columns)),pv.columns,rotation=30,ha='right');ax.set_yticks(range(len(pv)),pv.index);ax.set_title(method)
        for i in range(len(pv)):
            for j in range(len(pv.columns)):ax.text(j,i,f'{pv.iloc[i,j]:.2f}',ha='center',va='center')
    fig.colorbar(im,ax=list(axs.flat),label='Relative L2 gain (positive is better than no-change)');fig.savefig(out/'context_gain_heatmap.png',dpi=180);plt.close(fig)
    logging.info('EVALUATION COMPLETE\n%s',summary.to_string())
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('stage',choices=['prepare','encode','hvg','se','evaluate']);args=ap.parse_args()
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s',handlers=[logging.FileHandler(R/f'logs/{args.stage}.log'),logging.StreamHandler()])
    {'prepare':prepare,'encode':encode,'hvg':lambda:predict('ST_HVG'),'se':lambda:predict('ST_SE'),'evaluate':evaluate}[args.stage]()
