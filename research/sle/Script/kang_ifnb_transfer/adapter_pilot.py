#!/usr/bin/env python3
"""Control-only leave-one-donor-out adapter sensitivity pilot; State stays frozen."""
from analyze import *
from sklearn.decomposition import PCA
from lowdim_adapter_utils import coral_matrix
import torch, yaml
OUT=R/'adapter_lodo'; OUT.mkdir(exist_ok=True)
METRICS=['cosine','spearman','relative_l2_gain','norm_ratio','signed_top100_recovery']

def run(branch):
    from state.tx.models.state_transition import StateTransitionPerturbationModel
    torch.set_num_threads(8); torch.manual_seed(42)
    a=ad.read_h5ad(R/'prepared/control_only_protein.h5ad'); o=a.obs.reset_index(names='barcode');o['donor']=o.donor.astype(str)
    p=runpath(branch); dims=pickle.load(open(p/'var_dims.pkl','rb')); genes=np.asarray(dims['gene_names']).astype(str)
    x=a[:,genes].X.toarray().astype('float32') if branch=='ST_HVG' else np.load(R/'prepared/control_x_state.npy')
    observed=pd.read_csv(R/'prepared/hvg_gene_coverage.tsv',sep='\t').observed.to_numpy(bool)
    fi=np.flatnonzero(observed) if branch=='ST_HVG' else np.arange(2048)
    # Reference uses PBS only, fixed equal counts per reference donor and type.
    refroot=Path('/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907')
    if branch=='ST_HVG':
        src=json.load(open(CACHE/'P0_PARSE_SIGNATURE_CACHE_COMPLETE.json'))['state_real']; ar=ad.read_h5ad(src,backed='r');ro=ar.obs
    else:
        ro=pd.read_csv(refroot/'parse_pbs_manifest.csv');rx=np.load(refroot/'parse_pbs_x_state.npy',mmap_mode='r')
    refs={};refrows=[];rng=np.random.default_rng(42)
    for ct in MAP.values():
        chunks=[]
        for donor in ['Donor3','Donor4','Donor6']:
            sel=ro.donor.astype(str).eq(donor)&ro['cell_type' if branch=='ST_HVG' else 'mapped_cell_type'].astype(str).eq(ct)
            if branch=='ST_HVG':sel &=ro.cytokine.astype(str).eq('PBS')
            ids=np.flatnonzero(sel); assert len(ids)>=256
            ids=np.sort(rng.choice(ids,256,replace=False));chunks.append(np.asarray(ar.X[ids] if branch=='ST_HVG' else rx[ids],dtype='float32'))
            refrows.extend(dict(donor=donor,cell_type=ct,row=int(i)) for i in ids)
        refs[ct]=np.concatenate(chunks)
    if branch=='ST_HVG':ar.file.close()
    pd.DataFrame(refrows).to_csv(OUT/f'{branch}_reference_rows.csv',index=False)
    cfg=yaml.safe_load((p/'config.yaml').read_text());k={s:dims[s] for s in ['input_dim','gene_dim','hvg_dim','output_dim','pert_dim','batch_dim']};k.update(cfg['model']['kwargs'])
    model=StateTransitionPerturbationModel.load_from_checkpoint(p/'checkpoints/best.ckpt',map_location='cpu',weights_only=False,**k).to('cuda').eval().requires_grad_(False)
    perts=torch.load(p/'pert_onehot_map.pt',map_location='cuda',weights_only=False);bs=torch.load(p/'batch_onehot_map.torch',map_location='cuda',weights_only=False)
    inputs=pd.read_csv(R/branch/'input_cells.csv',dtype={'donor':str}); lookup=pd.Index(o.barcode.astype(str))
    methods=['pca_shift','pca_coral']+(['diagonal'] if branch=='ST_SE' else [])
    outputs=[];meta=[];audits=[];fitrows=[]
    for (donor,ct),g in inputs.groupby(['donor','cell_type'],sort=True):
        # Exclude all controls from the evaluation donor during fitting.
        donors=sorted(set(o.donor)-{donor}); pools=[np.flatnonzero(o.donor.eq(d)&o.cell_type.eq(ct)) for d in donors]
        n=min(256,min(map(len,pools)));assert n>0
        rng=np.random.default_rng(42);train=np.concatenate([rng.choice(v,n,replace=False) for v in pools]); assert not o.iloc[train].donor.eq(donor).any()
        fitrows.extend(dict(test_donor=donor,cell_type=ct,barcode=o.iloc[i].barcode,fit_donor=o.iloc[i].donor) for i in train)
        source=x[train][:,fi];target=refs[ct][:,fi]
        pca=PCA(n_components=32,svd_solver='randomized',random_state=42).fit(target)
        u=pca.transform(source);v=pca.transform(target);mu=u.mean(0);mv=v.mean(0);coral=coral_matrix(u,v,.5)
        ids=lookup.get_indexer(g.barcode);assert (ids>=0).all(); original=x[ids]
        for method in methods:
            for alpha in [.25,1.]:
                z=original.copy();sel=z[:,fi]
                if method=='diagonal':
                    sm=source.mean(0);tm=target.mean(0);scale=np.clip(target.std(0)/np.maximum(source.std(0),1e-3),.5,2.)
                    mapped=sel+alpha*(tm-sm+(sel-sm)*(scale-1))
                else:
                    scores=pca.transform(sel);trans=np.eye(32) if method=='pca_shift' else coral
                    mapped=sel+alpha*(mv-mu+(scores-mu)@(trans-np.eye(32)))@pca.components_
                neg=float((mapped<0).mean()) if branch=='ST_HVG' else 0.
                z[:,fi]=np.clip(mapped,0,14) if branch=='ST_HVG' else mapped
                # Preserve SE dataset coordinates: isolate biological adapter effects.
                if branch=='ST_SE':assert np.array_equal(z[:,2048:],original[:,2048:])
                name=f'{branch}_{method}_a{alpha:g}';acc=np.zeros((2,len(genes)),dtype='float64')
                for sid in sorted(g.set_id.unique()):
                    b=z[g.set_id.to_numpy()==sid];nc=len(b);model.cell_sentence_len=nc
                    batch={'ctrl_cell_emb':torch.as_tensor(np.tile(b,(2,1)),device='cuda'),'pert_emb':torch.cat([perts[c].repeat(nc,1) for c in ['PBS','IFN-beta']]),'batch':bs[ct].repeat(2*nc,1)}
                    with torch.inference_mode():out=model.predict_step(batch,0,padded=True)['preds' if branch=='ST_HVG' else 'pert_cell_counts_preds'].reshape(2,nc,-1).float().cpu().numpy()
                    assert np.isfinite(out).all();acc+=out.sum(1,dtype=np.float64)
                outputs.append(np.clip(acc/len(z),0,14));meta.append(dict(donor=donor,cell_type=ct,method=name))
                audits.append(dict(donor=donor,cell_type=ct,method=name,fit_cells=len(train),negative_fraction=neg,changed_fraction=float((z!=original).mean()),input_mean_change=float(abs(z-original).mean())))
                logging.info('%s %s %s done',name,donor,ct)
    np.savez_compressed(OUT/f'{branch}_means.npz',means=np.asarray(outputs),genes=genes)
    pd.DataFrame(meta).to_csv(OUT/f'{branch}_manifest.csv',index=False);pd.DataFrame(audits).to_csv(OUT/f'{branch}_audit.csv',index=False);pd.DataFrame(fitrows).to_csv(OUT/f'{branch}_fit_cells.csv',index=False)

def evaluate_adapters():
    a=ad.read_h5ad(R/'prepared/primary_hvg.h5ad'); mask=a.var.observed.to_numpy(bool);genes=a.var_names[mask];rows=[]
    for branch in ['ST_HVG','ST_SE']:
        v=np.load(OUT/f'{branch}_means.npz');ix=pd.Index(v['genes']).get_indexer(genes);assert (ix>=0).all()
        for i,r in pd.read_csv(OUT/f'{branch}_manifest.csv',dtype={'donor':str}).iterrows():
            q=a.obs.donor.astype(str).eq(r.donor)&a.obs.cell_type.eq(r.cell_type)
            c=a[q&a.obs.stim.eq('ctrl')].X[:,mask];s=a[q&a.obs.stim.eq('stim')].X[:,mask];real=np.asarray(s.mean(0)-c.mean(0)).ravel();m=v['means'][i][:,ix]
            rows.append(dict(donor=r.donor,cell_type=r.cell_type,method=r.method,eligible=min(c.shape[0],s.shape[0])>=20,**score(real,m[1]-m[0])))
    old=pd.read_csv(R/'evaluation/all_context_metrics.csv',dtype={'donor':str});old=old[old.method.isin(['No_change','Parse_real_transfer','ST_HVG','ST_SE'])]
    df=pd.concat([old,pd.DataFrame(rows)],ignore_index=True);df.to_csv(OUT/'all_metrics.csv',index=False)
    donor=df[df.eligible].groupby(['method','donor'])[METRICS].mean();donor.to_csv(OUT/'donor_macro.csv');summary=donor.groupby('method').mean();summary.to_csv(OUT/'summary.csv');print(summary.to_string())
    paired=[]
    for method in summary.index:
        if '_a' not in method:continue
        base='ST_HVG' if method.startswith('ST_HVG') else 'ST_SE'
        for metric in ['cosine','relative_l2_gain']:
            delta=(donor.loc[method,metric]-donor.loc[base,metric]).to_numpy();rng=np.random.default_rng(42);ci=np.quantile(rng.choice(delta,(10000,len(delta)),replace=True).mean(1),[.025,.975]);paired.append(dict(method=method,metric=metric,difference=delta.mean(),ci_low=ci[0],ci_high=ci[1]))
    pd.DataFrame(paired).to_csv(OUT/'paired_vs_unanchored.csv',index=False)
    logging.info('ADAPTER EVALUATION COMPLETE')

if __name__=='__main__':
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
    stage=sys.argv[1]
    if stage in ['ST_HVG','ST_SE']:run(stage)
    else:evaluate_adapters()
