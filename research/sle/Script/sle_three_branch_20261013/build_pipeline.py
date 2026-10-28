from pathlib import Path
import hashlib,json
D=Path(__file__).resolve().parent
S=Path('/data/zyfeng/State/Script/scanvi_state_alltypes')
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013')
R.mkdir(parents=True,exist_ok=True)
files=['common.py','csr_loading.py','latent_loading.py','prepare.py','pilot_core.py','runtime.py','predict_parse.py','predict_sle.py','state_train.py']
manifest={}
for name in files:
    content=(S/name).read_text();manifest[name]=hashlib.sha256(content.encode()).hexdigest()
    if name=='common.py':content=content.replace("/scanvi_state_alltypes_20261008'","/sle_three_branch_20261013/unadapted'")
    if name=='state_train.py':
        content=content.replace("sys.path.insert(0,'/data/zyfeng/State/Script/scanvi_state_pilot')",'')
        content=content.replace("assert set(o.loc[tr,'donor'])==TRAIN and set(o.loc[o.split.eq('val'),'donor'])=={'Donor1'}", "assert set(o.loc[tr & o.source_domain.eq('Parse').to_numpy(),'donor'])==TRAIN\n    assert set(o.loc[o.split.eq('val'),'donor'])=={'Donor1'}\n    assert o.loc[o.source_domain.eq('SLE'),'cytokine'].eq('PBS').all()")
        content=content.replace("[tr[start:start+65536]].astype('float64')", "[(tr & o.source_domain.eq('Parse').to_numpy())[start:start+65536]].astype('float64')")
        content=content.replace("sampler=EpochSampler(g,keys);", "n_parse_scaler=count;count=int(tr.sum());write_json(ROOT/'healthy_auxiliary_contract.json',{'n_parse_scaler_cells':n_parse_scaler,'n_target_train_cells':count,'n_sle_healthy_targets':int((tr & o.source_domain.eq('SLE').to_numpy()).sum()),'objective':'same energy loss; independently sampled same-cohort/donor/type Healthy -> Healthy under PBS; natural target-cell epoch weighting','disease_used':False});sampler=EpochSampler(g,keys);")
        content=content.replace("encoder='new all-type full-eligible-pool joint reference; 5 percent internal validation'", "encoder='branch-specific frozen 17517-gene reference; see reference contract'")
    if name=='predict_sle.py':
        content=content.replace("'status':'exploratory; Parse baseline not surpassed'", "'status':'exploratory; inspect newly generated Parse evaluation; no assumed superiority'")
        content=content.replace("'State_scANVI'", "'State_scANVI'")
    dest=D/name
    if dest.exists():assert dest.read_text()==content, f'Refuse overwrite {dest}'
    else:dest.write_text(content)
(R/'source_code_snapshot.json').write_text(json.dumps(manifest,indent=2))
