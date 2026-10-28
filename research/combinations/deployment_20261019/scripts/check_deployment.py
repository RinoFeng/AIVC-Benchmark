from pathlib import Path
import subprocess,os,json,time,sys
R=Path(__file__).resolve().parents[2];O=R/'deployment_20261019';P=R/'envs/modern_combo/bin/python'
mods={'CPA':'cpa','chemCPA':'chemCPA','SAMS_VAE':'sams_vae.models.sams_vae.model','GEARS':'gears','biolord':'biolord','scDisInFact':'scDisInFact','CODEX':'codex.CODEX_reconstruction','Squidiff':'squidiff','scDFM':'src.models.instantiate_model'}
rows=[]
for name,module in mods.items():
 env=dict(os.environ,OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',CUDA_VISIBLE_DEVICES='',WANDB_MODE='disabled')
 code=f"import sys;sys.path[:0]=[{str(R/'models'/name)!r},{str(R/'models'/name/'src')!r}];import importlib; m=importlib.import_module({module!r}); print('IMPORT_OK',getattr(m,'__file__',None))"
 try:
  p=subprocess.run([str(P),'-c',code],cwd=R/'models'/name,env=env,capture_output=True,text=True,timeout=100);status='import_passed' if p.returncode==0 else 'import_failed';out=p.stdout+p.stderr
 except subprocess.TimeoutExpired as e:status='timeout';out=str(e)
 (O/'logs'/f'import_{name}.log').write_text(out);rows.append(dict(model=name,status=status,python=str(P),module=module,scope='import only, not training'));(O/'results/imports.json').write_text(json.dumps(rows,indent=2));print(name,status,flush=True)
