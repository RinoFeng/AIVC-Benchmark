"""Preserve branch evidence, freeze representative choice, and test the existing SE adapter."""
from pathlib import Path
import json,hashlib,shutil
import numpy as np,pandas as pd,joblib
ROOT=Path('/data/zyfeng/State/results/sle_external_validation_20260831')
OLD=ROOT/'multicohort_full_se_20260907'
NEW=ROOT/'se_diagonal_representative_20261015'
REPORT=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_three_branch_State_report_20261015')
NEW.mkdir(exist_ok=True)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 return h.hexdigest()
# Snapshot small final artifacts, not large expression matrices or checkpoints.
snap=NEW/'preserved_three_branch_report';snap.mkdir(exist_ok=True)
files=[]
for p in sorted(REPORT.rglob('*')):
 if not p.is_file():continue
 dest=snap/p.relative_to(REPORT);dest.parent.mkdir(parents=True,exist_ok=True)
 if dest.exists():assert sha(dest)==sha(p), 'Snapshot already exists with different content'
 else:shutil.copy2(p,dest)
 files.append({'source':str(p),'snapshot':str(dest),'sha256':sha(dest),'bytes':dest.stat().st_size})
for p in [ROOT/'sle_three_branch_20261013/experiment_contract.json',ROOT/'sle_three_branch_20261013/flare_comparison/COMPLETE.json',ROOT/'sle_three_branch_20261013/PARALLEL_STATUS.log']:
 dest=snap/p.name
 if not dest.exists():shutil.copy2(p,dest)
 files.append({'source':str(p),'snapshot':str(dest),'sha256':sha(dest),'bytes':dest.stat().st_size})
pd.DataFrame(files).to_csv(NEW/'preservation_manifest.csv',index=False)
a=joblib.load(OLD/'frozen_multicohort_adapters.joblib')
types=sorted(a['parameters']);chosen={'method':'SE_diagonal_C2_only_all_calibration_cells','alpha':float(a['alpha']),'scale_clip':list(a['scale_clip']),'source':str(OLD/'frozen_multicohort_adapters.joblib'),'source_sha256':sha(OLD/'frozen_multicohort_adapters.joblib'),'scope':'existing six types ONLY; not all-type experiment','cell_types':types,'scientific_gate_pass':False,'selection_basis':'interpretability, constrained geometry and available independent healthy QC/direct model-output stress, not disease ranking','no_new_training_or_prediction':True,'next_execution_contract':'Pending clarification: frozen original SE+ST prediction vs retraining with Healthy auxiliary'}
assert chosen['alpha']==.25 and len(types)==6
# Save an independently identifiable adapter with no fallback for unsupported types.
arr={'cell_types':np.asarray(types),'alpha':np.asarray(a['alpha']),'scale_clip':np.asarray(a['scale_clip'])}
for key,j in [('target_mean',0),('target_sd',1)]:arr[key]=np.stack([a['parameters'][t]['target'][j] for t in types])
for key,j in [('source_mean',0),('source_sd',1)]:arr[key]=np.stack([a['parameters'][t]['C2_only'][j] for t in types])
for k in ['source_mean','source_sd','target_mean','target_sd']:assert arr[k].shape==(6,2048) and np.isfinite(arr[k]).all()
assert (arr['source_sd']>0).all()
np.savez_compressed(NEW/'selected_se_diagonal.npz',**arr)
chosen['selected_adapter_sha256']=sha(NEW/'selected_se_diagonal.npz')
obs=pd.read_csv(OLD/'sle_all_healthy_manifest.csv',index_col=0,low_memory=False).reset_index(drop=True)
z=np.load(OLD/'sle_all_healthy_x_state.npy',mmap_mode='r');assert z.shape==(len(obs),2058)
checks=[]
for j,ct in enumerate(types):
 ids=np.flatnonzero(obs.mapped_cell_type.eq(ct))[:64];x=np.asarray(z[ids]).copy();assert len(x)>0
 s=np.clip(arr['target_sd'][j]/arr['source_sd'][j],*a['scale_clip'])
 y=x.copy();y[:,:2048]=x[:,:2048]+a['alpha']*((arr['target_mean'][j]-arr['source_mean'][j])+(x[:,:2048]-arr['source_mean'][j])*(s-1))
 assert np.isfinite(y).all() and np.array_equal(y[:,2048:],x[:,2048:])
 checks.append({'cell_type':ct,'engineering_test_cells':len(x),'min_effective_scale':float((1+a['alpha']*(s-1)).min()),'max_effective_scale':float((1+a['alpha']*(s-1)).max()),'finite':True,'dataset_code_unchanged':True})
pd.DataFrame(checks).to_csv(NEW/'adapter_engineering_checks.csv',index=False)
obs.groupby('mapped_cell_type',dropna=False).size().rename('healthy_cells').reset_index().assign(supported=lambda d:d.mapped_cell_type.isin(types)).to_csv(NEW/'existing_adapter_type_coverage.csv',index=False)
counts=pd.read_csv(OLD/'adapter_fit_counts.csv');counts[counts.branch.eq('C2_only')].to_csv(NEW/'selected_fit_counts.csv',index=False)
metrics=pd.read_csv(OLD/'biology_stress_validation_20260909/biology_metrics.csv');metrics[metrics.branch.isin(['C2_only','Unanchored'])].to_csv(NEW/'selected_historical_healthy_qc.csv',index=False)
ranks=pd.read_csv(OLD/'state_output_stress_90_20260909/disease_direction_rankings.csv');ranks[ranks.branch.isin(['C2_only','Unanchored'])].to_csv(NEW/'selected_historical_90_rankings.csv',index=False)
(NEW/'selection_contract.json').write_text(json.dumps(chosen,indent=2,ensure_ascii=False))
report='''# SE+ST代表性adapter选择与后续执行范围

日期：2026-10-15。

## 保留与纠正

现有三分支正式结果不删除、不改写。报告、图片和小型协议已另存preserved_three_branch_report，SHA256见preservation_manifest.csv。原始权重和预测继续保留原路径，没有复制大量文件。

此次三分支中的Mapping应准确称为“Healthy-only共享encoder适配（scArches式探索分支）”，不是综合历史adapter选出的最佳方案，也不是冻结SE后的独立latent adapter。其效果不能替代所有历史adapter的评价。

## 代表性选择

选 **原始SE biological latent上的受约束diagonal location-scale**。优先采用扩大拟合细胞数后的C2-only、alpha=0.25版本，而不是把旧SE参数塞到scANVI128维latent中。

理由：逐类型位置/尺度变换可解释、强度受约束、全部可用校准细胞拟合且donor等权、保留独立donor检查，并已有真正的State输出stress。选择方法不依据Flare排名，也不称其为经过统一比较的最佳有效方法。历史小样本P1 diagonal虽改善profile相关性，但未通过gate；residual MLP更复杂，未提供更强的可靠性证据。PCA/表达域方案也不能无条件移植到SE。

```text
s = clip(sd_Parse / sd_SLE, 0.5, 2)
z' = z + 0.25 * [(mean_Parse - mean_SLE) + (z - mean_SLE)*(s-1)]
```

仅对2048维biological latent操作，现有版本保留末尾10维dataset embedding。无需非负截断；冻结SE encoder。早期P1曾替换dataset code，和此版本不是相同合同，不应混称同一次实验。

## 已有证据与风险

- 独立C2类型macro F1：raw 0.2589，C2-only 0.5656；C4：0.1743→0.4939。
- C2/C4来源AUROC仍为1.0，没有通过输入可靠性gate。
- 真正State输出stress：Parse预测delta相对原输入的cosine中位0.9323；这里只检验输入变化的输出敏感性，不是预测与实测真值的准确率。
- SLE输出幅度相对原输入增加约31%；有方向改变明显的尾部。
- 已有C2/C4、各3个Healthy donor、6类型、90因子预测完成；只属于旧的小规模敏感性实验。不能拿它充当本次14类型全donor正式预测。
- 该旧90因子实验比较Managed−Healthy，不是本轮C3 Flare−Healthy；汇总distance gain没有变正。方法代表性不等于预期必有正面结果。

## 当前实施边界

本次已执行：归档三分支报告；冻结独立adapter文件；核验6类参数均为2048维、有限；在每类64条既有SE latent上验证变换，确认末尾10维完全保留。该64条测试仅为工程单元检查，**不是新的生物实验或正式预测**。

尚未新训练State、未新跑SLE预测，避免把“选代表方法”擅自变成六类型pilot或错误的跨latent参数复用。

## 两种后续模式必须区分

1. 冻结原SE+ST再预测：回答已训练模型经adapter后能否直接迁移；原SE编码、原2048+10维输入、原decoder均保持。必须有同细胞unanchored对照。
2. 适配后的Healthy纳入State重训：回答Healthy辅助训练是否有帮助；需新增原SE空间的数据及训练合同。不得把scANVI128维State检查点或adapter冒充SE+ST；最好同时有同SE空间、同Healthy辅助但不适配的对照，否则改进混入encoder和训练差异。

若目标仍是全部14类，需要在相同SE编码/预处理、仅Healthy/PBS、独立donor划分下把该**方法**重新拟合到14类，记录低支持类型，禁止对未支持类型静默返回identity。C4曾经查看过，不能再称从未使用过的最终独立验证。Flare只用于规则冻结后的打分。

## 路径

- 本目录selected_se_diagonal.npz：独立的6类代表adapter。
- selection_contract.json：选择理由、范围与来源hash。
- selected_historical_healthy_qc.csv / selected_historical_90_rankings.csv：历史证据，不是新预测。
- adapter_engineering_checks.csv / existing_adapter_type_coverage.csv：此次工程验证及覆盖缺口。
- 原State输出stress报告：/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907/state_output_stress_90_20260909/state_stress_and_ranking_report_zh.md。
'''
(NEW/'representative_adapter_selection_zh.md').write_text(report)
print(json.dumps(chosen,indent=2,ensure_ascii=False));print('PRESERVED',len(files),'files; ENGINEERING CHECK PASSED; no new prediction')
