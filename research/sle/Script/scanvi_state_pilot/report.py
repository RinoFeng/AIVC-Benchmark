from pilot import R,REF
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def md(df):
    d=df.copy().reset_index(drop=True).round(4).astype(str)
    return '| '+' | '.join(d.columns)+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(r)+' |' for r in d.to_numpy())
p=pd.read_csv(R/'parse_test_metrics.csv');r=pd.read_csv(R/'rankings.csv');s=pd.read_csv(R/'sle_scores.csv');h=pd.read_csv(R/'training_history.csv');ct=json.load(open(R/'contract.json'))
summary=p.groupby(['method','donor','cell_type'])[['cosine','distance_gain']].mean().groupby(['method','donor']).mean().groupby('method').mean().reset_index();summary.to_csv(R/'parse_test_summary.csv',index=False)
# Compare rank only across spaces, never directly compare cosine magnitudes.
old=pd.read_csv('/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_90_20260902/summary/all_panel_rankings.tsv',sep='\t');comparisons=[]
for co in [2,4]:
    new=r[(r.cohort==co)&(r.method=='State_scANVI')].set_index('cytokine').cosine
    for panel,g in old[old.screen_cohort.eq(f'C{co}')].groupby('panel'):
        v=g.set_index('cytokine').celltype_macro_median_cosine;ix=new.index.intersection(v.index)
        if len(ix)>=80:comparisons.append(dict(cohort=co,old_panel=panel,n_cytokines=len(ix),spearman=float(spearmanr(new.loc[ix],v.loc[ix]).statistic)))
pd.DataFrame(comparisons).to_csv(R/'historical_rank_comparison.csv',index=False)
cons=s.groupby(['cohort','method','cytokine']).cosine.agg(positive_context_fraction=lambda x:float((x>0).mean()),median_cosine='median',sd_cosine='std').reset_index();cons.to_csv(R/'context_consistency.csv',index=False)
fig,ax=plt.subplots(1,2,figsize=(12,4),layout='constrained');ax[0].plot(h.step,h.train_loss,label='Training energy');ax[0].plot(h.step,h.validation_energy,label='Donor1 validation');ax[0].legend();ax[0].set_xlabel('Step');ax[0].set_title('State in frozen scANVI latent')
v=r[r.method.eq('State_scANVI')].pivot(index='cytokine',columns='cohort',values='cosine');ax[1].scatter(v[2],v[4],s=18);ax[1].set_xlabel('C2 disease-direction cosine');ax[1].set_ylabel('C4 disease-direction cosine');ax[1].set_title('90 cytokines, latent-space scores')
for name in v.mean(axis=1).nlargest(5).index:ax[1].annotate(name,(v.loc[name,2],v.loc[name,4]),fontsize=8)
fig.savefig(R/'training_and_rank_stability.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(13,7),layout='constrained')
for ax,co in zip(axes,[2,4]):
    t=r[(r.cohort==co)&(r.method=='State_scANVI')].nlargest(15,'cosine').sort_values('cosine');ax.barh(t.cytokine,t.cosine,color='#087e8b');ax.set_title(f'C{co}: top15 disease-mimicking directions');ax.set_xlabel('Cosine in standardized scANVI latent')
fig.savefig(R/'top15_latent_rankings.png',dpi=180);plt.close(fig)
text='''# 冻结 scANVI 联合空间内重训 State：SLE90因子探索性试验

## 定位

这是用户要求的“更换编码空间后重新训练State”小规模可行性试验，不是把旧State参数直接用于scANVI。未修改之前失败的gate决定，独立目录显式允许探索；不能视为正式临床验证。

## 数据与空间

使用此前balanced6000、128维scANVI联合reference，reference拟合仅Parse训练供体及SLE C1–C3 Healthy；未使用SLE疾病细胞或C4拟合。已有内部扰动保留检查通过，但C4域AUROC约0.99998，跨域gate未全部通过。C4也已被多次查看，不是新的独立确认集。

Parse共有291600细胞、6类型、90因子+PBS，其中8训练供体147389细胞；Donor1验证，Donor3/4/6测试。训练平衡样本通常每供体×类型×因子上限32；这不是原始近千万细胞完整State训练。

全部SLE504233细胞以完全相同的冻结encoder编码，包含Healthy/Managed/Flare/Treated。本轮预测仅C2/C4 Healthy，疾病方向为各cohort内Managed−Healthy；Flare尚未进行本轮排名。

## State训练合同

128维输入/输出，4层256隐藏维Llama双向State，32细胞集合，batch8集合，energy distribution loss，AdamW lr3e-4，最多3000步。对照与干预取自同一Parse供体×细胞类型。仅训练供体拟合逐latent维标准化。以固定Donor1子集的验证energy最小选择checkpoint，不以SLE结果选模型。

使用仓库原生StateTransitionPerturbationModel及其energy loss；无decoder路径原生ReLU会截断负latent，因此仅在本实验模型实例替换为Identity。没有更改仓库源码。未使用旧SE decoder，不产生表达空间预测。

SLE每Healthy供体×类型固定seed42最多256细胞，分不超过32细胞集合，同一集合用于PBS与所有90因子；delta=预测因子−预测PBS。参考baseline为Parse训练供体真实latent delta等供体平均。

## Parse未见供体验证

'''+md(summary)+'''

上述评价均在训练集标准化后的128维latent中，不是gene-space指标。必须结合基线，不能只因模型训练loss下降就认为迁移成立。

## SLE排序

疾病向量为同cohort内Managed患者均值的等患者平均减Healthy的等患者平均。每个Healthy患者预测delta分别与该向量计算cosine、distance gain和effect norm；患者内不是细胞加权，先类型内等患者平均、再六类型等权。

cosine靠前称为“疾病模拟方向”，不代表细胞因子因果致病；负cosine也不是给药逆转证据。distance gain=1−||disease_delta−pred_delta||/||disease_delta||。

'''
for co in [2,4]:
    text+=f'\n### C{co} 前15\n\n'+md(r[(r.cohort==co)&(r.method=='State_scANVI')].sort_values('disease_mimic_rank').head(15))+'\n'
text+='\n## 排序稳定性\n\n'+md(pd.read_csv(R/'rank_stability.csv'))+'\n\n![训练与排序稳定性](training_and_rank_stability.png)\n\n![前15因子](top15_latent_rankings.png)\n\n## 与旧排名比较\n\n'+md(pd.DataFrame(comparisons))
text+='''

## 可靠性与未完成验证

1. scANVI将细胞类型分类与域整合写入latent，其疾病相似性依赖这一空间的几何。不同空间的cosine绝对值不能直接比较高低；与旧报告只比较排序Spearman。
2. 这是缩小模型和抽样训练的单seed pilot，不能等同于原State完整规模；未证明最优超参数或训练收敛。
3. SLE没有真实90因子刺激测量，只能得到疾病方向一致性，不能证明预测准确或治疗作用。排名稳定也不代表有效。
4. 由于域gate未通过，且没有在该新reference下验证Kang实际响应，当前不支持生产应用。下一步必须先检查Parse测试性能，再补该空间Kang IFNB迁移验证和多seed稳定性。
5. C4与C2可能存在重复患者，本轮未剔除重复者，C2/C4一致性不能称为独立患者复现；C4未参与训练，但也已被此前检查过。
6. Healthy部分参与reference训练，本轮属于目标域无监督适配；疾病状态未参与任何拟合，State仅在Parse扰动数据训练。
7. 本轮只报告latent方向，不包含scANVI decoder还原表达、DEG恢复、药效/安全性评价。不同指标与此前gene-space报告不可直接合并主表。

## 文件与重现

- `contract.json`：模型/数据合同；`source_hashes.txt`：源码和reference校验。
- `training_history.csv`、`best.pt`：训练曲线和最佳checkpoint。
- `ENCODING_COMPLETE.json`：SLE Healthy新编码与缓存一致性校验。
- `parse_test_metrics.csv`：独立Parse供体预测和真实效应搬用基线。
- `sle_predicted_deltas.npz`、`sle_prediction_manifest.csv`、`sle_prediction_cells.csv`：预测delta与输入索引。
- `disease_signatures.npz`、`disease_signature_manifest.csv`：疾病方向。
- `rankings.csv`、`sle_scores.csv`、`rank_stability.csv`：完整90因子排序与患者×类型评分。
- `logs/run.*.log`：执行日志。

脚本入口：`/data/zyfeng/State/Script/scanvi_state_pilot/run.sh`。本轮使用GPU7，流程不依赖网络，不修改旧SLE或Kang结果。
'''
(R/'State_scANVI_SLE_pilot_report_zh.md').write_text(text)
assert r.groupby(['cohort','method']).cytokine.nunique().eq(90).all();assert p.donor.isin(['Donor3','Donor4','Donor6']).all();assert np.isfinite(s[['distance_gain','effect_norm']].to_numpy()).all()
(R/'REPORT_COMPLETE.json').write_text(json.dumps({'rankings_90_per_panel':True,'parse_test_donors_verified':True,'exploratory':True},indent=2));print(summary.to_string(index=False));print(r[r.method.eq('State_scANVI')].groupby('cohort').apply(lambda x:x.nsmallest(5,'disease_mimic_rank')).to_string(index=False));print('REPORT COMPLETE')
extra='''

## 本轮可以得出的结论

- 路线在工程上已跑通：同一冻结scANVI reference下训练State，再读取SLE Healthy预测90因子，不必强行将旧SE模型换输入。
- Parse未见供体cosine为0.321，低于训练供体真实效应搬用0.341；误差改善率为2.9%，高于基线1.2%。尚不能称全面优于基线。
- C2/C4排名Spearman约0.992，但与旧HVG/SE基因空间排名仅约0.36–0.46。稳定可能来自共享几何或系统性偏差，不能当作准确度。
- 新空间C3a、Leptin领先；C2 IFN-beta第22、IFN-omega第18，C4分别第16、第15。不要把这些排序变化解释为发现了更可靠的新靶点，或证明IFN不重要。
- C2仅9/90、C4仅6/90因子的平均distance gain为正，绝大多数预测变化仍不能使健康状态更接近Managed方向的终点。这里是模拟疾病方向，不是预测治疗后的疾病逆转。
- 下一步最有价值的是用该冻结空间下Kang IFNB的实际刺激数据做外部响应验证，并检查多seed及表达decoder后的排名；不是立即将latent前几名作为实验靶点结论。
'''
if (R/'SENSITIVITY.json').exists():
    se=json.load(open(R/'SENSITIVITY.json'));extra+='\n## 元数据敏感性检查\n\n原始分析保留已有元数据标签；另排除含ICC的身份不明控制标签，并在C4排除C1–C3已出现的相同donor ID。仅按现有ID匹配，不等于完成跨表临床身份核验。\n\n'+md(pd.DataFrame(se['comparison']))+'\n\n'+md(pd.read_csv(R/'sensitivity_disease_counts.csv'))+'\n\n详细结果：`sensitivity_rankings.csv`和`SENSITIVITY.json`。此敏感性分析不改变训练或主排名。\n'
with open(R/'State_scANVI_SLE_pilot_report_zh.md','a') as f:f.write(extra)
