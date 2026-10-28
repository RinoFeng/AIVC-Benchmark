"""Paired model output stress, disease-direction rankings, and historical overlap comparison."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BASE=Path('/data/zyfeng/State/results/sle_external_validation_20260831')
OLD=BASE/'direct_cytokine_screen_90_20260902'
def cos(x,y):return float(x@y/max(np.linalg.norm(x)*np.linalg.norm(y),1e-12))
def rho(x,y):return float(spearmanr(x,y).statistic)
def table(df):
 df=df.round(4).fillna('NA').astype(str);return '\n'.join(['| '+' | '.join(df.columns)+' |','| '+' | '.join(['---']*len(df.columns))+' |']+['| '+' | '.join(row)+' |' for row in df.to_numpy()])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--all-90',action='store_true');args=ap.parse_args()
 name='state_output_stress_90_20260909' if args.all_90 else 'state_output_stress_pilot_20260909';R=BASE/'multicohort_full_se_20260907'/name
 assert (R/'PREDICTION_DONE').exists()
 o=pd.read_csv(R/'predicted_means_manifest.csv');x=np.load(R/'predicted_means.npy');genes=np.load(R/'genes.npy');contract=json.loads((R/'contract.json').read_text())
 a=np.load(OLD/'cache/stse_disease_signatures.npz');assert str(a['feature_hash'].item())==hashlib.sha256(np.arange(len(genes),dtype=np.int64).tobytes()).hexdigest()
 # Reused disease reference has exactly the model gene ordering, not merely matching dimensions.
 import anndata as ad
 ref=ad.read_h5ad(OLD/'cache/stse_selected_base_c2.h5ad',backed='r')
 assert np.array_equal(ref.var_names.astype(str).to_numpy(),genes);ref.file.close()
 disease={str(k).replace('\\t','\t'):v for k,v in zip(a['keys'],a['deltas'])}
 delta={};scores=[];stress=[];ranks=[]
 for (domain,d,ct,b),g in o.groupby(['domain','donor','cell_type','branch']):
  p=g[g.cytokine=='PBS'].index;assert len(p)==1
  for i,row in g[g.cytokine!='PBS'].iterrows():
   v=x[i]-x[p[0]];delta[(domain,d,ct,b,row.cytokine)]=v
   if domain.startswith('SLE'):
    co=domain[-1];target=disease[f'{co}.0\t{ct}'];n=np.linalg.norm(target)
    scores.append(dict(cohort=co,donor=d,cell_type=ct,branch=b,cytokine=row.cytokine,cosine=cos(v,target),distance_gain=float(1-np.linalg.norm(target-v)/max(n,1e-12)),reversal_distance_gain=float(1-np.linalg.norm(target+v)/max(n,1e-12)),norm_ratio=float(np.linalg.norm(v)/max(n,1e-12))))
 for (domain,d,ct,b,cy),v in delta.items():
  if b=='Unanchored':continue
  u=delta[(domain,d,ct,'Unanchored',cy)];top=np.argsort(-abs(u))[:100]
  stress.append(dict(domain=domain,donor=d,cell_type=ct,branch=b,cytokine=cy,cosine=cos(u,v),pearson=float(np.corrcoef(u,v)[0,1]),norm_ratio=float(np.linalg.norm(v)/max(np.linalg.norm(u),1e-12)),top100_sign_match=float(np.mean(np.sign(u[top])==np.sign(v[top])))))
 stress=pd.DataFrame(stress);stress.to_csv(R/'paired_output_stress.csv',index=False)
 for (domain,d,ct,b),g in stress.groupby(['domain','donor','cell_type','branch']):
  n0=[np.linalg.norm(delta[(domain,d,ct,'Unanchored',c)]) for c in g.cytokine];n1=[np.linalg.norm(delta[(domain,d,ct,b,c)]) for c in g.cytokine]
  ranks.append(dict(domain=domain,donor=d,cell_type=ct,branch=b,effect_norm_rank_spearman=rho(n0,n1)))
 ranks=pd.DataFrame(ranks);ranks.to_csv(R/'effect_norm_rank_stability.csv',index=False)
 scores=pd.DataFrame(scores);scores.to_csv(R/'disease_scores_by_donor.csv',index=False)
 agg=scores.groupby(['cohort','branch','cell_type','cytokine']).agg(cosine=('cosine','median'),distance_gain=('distance_gain','median'),reversal_distance_gain=('reversal_distance_gain','median'),norm_ratio=('norm_ratio','median'),positive_donor_fraction=('cosine',lambda x:(x>0).mean())).reset_index()
 rank=agg.groupby(['cohort','branch','cytokine']).agg(score=('cosine','mean'),distance_gain=('distance_gain','mean'),reversal_distance_gain=('reversal_distance_gain','mean'),norm_ratio=('norm_ratio','median'),positive_donor_fraction=('positive_donor_fraction','mean')).reset_index()
 rank['rank']=rank.groupby(['cohort','branch']).score.rank(ascending=False);rank.sort_values(['cohort','branch','rank']).to_csv(R/'disease_direction_rankings.csv',index=False)
 comp=[]
 for (co,b),g in rank.groupby(['cohort','branch']):
  raw=rank[(rank.cohort==co)&(rank.branch=='Unanchored')];joined=g.merge(raw,on='cytokine',suffixes=('_new','_raw'))
  overlap=len(set(joined.nlargest(5,'score_new').cytokine)&set(joined.nlargest(5,'score_raw').cytokine))
  comp.append(dict(cohort=co,branch=b,comparison='paired_new_Unanchored',n=len(joined),spearman=rho(joined.score_new,joined.score_raw),top5_overlap=overlap))
  old=pd.read_csv(OLD/f'st_se/summary_c{co}/all_variant_cytokine_rankings.tsv',sep='\t')
  for variant,h in old.groupby('variant'):
   j=g.merge(h,on='cytokine');overlap=len(set(j.nlargest(5,'score').cytokine)&set(j.nlargest(5,'celltype_macro_median_cosine').cytokine))
   comp.append(dict(cohort=co,branch=b,comparison='historical_'+variant,n=len(j),spearman=rho(j.score,j.celltype_macro_median_cosine),top5_overlap=overlap))
 comp=pd.DataFrame(comp);comp.to_csv(R/'historical_rank_comparison.csv',index=False)
 cross=[]
 for b,g in rank.groupby('branch'):
  j=g[g.cohort=='2'].merge(g[g.cohort=='4'],on='cytokine');cross.append(dict(branch=b,c2_c4_rank_spearman=rho(j.score_x,j.score_y)))
 cross=pd.DataFrame(cross);cross.to_csv(R/'c2_c4_stability.csv',index=False)
 summary=stress.groupby(['domain','branch']).agg(delta_cosine=('cosine','median'),delta_pearson=('pearson','median'),norm_ratio=('norm_ratio','median'),sign_top100=('top100_sign_match','median')).reset_index()
 summary.to_csv(R/'stress_summary.csv',index=False)
 top=rank.sort_values('rank').groupby(['cohort','branch']).head(5).sort_values(['cohort','branch','rank'])
 bottom=rank[rank.score<0].sort_values('score').groupby(['cohort','branch']).head(3).sort_values(['cohort','branch','score'])
 rank.assign(reversal_score=-rank.score).sort_values('score').to_csv(R/'reverse_direction_rankings.csv',index=False)
 fig,axs=plt.subplots(1,2,figsize=(15,6),layout='constrained')
 for ax,co in zip(axs,['2','4']):
  ids=rank[(rank.cohort==co)&(rank.branch=='Unanchored')].sort_values('rank').cytokine.to_list()
  if len(ids)>20:ids=ids[:20]
  for b in ['Unanchored','C2_only','Multi_cohort']:
   vals=rank[(rank.cohort==co)&(rank.branch==b)].set_index('cytokine').loc[ids]
   ax.plot(ids,vals.score,'o-',label=b)
  ax.axhline(0,color='gray',lw=.7);ax.set_title(f'C{co}: disease-direction cosine',fontsize=16);ax.set_ylabel('Cell-type macro median cosine');ax.tick_params(axis='x',rotation=65,labelsize=10);ax.legend()
 fig.savefig(R/'direction_rankings.png',dpi=180);plt.close(fig)
 oldstress=BASE/'direct_cytokine_screen_20260902/st_se/parse_model_stress/diagonal/comparison/model_stress_test_summary.json'
 previous=json.loads(oldstress.read_text())
 paired=comp[comp.comparison=='paired_new_Unanchored'];paired=paired[paired.branch!='Unanchored']
 historical=comp[(comp.comparison=='historical_diagonal')&(comp.branch!='Unanchored')]
 sle_summary=summary[summary.domain.str.startswith('SLE')]
 txt=f'''# 冻结 State 输出 stress 与 SLE 疾病方向排序

## 主要发现

- 新 adapter 相对当前 Unanchored 的疾病方向排名 Spearman 范围为 {paired.spearman.min():.3f}–{paired.spearman.max():.3f}；相对旧 diagonal 分支为 {historical.spearman.min():.3f}–{historical.spearman.max():.3f}。名次大体延续当前 raw 分支，但不能声称与所有历史处理一致。
- SLE 配对预测 delta cosine 中位数范围为 {sle_summary.delta_cosine.min():.3f}–{sle_summary.delta_cosine.max():.3f}，幅度比中位数为 {sle_summary.norm_ratio.min():.3f}–{sle_summary.norm_ratio.max():.3f}。排名稳定不代表完整表达预测不变。
- 汇总正向 distance gain 为正的组合：{int((rank.distance_gain>0).sum())}/{len(rank)}；反向为正：{int((rank.reversal_distance_gain>0).sum())}/{len(rank)}。不能只凭方向排序认定模型已经还原/逆转疾病。计数是按 donor 中位数再按细胞类型平均的汇总，不声称每一个单独 donor/类型分数都为负。
- 当前与历史的 donor、细胞集合和参数不同；本次用于敏感性分析，不把差异归因于单一的“增加拟合细胞数”。

## 范围与实际执行

本次运行真正的冻结 ST+SE checkpoint forward + gene decoder，没有重新训练。{len(contract['conditions'])-1} 个 cytokines 加 PBS；4 Parse donors × 6 types 和 C2/C4 各 3 Healthy donors × 6 types；每组最多 64 个不同细胞。同一组细胞跨条件和 adapter 完全一致，不做 inverse-forward 恒等恢复。末尾 10 维 dataset embedding 原样保留。模型 CPU eval，固定 seed，输出 18,308 genes，均值后截断 [0,14] 与旧 CLI pseudobulk 一致。

Parse donor 对 adapter 拟合留出；只有 Donor6 同时属于 State 训练时的 test，其他三个是 State 训练见过的 donor。因此这是主要用于检查输入变换敏感性的测试，不是四个 donor 的模型 zero-shot 泛化测试。

SLE 是未通过输入 gate 的 **sensitivity prediction**，不是正式疾病候选发布。C2 donors：{contract['sle_c2_donors']}；C4 donors：{contract['sle_c4_donors']}。未根据疾病排序选 donor、adapter 或强度。稀少 strata 少于 64 时取全部，不重复补齐。

推理直接调用项目原模型 predict_step，绕开原 dataloader 的随机 control 重采样；分组内细胞集合长度固定，支持批处理。单组 unpadded 与批处理输出检查的最大逐值差为 {contract['batch_equivalence_max_abs']:.6g}，属于记录在案的数值差，不要求位级相同。与历史排名的差异可能还来自细胞抽样、集合大小及推理聚合不同，不能全归因于 adapter。

## 输出方向与幅度稳定性

每个 branch 的 delta 使用该 branch 自身的 predicted PBS 相减，再与当前同细胞 Unanchored 比较。以下为所有 donor×类型×cytokine 的中位数。

{table(summary)}

低稳定性尾部（各 domain/branch 的 cosine 第 5 百分位和最小值；不能只看中位数）：

{table(stress.groupby(['domain','branch']).agg(cosine_q05=('cosine',lambda x:x.quantile(.05)),cosine_min=('cosine','min')).reset_index())}

效应大小排序是在每个 donor×类型内，对 cytokine 的 delta norm 排序，不是疾病方向排序：

{table(ranks.groupby(['domain','branch']).effect_norm_rank_spearman.median().reset_index())}

仅 State zero-shot Donor6：

{table(stress[(stress.domain=='Parse')&(stress.donor=='Donor6')].groupby('branch').agg(delta_cosine=('cosine','median'),norm_ratio=('norm_ratio','median'),top100_sign=('top100_sign_match','median')).reset_index())}

## SLE 疾病方向排名

复用历史相同 gene 顺序的 donor-balanced Managed−Healthy disease signature（C2/C4 分开），缓存 feature hash 和基因顺序均核对。每位 Healthy donor 的 predicted cytokine−predicted PBS 与 disease delta 计算 cosine；先对 donor 取中位数，再对六类取均值，与历史指标聚合方式一致。正值为疾病同方向，负值为反方向；仅“排名较后”不是疾病逆转。distance gain = 1 − ||disease_delta−pred_delta|| / ||disease_delta||，若负值说明距离并未改善。

![方向比较](direction_rankings.png)

若超过 20 种因子，图中只展示各 cohort 当前 Unanchored 排名前 20 的因子；CSV、相关性和汇总统计使用全部本次测试因子。

各分支前五：

{table(top)}

负方向前三（没有负 cosine 的分支不列；这只是方向，不是已验证治疗候选）：

{table(bottom)}

全部 branch/cohort×cytokine 中，正向 distance gain > 0 的数量为 {int((rank.distance_gain>0).sum())}/{len(rank)}，反向 distance gain > 0 的数量为 {int((rank.reversal_distance_gain>0).sum())}/{len(rank)}。反向 gain 比较 ||disease_delta+pred_delta||，不能由负 cosine 自动推出其大于零。

C2/C4 排名一致性：

{table(cross)}

## 与历史结果比较

比较在共同 cytokines 上计算 score 的 Spearman，不将本次子集排名号与历史全 90 排名号直接比较。paired_new_Unanchored 是本次严格配对比较，historical_* 是历史探索性比较。若此次只有 12 因子，结论仅适用于这 12 个，不能称为 90 因子新排名。

{table(comp)}

旧 diagonal inverse→forward 输出比较报告：cosine 中位数 {previous['median_predicted_delta_cosine']:.4f}，效应 norm 排名 Spearman {previous['median_cytokine_rank_spearman']:.4f}。旧流程为恢复输入且原 dataloader 会随机抽 control，本轮为直接施加 adapter、固定细胞与 cell-type 分组，设计不同，不能通过比较两个数字认定新旧方案谁更优。

## 风险与用途

输出方向稳定不等于输入域已兼容；此前 SLE/Parse 来源 AUROC=1、类型迁移差距仍存在。正 cosine 不证明 cytokine 是疾病病因或阻断一定有效；负 cosine 也不能直接推出治疗效果。保留幅度和 distance gain，不能只看名次。此次疾病 signature 仅用于冻结参数后的打分，未参与调参，但这里只选 3 个 Healthy donors/cohort，不是全量患者独立疗效验证。

文件：本目录 predicted_means.npy/manifest、input_manifest.csv、contract.json 为推理追溯；paired_output_stress.csv、effect_norm_rank_stability.csv、disease_direction_rankings.csv、historical_rank_comparison.csv、c2_c4_stability.csv 为结果。原始模型和旧结果未修改。
'''
 (R/'state_stress_and_ranking_report_zh.md').write_text(txt)
 print(summary.to_string(index=False));print(top.to_string(index=False));print(comp[comp.comparison.isin(['paired_new_Unanchored','historical_diagonal','historical_raw'])].to_string(index=False));print(R/'state_stress_and_ranking_report_zh.md')
if __name__=='__main__':main()
