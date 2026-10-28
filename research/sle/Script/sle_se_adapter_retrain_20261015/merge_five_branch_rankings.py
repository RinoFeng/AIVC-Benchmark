"""Merge completed C3 Flare ranks; never average cross-latent cosine scores."""
from common import *
import itertools
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=R.parent/'sle_three_branch_20261013'
OUT=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_five_branch_cytokine_rankings_20261016')
OUT.mkdir(parents=True,exist_ok=True)
labels=['scANVI unadapted','scANVI mapping','scANVI joint','SE unadapted','SE diagonal']
f=pd.read_csv(O/'flare_comparison/C3_Flare_celltype_rankings.csv');f=f[f.exposure.eq('all_healthy')].copy();f['branch']='scANVI '+f.branch
parts=[f];donors={};sources=[O/'flare_comparison/C3_Flare_celltype_rankings.csv']
for b in ['unadapted','mapping','joint']:
 p=O/f'flare_comparison/{b}_C3_donor_type.csv';d=pd.read_csv(p);donors['scANVI '+b]=set(map(tuple,d[['donor','cell_type','cytokine']].to_numpy()));sources.append(p)
for b in ['unadapted','diagonal']:
 p=R/b/'state/sle_c3/rankings.csv';d=pd.read_csv(p);d['branch']='SE '+b;d['exposure']='all_healthy';parts.append(d);sources.append(p)
 q=R/b/'state/sle_c3/donor_type_scores.csv';dd=pd.read_csv(q);donors['SE '+b]=set(map(tuple,dd[['donor','cell_type','cytokine']].to_numpy()));sources.append(q)
f=pd.concat(parts,ignore_index=True);assert not f.duplicated(['branch','cell_type','cytokine']).any()
assert f.groupby(['branch','cell_type']).size().eq(90).all()
assert len(f.cell_type.unique())==14 and len(f)==6300
assert all(v==donors[labels[0]] for v in donors.values()),'Donor/type/cytokine mismatch: matched reaggregation required'
assert np.isfinite(f[['cosine','distance_gain','rank']].to_numpy()).all()
f.to_csv(OUT/'five_branch_native_scores_and_ranks.csv',index=False)
w=f.pivot(index=['cell_type','cytokine'],columns='branch',values='rank').reindex(columns=labels)
w.to_csv(OUT/'five_branch_ranks_wide.csv')
# Keep original-SE-coordinate ranks as a separate two-branch sensitivity table.
f[f.branch.str.startswith('SE ')][['branch','cell_type','cytokine','rank','rank_original_SE','cosine_original_SE','distance_gain_original_SE']].to_csv(OUT/'SE_original_coordinate_sensitivity.csv',index=False)
rows=[]
for ct,v in w.groupby(level='cell_type'):
 v=v.droplevel(0)
 for a,b in itertools.combinations(labels,2):
  aa=set(v.index[v[a]<=10]);bb=set(v.index[v[b]<=10]);rows.append(dict(cell_type=ct,branch_a=a,branch_b=b,spearman=v[a].corr(v[b],method='spearman'),top10_overlap=len(aa&bb)))
s=pd.DataFrame(rows);s.to_csv(OUT/'pairwise_stability_by_celltype.csv',index=False)
cons=w.copy();cons['mean_rank']=w.mean(axis=1);cons['best_rank']=w.min(axis=1);cons['worst_rank']=w.max(axis=1);cons['top10_branches']=(w<=10).sum(axis=1)
cons=cons.sort_values(['cell_type','mean_rank']);cons.to_csv(OUT/'descriptive_consensus_by_celltype.csv')
macro=w.groupby('cytokine').mean();macro.to_csv(OUT/'celltype_equal_mean_rank.csv')
def heat(v,path,title,numbers=False):
 fig,ax=plt.subplots(figsize=(11,max(5,len(v)*.30+2)))
 im=ax.imshow(v.to_numpy(),vmin=1,vmax=90,cmap='viridis_r',aspect='auto');ax.set_xticks(range(len(v.columns)),v.columns,rotation=25,ha='right',fontsize=12);ax.set_yticks(range(len(v)),v.index,fontsize=11);ax.set_title(title,fontsize=15,pad=18)
 if numbers:
  for i in range(len(v)):
   for j in range(len(v.columns)):ax.text(j,i,f'{v.iloc[i,j]:.0f}',ha='center',va='center',fontsize=9,color='black' if v.iloc[i,j]<40 else 'white')
 fig.colorbar(im,ax=ax,label='Rank / mean rank (lower = stronger disease-direction cosine)');fig.tight_layout()
 for ext in ['png','pdf']:fig.savefig(OUT/(path+'.'+ext),dpi=170,bbox_inches='tight')
 plt.close(fig)
summary=[]
for ct in sorted(f.cell_type.unique()):
 v=w.loc[ct];ix=v.index[(v<=10).any(axis=1)];v=v.loc[ix];v=v.loc[v.mean(axis=1).sort_values().index];slug=ct.replace('/','_').replace(' ','_')
 heat(v,'top10_'+slug,ct+' | union of five branch Top10',True)
 full=w.loc[ct];heat(full.loc[full.mean(axis=1).sort_values().index],'all90_'+slug,ct+' | all 90 cytokines')
 row={'cell_type':ct}
 for b in labels:row[b]=', '.join(w.loc[ct,b].nsmallest(3).index)
 row['all5_top10']=', '.join(cons.loc[ct].query('top10_branches == 5').index) or 'None';summary.append(row)
top=pd.DataFrame(summary);top.to_csv(OUT/'top3_by_type_and_branch.csv',index=False)
ix=set()
for b in labels:ix.update(macro[b].nsmallest(10).index)
v=macro.loc[sorted(ix)];v=v.loc[v.mean(axis=1).sort_values().index];heat(v,'overall_mean_rank','Cell-type-equal mean rank | union of branch Top10',True)
med=s.groupby(['branch_a','branch_b'])[['spearman','top10_overlap']].median().reset_index();med.to_csv(OUT/'pairwise_stability_median.csv',index=False)
fig,axs=plt.subplots(1,2,figsize=(15,7))
for ax,metric,title in zip(axs,['spearman','top10_overlap'],['Median rank Spearman across 14 cell types','Median Top10 overlap across 14 cell types']):
 m=pd.DataFrame(np.eye(5)*(1 if metric=='spearman' else 10),index=labels,columns=labels)
 for _,rr in med.iterrows():m.loc[rr.branch_a,rr.branch_b]=m.loc[rr.branch_b,rr.branch_a]=rr[metric]
 im=ax.imshow(m,vmin=-1 if metric=='spearman' else 0,vmax=1 if metric=='spearman' else 10,cmap='coolwarm' if metric=='spearman' else 'YlGnBu');ax.set_xticks(range(5),labels,rotation=35,ha='right',fontsize=11);ax.set_yticks(range(5),labels,fontsize=11);ax.set_title(title,fontsize=13)
 for i in range(5):
  for j in range(5):ax.text(j,i,f'{m.iloc[i,j]:.2f}' if metric=='spearman' else f'{m.iloc[i,j]:g}',ha='center',va='center',fontsize=11)
 fig.colorbar(im,ax=ax,shrink=.7)
fig.tight_layout();fig.savefig(OUT/'stability.png',dpi=180,bbox_inches='tight');plt.close(fig)
def md(df):
 return '| '+' | '.join(map(str,df.columns))+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(str(x).replace('|','/') for x in row)+' |' for row in df.itertuples(index=False,name=None))
text='# C3 Flare：五分支 cytokine 排名整合报告\n\n## 范围与结论\n\n合并此前三个 scANVI 分支与当前两个原始 SE 分支，未重新训练或预测。五分支 donor×celltype×cytokine 身份集合完全一致，均为 239 个 Healthy donor×celltype 组合、14 类细胞、90 因子，每分支 1,260 条类型级排名，总计 6,300 条。\n\n共同问题是预测 delta 是否与 C3 Flare−Healthy 群体差异同方向；这不是临床药效排名，也不是疾病细胞真实 cytokine 扰动验证。Healthy 包含拟合见过的身份，不能称全部患者独立验证。\n\n## 比较合同\n\n- 每个类型中先对 Healthy donor 等权汇总 cosine，再按降序排列 90 因子，1 为最同方向；沿用原分支 rank（并列采用 min）。\n- scANVI 三个 latent 与 SE latent 不同，不跨分支平均 cosine、distance gain 或 effect norm；所有横向图片仅比较排名。\n- SE Diagonal 的主表沿用其适配空间排名；另保留 rank_original_SE 作为回到原始 SE 坐标的敏感性表，不能静默混替主结果。\n- 总览是每分支对 14 个类型等权平均排名，并非把所有细胞混合计算。跨五分支平均排名只是描述性共识，五分支高度相关，不是五次独立证据。\n- Flare 不参与 adapter/reference 拟合或 State checkpoint 选择。参考空间训练、损失和维度不一致，不能把分支差异全部归因于 adapter。\n- 稀少类型/少细胞 donor 的排名不确定性更高；本次未重算五分支统一 bootstrap，原 scANVI 的置信区间仅对 Healthy donor 重采样，不能直接比较五分支显著性。\n\n## 跨类型概览\n\n![平均排名](overall_mean_rank.png)\n\n## 分支一致性\n\n![一致性](stability.png)\n\n'+md(med.round(3))+'\n\n## 每类型 Top3 与五分支共同 Top10\n\n'+md(top)+'\n\n## 分类型排名图\n\n图中保留任一分支 Top10 的并集，数字为各分支实际排名；完整 90 因子图与表格亦保留。\n'
for ct in sorted(f.cell_type.unique()):
 slug=ct.replace('/','_').replace(' ','_');text+=f'\n### {ct}\n\n![{ct}](top10_{slug}.png)\n\n[完整90因子图](all90_{slug}.png)\n'
text+='\n## 风险与下一步\n\n排名稳定不等于预测正确。当前 SE 两分支 Parse 留出测试仍未超过真实效应搬用基线，且多数 SLE 因子的 distance gain 为负；方向相似可能伴随强度过大。不同分支一致靠前的因子仅作为待验证候选，应同时检查 donor 稳定性、效应大小、低支持类型和真实扰动证据。反方向因子也不能直接称有效治疗因子。\n\n## 文件索引\n\n- five_branch_native_scores_and_ranks.csv：原始分支分数和排名（含各自坐标定义）。\n- five_branch_ranks_wide.csv：14×90 行、五分支列的完整排名矩阵。\n- descriptive_consensus_by_celltype.csv：平均名次、最差名次与 Top10 支持分支数。\n- SE_original_coordinate_sensitivity.csv：SE 原始坐标敏感性结果。\n- pairwise_stability_by_celltype.csv：逐类型排名相关性及 Top10 重叠。\n'
(OUT/'SLE_five_branch_cytokine_rankings_zh.md').write_text(text)
js(OUT/'manifest.json',{'sources':[{ 'path':str(p),'sha256':sha(p)} for p in sources],'n_rows':len(f),'identical_donor_type_cytokine_keys':True,'scientific_gate_pass':False})
print(med.to_string(index=False));print(top[['cell_type','all5_top10']].to_string(index=False));log('DONE '+str(OUT))
if __name__=='__main__':pass
