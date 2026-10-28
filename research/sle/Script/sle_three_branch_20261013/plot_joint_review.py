"""Completed joint branch only; do not substitute this for the three-branch comparison."""
from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013')
O=R/'flare_partial_joint';O.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':12,'axes.titlesize':14,'savefig.bbox':'tight'})
def save(fig,name):
 fig.savefig(O/(name+'.png'),dpi=180);fig.savefig(O/(name+'.pdf'));plt.close(fig)
h=pd.read_csv(R/'joint/state/training_history.csv');best=h.loc[h.validation_energy.idxmin()]
fig,axes=plt.subplots(1,2,figsize=(12,4.5))
for ax,col,title in zip(axes,['train_loss','validation_energy'],['Training loss','Parse Donor1 validation energy']):
 ax.plot(h.step,h[col]);ax.set(xlabel='Training step',ylabel=col,title=title);ax.grid(alpha=.2)
axes[1].axvline(best.step,color='darkorange',linestyle='--',label=f'Best: {int(best.step):,} steps');axes[1].legend();fig.tight_layout();save(fig,'joint_training')
p=pd.read_csv(R/'joint/state/parse_test_metrics.csv');methods=['Parse_train_transfer','State_scANVI']
fig,axes=plt.subplots(1,2,figsize=(13,5))
for ax,metric in zip(axes,['cosine','distance_gain']):
 d=p.groupby(['donor','method','cell_type'])[metric].mean().groupby(['donor','method']).mean().unstack().reindex(columns=methods)
 for j,m in enumerate(methods):
  x=np.arange(len(d))+(.16 if j else -.16);ax.bar(x,d[m],width=.3,label=m)
 ax.set_xticks(range(len(d)),d.index);ax.set(ylabel=metric,title='Parse held-out response | '+metric);ax.axhline(0,c='gray',lw=.7);ax.legend(fontsize=10)
fig.tight_layout();save(fig,'joint_parse_validation')
f=pd.read_csv(O/'C3_Flare_celltype_rankings.csv');f=f[f.exposure.eq('all_healthy')]
v=f.pivot(index='cytokine',columns='cell_type',values='cosine');v=v.loc[v.mean(axis=1).sort_values(ascending=False).index]
fig,ax=plt.subplots(figsize=(14,24));im=ax.imshow(v,aspect='auto',cmap='RdBu_r',vmin=-1,vmax=1);ax.set_xticks(range(len(v.columns)),v.columns,rotation=50,ha='right');ax.set_yticks(range(len(v)),v.index,fontsize=10);ax.set_title('Joint State: C3 Flare direction similarity\n90 cytokines; equal Healthy-donor mean within cell type');fig.colorbar(im,ax=ax,shrink=.5,label='Cosine (not efficacy)');fig.tight_layout();save(fig,'joint_flare90_cosine')
types=sorted(f.cell_type.unique());fig,axs=plt.subplots(int(np.ceil(len(types)/3)),3,figsize=(19,4.4*int(np.ceil(len(types)/3))),squeeze=False)
for ax,ct in zip(axs.flat,types):
 g=f[f.cell_type.eq(ct)].nlargest(8,'cosine').sort_values('cosine');y=np.arange(len(g));ax.barh(y,g.cosine,color='#287f8e');ax.errorbar(g.cosine,y,xerr=np.maximum(0,np.vstack([g.cosine-g.cosine_low,g.cosine_high-g.cosine])),fmt='none',color='black',capsize=2);ax.set_yticks(y,g.cytokine,fontsize=10);ax.set_title(ct);ax.set_xlabel('Cosine; Healthy-donor bootstrap 95% CI');ax.axvline(0,c='gray',lw=.7)
for ax in list(axs.flat)[len(types):]:ax.axis('off')
fig.suptitle('Exploratory disease-direction candidates, not validated targets',fontsize=18);fig.tight_layout(rect=(0,0,1,.975));save(fig,'joint_flare_top8')
summary=pd.read_csv(R/'joint/state/parse_test_summary.csv',index_col='method');top=f.sort_values('cosine',ascending=False).groupby('cell_type',sort=True).head(1)
def table(df):
 return '| '+' | '.join(map(str,df.columns))+' |\n|'+'|'.join(['---']*len(df.columns))+'|\n'+'\n'.join('| '+' | '.join(str(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))
report=f'''# 三分支训练与 Joint 预测阶段报告（2026-10-14）

## 完成情况

- Joint：150,000 步 State 训练、Parse 留出测试、SLE 90 因子预测已完成；不是新启动重复预测。
- Unadapted / Mapping：Parse-only scVI 100 epochs 已完成；scANVI 首轮因标签越界退出，尚未完成三分支对比。
- 错误原因：未使用的 Unknown 分类在标签列表中间，pDC 标签编号超出分类器范围。修复显式将 Unknown 放到末尾，保留全部 18 类并增加标签编号检查；不重训已完成的 scVI。

## 训练与真实响应验证

Joint 最佳检查点为 {int(best.step):,} 步，验证 energy = {best.validation_energy:.4f}；训练完成不等于最后检查点最佳。

![训练曲线](joint_training.png)

以下沿用已有 summary 的宏平均：先在 donor×cell type 内平均 cytokine，再等权平均 cell type 和 donor；不是 SLE 真实扰动验证：

{table(summary.round(4).reset_index())}

![Parse 留出验证](joint_parse_validation.png)

State 目前未超过 Parse 真实效应搬用基线。因此不能从 UMAP 混合或 SLE 预测成功推出迁移优于基线、发现有效靶点。

## SLE C3 Flare 排名

比较预测 cytokine delta 与真实 Flare−Healthy 疾病方向，在每个 cell type 内对 Healthy donor 等权汇总。高正 cosine 表示疾病同方向，不代表因果致病，也不直接证明阻断有效。distance gain 衡量距离改善而非仅方向，需与 effect norm 同时解读。分数处于 Joint 标准化 latent，不与其他 encoder 的绝对分数直接比较。

![全部90因子](joint_flare90_cosine.png)

![分类型候选](joint_flare_top8.png)

每类首位（完整 90 因子表见 `C3_Flare_celltype_rankings.csv`）：

{table(top[['cell_type','cytokine','cosine','distance_gain','n_healthy_donors','n_flare_donors']].round(4))}

误差条只 bootstrap Healthy donors，Flare signature 固定，未包含疾病端全部不确定性；CSV 同时保留 fit_seen / heldout_identity 分层。Healthy 纳入训练，但 Flare 未用于训练或选检查点。不能将本页视作冻结 C4 验证通过。

## 后续

修复后续跑 Parse-only scANVI、Healthy query adaptation、两分支编码、统一条件 UMAP/QC 和 State 训练预测。三分支完成后再比较排序稳定性；当前不拼接旧 UMAP 冒充统一比较，也不写入三分支完成标记。
'''
(O/'joint_progress_and_predictions_zh.md').write_text(report)
print(summary);print(top[['cell_type','cytokine','cosine']].to_string(index=False));print(O/'joint_progress_and_predictions_zh.md')
