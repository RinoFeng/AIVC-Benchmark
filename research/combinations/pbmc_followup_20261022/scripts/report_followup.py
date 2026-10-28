"""Regenerate a dated report from completed outputs, never infer completion from logs."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import ROOT, write_json

out=ROOT/'report';out.mkdir(exist_ok=True)
base=ROOT/'steps123'
assert (base/'STEPS12_COMPLETE.json').exists() and (base/'STEP3_COMPLETE.json').exists()
m=pd.read_csv(base/'increment_macro.csv');labels=pd.read_csv(base/'controlled_label_summary.csv')
allrows=pd.read_csv(base/'increment_all_groups.csv')
main=allrows[allrows.coverage=='four_arms_ge20']
primary=main[((main.model=='CODEX')&(main.representation=='conditional_mean'))|((main.model=='CellFlow')&(main.representation=='sampled'))].copy()
primary['method']=primary.model+' '+primary.task
stratified={}
for level in ['donor','cell_type','day']:
    other=[v for v in ['donor','day','cell_type'] if v!=level]
    g=primary.groupby(['method',level,'pair']+other).gain_vs_ignore_B.mean()
    for v in reversed(other):
        g=g.groupby([key for key in g.index.names if key!=v]).mean()
    g=g.groupby(['method',level]).mean().unstack('method').reset_index()
    g.to_csv(base/f'primary_increment_by_{level}.csv',index=False);stratified[level]=g
genes=(ROOT.parent/'benchmark_v2_20261021/PBMC/shared/genes.txt').read_text().splitlines()
gene_rows=[]
with np.load(base/'gene_profiles.npz') as profiles:
    for (model,task,representation,pair),group in primary.groupby(['model','task','representation','pair']):
        bydonor=[]
        for donor,sub in group.groupby('donor'):
            byday=[]
            for day,subday in sub.groupby('day'):
                byday.append(np.mean([profiles['|'.join([model,task,representation,pair,ctx])] for ctx in subday.context],axis=0))
            bydonor.append(np.mean(byday,axis=0))
        avg=np.mean(bydonor,axis=0)
        for rank,idx in enumerate(np.argsort(-np.abs(avg[0]),kind='stable')[:50],1):
            gene_rows.append(dict(model=model,task=task,pair=pair,gene=genes[idx],real_increment_rank=rank,
                real_increment=avg[0,idx],predicted_increment=avg[1,idx],absolute_error=abs(avg[0,idx]-avg[1,idx]),
                diagnostic_only=True))
pd.DataFrame(gene_rows).to_csv(base/'top50_increment_genes_diagnostic.csv',index=False)
fig,axes=plt.subplots(1,2,figsize=(14,5),layout='constrained')
names=m.model+' '+m.task+' '+m.representation.str.replace('conditional_mean','mean')
for ax,col,title in zip(axes,['gain_vs_ignore_B','interaction_gain'],['Second-factor increment gain','Interaction residual gain']):
    ax.barh(np.arange(len(m)),m[col],color=['#147d92' if x>0 else '#c77945' for x in m[col]])
    ax.axvline(0,color='black',lw=.8);ax.set_yticks(np.arange(len(m)),names,fontsize=10)
    ax.set_title(title,fontsize=15);ax.set_xlabel('Baseline RMSE minus model RMSE; positive is better',fontsize=11)
fig.savefig(base/'mean_vs_sampled.png',dpi=180);fig.savefig(base/'mean_vs_sampled.pdf');plt.close(fig)

def table(df):
    def fmt(v):
        return f'{v:.4f}' if isinstance(v,(float,np.floating)) else str(v)
    return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(fmt(v) for v in row)+' |' for row in df.itertuples(index=False,name=None))

sections=["""# PBMC 组合预测：增量诊断、多种子与跨 donor 后续实验

日期：2026-10-22。历史 v2 结果原样保留；本目录为独立后续实验。

## 1. 当前结论

步骤 1–3 已完成：第二因子增量、分层定位、固定 control 的标签敏感性检查。
本次主要分析 CODEX 与 CellFlow 的修订版；没有新增 SAMS 训练或性能结论。

最重要的修正是：**CODEX 的条件均值与有限细胞的 Gaussian 抽样均值，不能混为同一种平均响应能力。**
LOCO 条件均值的第二因子增量 RMSE 为 0.0778，低于忽略第二因子的 0.0825，约改善 5.7%；
同一模型用 Gaussian 抽样均值则为 0.1091。这提示生成噪声影响评价，但不证明其分布生成已经可靠。
CellFlow 的组合总响应可以有改善，但第二因子增量目前仍未稳定超过零增量基线。

## 2. 定义与可比性

令 A=IFN-beta，B=IL-6、TNF-alpha 或 IFN-gamma，C 为对应 donor/day/type 的 control。

| 层次 | 真实值 | 模型预测 | 零/简单基线回答的问题 |
|---|---|---|---|
| 总响应 | mean(AB)-mean(C) | mean(pred_AB)-mean(C) | IFNb-only：搬用 A 的效应；加和：搬用 A+B 单因子效应 |
| 第二因子增量 | mean(AB)-mean(A) | mean(pred_AB)-mean(pred_A) | 零增量：B 完全没有额外作用；加和增量：mean(B)-mean(C) |
| 交互残差 | mean(AB)-mean(A)-mean(B)+mean(C) | mean(pred_AB)-mean(pred_A)-mean(pred_B)+mean(input_C) | 零交互：单因子效应可以直接加和 |

全库归一化到 10,000 后 log1p，使用历史训练集确定的 2,000 基因。CellFlow 在训练 PCA100 中预测并解码。
这不是原始计数的算术加和，也不是药理协同/拮抗的临床证据。
CellFlow 的 PCA 重建偏差仍存在；本轮不新增基于其重建表达的 DE precision 生物学结论。

主分析要求 control、A、B、AB 四臂各至少 20 个细胞。每种任务共有 99 个组合×context，其中 63 个进入主分析，
其余低细胞/缺臂记录保留。先平均 cell type，再 day、donor、组合，避免大群体主导。
只有 3 个 donor，细胞不能当作独立生物重复；这里不报告细胞级显著性。

## 3. 第二因子增量与交互结果
""",
table(m[['model','task','representation','increment_rmse','zero_increment_rmse','gain_vs_ignore_B','interaction_gain']]),
"""
`gain` 为基线 RMSE 减模型 RMSE，正值才表示超过基线。CellFlow 表中的 sampled 指输入细胞抽样后的 transport 输出，
不是 CODEX 那种额外 Gaussian decoder 抽样。

![条件均值与抽样均值比较](../steps123/mean_vs_sampled.png)

CODEX LOCO 条件均值的增量改善主要见于 IFNb+IL-6（+0.0096）和 IFNb+IFNg（+0.0070）；
IFNb+TNFa 为 -0.0025，仍未超过忽略第二因子。不能把平均提升解释为三个组合均成功。
单因子→组合任务中，CODEX 即使改用条件均值仍未超过零增量基线。
交互残差的改善与增量改善不等价：单因子预测误差可能在残差中相互抵消，须并列看总响应和增量。

### 分层定位

以下热图保留历史抽样输出口径，与上面的条件均值诊断分开解释。蓝色正值表示增量优于忽略 B；
橙红负值表示变差。每行是组合×donor/day/cell type，不是独立病人重复。

![分层增量增益](../steps123/increment_context_heatmap.png)

![各组合与两个基线](../steps123/increment_baselines.png)

![逐基因增量诊断](../steps123/increment_gene_scatter.png)

逐基因图使用 LOCO 历史抽样输出，每点一个基因，越接近对角线越好。
真实测试 top100 基因仅作为事后误差定位，未用于选基因、训练或选 checkpoint。
分 donor、cell type、day 的明细见 `steps123/increment_by_*.csv`。

## 4. 相同 control 下的标签敏感性

固定 singles 模型，每个 context 使用完全相同的最多 128 个 control，分别预测各单因子和三个组合；
CODEX 使用条件均值，CellFlow 使用固定预测设置。另检查 A+B 与 B+A 顺序不变性。
主分析同时要求三个组合相关的所有臂覆盖，因此比步骤 1–2 更窄，不直接比较两个表的零增量 RMSE。
""",
table(labels[['model','increment_cosine','increment_rmse','zero_increment_rmse','cosine_correct_unique','label_separation_ratio']]),
"""
![相同 control 的标签混淆与匹配](../steps123/controlled_label_heatmap.png)

余弦三选一正确率约为 CODEX 48.1%、CellFlow 56.7%，只是描述性高于三选一的 1/3 参照；
高度相关的三个组合、少量 donor 和非独立 context 不支持据此宣称显著机制识别。
两个模型都产生了不同标签输出，并非完全塌缩。但增量 RMSE 分别 0.1085、0.1115，仍差于零增量 0.0767。
CellFlow 的 IFNb+IL-6 与 IFNb+TNFa 在热图中的响应模式几乎相同，其标签区分能力并不均匀，
不能把总体三选一正确率理解为所有组合都有充分特异性。
**能改变输出、甚至能辨别相对方向，不意味着预测的增量幅度准确。**

## 5. 步骤 4：早期 checkpoint 与多随机种子

固定原网络大小、优化器和数据划分。CellFlow 检查 10k/20k/30k/50k/75k/100k sampler iterations，
独立验证集选择最佳点；20 次梯度累积，100k sampler iterations 不是 100k optimizer updates。
种子为 42/123/2026；四折含 singles 和三折 LOCO。
保留固定 100k 与验证集最优两份测试结果，不能按测试集选 checkpoint。
CODEX 同步进行多种子重复，平均响应主指标使用条件均值，Gaussian 抽样结果单列。

## 6. 步骤 5：留一 donor

H1/H2/H3 依次留出。每折基因选择、PCA、训练、验证均只使用另外两个 donor；
留出 donor 的 PBS 仅允许在最终推理作为输入，单因子和组合的处理细胞只用于评价。
跨 donor 基线来自训练 donor 同 day/type 的真实单因子 delta，先逐 donor 计算再等权平均，
不能搬用被留出 donor 的真实单因子效应构造基线。
若训练 donor 中没有完整匹配的单因子臂，基线明确记为缺失，保留模型预测但不纳入配对增益主表。
具体覆盖见 `audit/baseline_support.csv`，不以目标 donor 的真实处理细胞补齐基线。

CellFlow 改用 type/day 条件编码，避免为新 donor 使用未训练 one-hot 维度。
另设 known_type_day 对照，区分 donor 留出与编码变化的影响。
留一 donor 的特征空间分别由其训练 donor 确定，主比较是每折相对同空间基线的配对增益，
不把不同基因空间的原始误差直接解读为同一尺度的难度差。

步骤 4 全部完成后自动推进步骤 5；任一任务失败则写日志并停止进入下一阶段，修复后可续跑。
这些都是历史结果观察后的探索性后续实验，不宣称是此前预注册的独立确认。

## 7. 运行快照
"""]
status=[];frames=[]
for study in ['early','known_type_day','donor_H1','donor_H2','donor_H3']:
    c=json.loads((ROOT/'studies'/study/'READY.json').read_text())
    for model in ['CellFlow','CODEX']:
        if study=='known_type_day' and model=='CODEX':continue
        for seed in c['seeds']:
            for fold in c['folds']:
                d=ROOT/'runs'/study/model/f'seed_{seed}'/fold
                complete=(d/'EVALUATION_COMPLETE.json').exists()
                status.append(dict(study=study,model=model,seed=seed,fold=fold,evaluated=complete,
                                   training_finished=(d/'TRAIN_COMPLETE.json').exists(),directory=str(d)))
                if complete:frames.append(pd.read_csv(d/'metrics.csv'))
status=pd.DataFrame(status);status.to_csv(out/'status.csv',index=False)
sections.append(table(status.groupby(['study','model']).agg(planned=('fold','size'),evaluated=('evaluated','sum'),training_finished=('training_finished','sum')).reset_index()))
if frames:
    f=pd.concat(frames,ignore_index=True);f.to_csv(out/'followup_all_metrics.csv',index=False)
    f=f[(f.main==True)&f.representation.isin(['conditional_mean','transport'])]
    keys=['study','model','seed','task','checkpoint'];metrics=['response_rmse','response_gain_vs_IFNb','response_gain_vs_additive','increment_rmse','increment_gain','interaction_gain']
    agg=f.groupby(keys+['pair','donor','day'])[metrics].mean().groupby(keys+['pair','donor']).mean()
    agg.reset_index().to_csv(out/'followup_donor_macro.csv',index=False)
    agg=agg.groupby(keys+['pair']).mean().groupby(keys).mean().reset_index()
    agg.to_csv(out/'followup_seed_macro.csv',index=False)
    sections.extend(['\n### 已完成的后续实验（未完成折不纳入）\n',table(agg)])
sections.append("\n## 8. 文件索引\n\n- `steps123/`：前 3 步全部 CSV、PNG/PDF 和完成标记。\n- `studies/`：冻结数据划分、训练专属 PCA 与特征列表。\n- `runs/`：正式模型、验证记录、预测及评估。\n- `engineering/`：工程烟测，不能作为性能结论。\n- `logs/`：逐任务日志；`pipeline.*.log` 为总日志。\n- `scripts/run_stages45.sh`：步骤 4→5 自动顺序编排，内部限 3 张 GPU。\n")
text='\n\n'.join(sections)
anchor='分 donor、cell type、day 的明细见 `steps123/increment_by_*.csv`。'
detail=anchor+'\n\n以下使用平均响应主口径（CODEX 条件均值、CellFlow transport），数值均为相对零增量的 RMSE 改善，正值更好：\n'
for level,title in [('donor','Donor 差异'),('cell_type','细胞类型差异'),('day','Day 差异')]:
    detail+='\n\n#### '+title+'\n\n'+table(stratified[level])
detail+='\n\n每组按真实增量绝对值选出的前 50 个基因、真实值、预测值及误差，见 `steps123/top50_increment_genes_diagnostic.csv`。这是事后诊断，不用于筛选训练基因或调参。\n'
detail+='\nCODEX LOCO 条件均值的收益并非人人一致：H1/H3 为正，H2 略为负；Monocyte 的增量表现明显较差。CellFlow 在当前主分析的三个 donor 和五类细胞中平均增量增益均为负。Day2/Day7 属于不同实验时间条件，不能把差异直接解释为时间泛化能力。\n'
text=text.replace(anchor,detail)
(out/'PBMC组合增量与标签敏感性报告_zh.md').write_text(text)
write_json(ROOT/'STEPS123_COMPLETE.json',dict(increment=True,stratified_diagnostics=True,controlled_labels=True,
            report=str(out/'PBMC组合增量与标签敏感性报告_zh.md')))
