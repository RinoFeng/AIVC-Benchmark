"""Generate the dated integrated report, figures and source-indexed tables."""
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from report_comparability import revise_report

O = Path(__file__).resolve().parents[1]
R = O.parent
F = R/'pbmc_followup_20261022'
N = R/'new_models_benchmark_20261023'
plt.rcParams.update({'font.size':12, 'axes.titlesize':15, 'axes.labelsize':12,
                     'pdf.fonttype':42, 'savefig.dpi':180})


def table(df, columns=None):
    d = df[columns].copy() if columns else df.copy()
    for col in d:
        d[col] = d[col].map(lambda x: '不适用/未定义' if pd.isna(x) else f'{x:.4f}' if isinstance(x,float) else str(x))
    return d.to_markdown(index=False)


def savefig(fig, name):
    for suffix in ['png','pdf']:
        fig.savefig(O/'figures'/f'{name}.{suffix}', bbox_inches='tight')
    plt.close(fig)


def main():
    audit = json.loads((O/'audit/COMPLETE.json').read_text())
    assert audit['failures'] == 0
    assert (O/'oneil/COMPLETE.json').exists()
    main_metrics = pd.read_csv(O/'tables/new_models_all_layers.csv')
    main_metrics = main_metrics[main_metrics.scope=='main']
    pair = pd.read_csv(O/'tables/new_models_pair_metrics.csv')
    pair = pair[pair.scope=='main']
    paired = pd.read_csv(O/'tables/paired_model_differences.csv')
    v2 = pd.read_csv(R/'benchmark_v2_20261021/report/macro.csv')
    pb = v2[(v2.dataset=='PBMC') & (v2.budget!='budget100k')]
    pb.to_csv(O/'tables/PBMC_v2_selected.csv',index=False)
    seeds = pd.read_csv(F/'report/followup_seed_macro.csv')
    chosen = seeds[(seeds.model=='CODEX') | (seeds.checkpoint=='selected100k')]
    early = chosen[chosen.study=='early']
    donors = chosen[chosen.study.str.startswith('donor_')]
    early.to_csv(O/'tables/PBMC_multiseed.csv',index=False)
    donors.to_csv(O/'tables/PBMC_heldout_donor.csv',index=False)
    seed_summary = early.groupby(['model','task'])[['response_rmse','response_gain_vs_IFNb','increment_gain','interaction_gain']].agg(['mean','std'])
    seed_summary.columns = ['_'.join(c) for c in seed_summary.columns]
    seed_summary = seed_summary.reset_index()
    seed_summary.to_csv(O/'tables/PBMC_multiseed_summary.csv',index=False)

    fig, axes = plt.subplots(2,2,figsize=(17,11),layout='constrained')
    rng = np.random.default_rng(42)
    for i,dataset in enumerate(['Norman','ComboSciPlex']):
        for j,metric in enumerate(['gain_vs_additive','gain_vs_zero_interaction']):
            ax=axes[i,j]; sub=main_metrics[main_metrics.dataset==dataset].sort_values(['model','task'])
            labels=[]
            for y,row in enumerate(sub.itertuples()):
                vals=pair[(pair.dataset==dataset)&(pair.model==row.model)&(pair.task==row.task)][metric].dropna()
                value=getattr(row,metric); lo=getattr(row,metric+'_lo'); hi=getattr(row,metric+'_hi')
                ax.scatter(vals,y+rng.uniform(-.12,.12,len(vals)),s=15 if dataset=='Norman' else 40,
                           color='#98a9b1',alpha=.45 if dataset=='Norman' else .85)
                ax.errorbar(value,y,xerr=[[value-lo],[hi-value]],fmt='D',color='#147d92',capsize=5,ms=7)
                labels.append(row.model+' / '+('singles' if row.task=='single_to_combination' else 'pair holdout'))
            ax.set_yticks(range(len(sub)),labels); ax.invert_yaxis(); ax.axvline(0,color='black',lw=1)
            ax.set_title(dataset+(' | Total response' if j==0 else ' | Intrinsic interaction'),pad=14)
            ax.set_xlabel('Baseline RMSE - model RMSE (positive is better)')
            ax.grid(axis='x',alpha=.15)
    savefig(fig,'new_models_paired_gains')

    fig,axes=plt.subplots(1,2,figsize=(15,5.5),layout='constrained')
    for ax,data,title in [(axes[0],early,'Known donors: 3 training seeds'),(axes[1],donors,'Held-out donors: H1 / H2 / H3')]:
        for y,((model,task),sub) in enumerate(data.groupby(['model','task'])):
            values=sub.increment_gain.to_numpy()
            ax.plot([values.mean()],[y],marker='D',color='#b35f2b',ms=8)
            for offset,row in zip(np.linspace(-.22,.22,len(sub)),sub.itertuples()):
                label=str(row.seed) if title.startswith('Known') else row.study.replace('donor_','')
                ax.scatter(row.increment_gain,y+offset,s=55,color='#147d92')
                ax.annotate(label,(row.increment_gain,y+offset),xytext=(5,0),textcoords='offset points',ha='left',va='center',fontsize=10)
        labels=[m+' / '+t for (m,t),_ in data.groupby(['model','task'])]
        ax.set_yticks(range(len(labels)),labels);ax.invert_yaxis();ax.set_ylim(len(labels)-.6,-.55)
        ax.axvline(0,color='black',lw=1);ax.set_title(title,pad=17)
        ax.set_xlabel('Gain over ignoring the second factor');ax.grid(axis='x',alpha=.15)
        ax.margins(x=.12)
    savefig(fig,'PBMC_seed_and_donor_increment')

    oneil=pd.read_csv(O/'oneil/summary.csv')
    folds=pd.read_csv(O/'oneil/fold_metrics.csv')
    fig,axes=plt.subplots(1,2,figsize=(14,5.5),layout='constrained')
    for ax,metric,title in [(axes[0],'pair_macro_rmse','Unseen drug pair: prediction error'),
                            (axes[1],'enrichment_top10pct','Top 10% high-score enrichment')]:
        for i,row in enumerate(oneil.itertuples()):
            values=folds[folds.model==row.model][metric].to_numpy()
            ax.bar(i,values.mean(),width=.65,color='#abc7ca' if 'ID' in row.model else '#ded6c8',
                   hatch=None if 'ID' in row.model else '//',edgecolor='#53646b')
            ax.scatter(i+np.linspace(-.15,.15,len(values)),values,color='#29383e',s=35,zorder=3)
        ax.set_xticks(range(len(oneil)),oneil.model,rotation=15,ha='right')
        ax.set_title(title,pad=15);ax.set_ylabel('RMSE (Loewe score units)' if metric=='pair_macro_rmse' else 'Enrichment vs test prevalence')
    savefig(fig,'oneil_baselines')
    # Preserve original calibrated figures rather than silently changing old results.
    for src,name in [(F/'steps123/mean_vs_sampled','PBMC_mean_vs_sampled'),
                     (F/'steps123/increment_context_heatmap','PBMC_context_increment'),
                     (R/'reports_curated_20261023/figures/v2_pca_de_calibration','PBMC_pca_de_calibration')]:
        for ext in ['png','pdf']:
            shutil.copy2(src.with_suffix('.'+ext),O/'figures'/f'{name}.{ext}')
    # Post-hoc routing audit; no route or threshold is tuned on test results.
    routing=[]
    for fold in ['singles',*[f'loco_{i}' for i in range(1,8)]]:
        run=N/'runs/scBalFlow'/fold
        routes=pd.read_csv(run/'routing.csv')
        metrics=pd.read_csv(run/'metrics.csv')
        t=metrics.merge(routes,left_on='pair',right_on='condition',validate='one_to_one')
        t['fold']=fold
        routing.append(t[['fold','pair','predicted_r2','generate','delta_rmse','identity_rmse','gain_vs_additive']])
    route=pd.concat(routing,ignore_index=True)
    route.to_csv(O/'tables/scBalFlow_test_routing_diagnostic.csv',index=False)

    status_rows=[
        ['PBMC 单因子→组合及 LOCO','完成','CellFlow、修正版 CODEX，各4个训练；CellFlow保留两个预算输出'],
        ['PBMC 增量、标签敏感性、PCA/DE校准','完成','已有独立诊断；本次汇总而不重训'],
        ['PBMC 多seed、留donor、编码对照','完成','24个多seed训练 + 24个留donor训练 + 4个编码对照'],
        ['Norman 单基因→组合及5折组合留出','完成','SAMS-VAE 6/6；新增PerturbNet 6/6'],
        ['ComboSciPlex 单药→组合及7折LOCO','条件表达任务完成','CODEX 8/8；新增scBalFlow 8/8；剂量/时间验证未完成'],
        ['O’Neil 未见药对功能评分基线','本次补完首轮','5外折，训练均值/细胞系均值/Ridge/ExtraTrees；不是DeepSynergy复现'],
        ['MAP 组合预测','阻塞，未完成','缺官方组合组件和匹配资源；不以自建模块冒充完成'],
        ['CINEMA-OT 匹配加和预测扩展','工程检查未通过','ICA不收敛；原生synergy读真实AB，不进入预测榜'],
        ['新组分、新剂量/细胞系、sciPlex4扩展','后续任务，未完成','不是当前两档主实验；需新的划分和数据合同'],
        ['Norman/ComboSciPlex 多seed确认','后续任务，未完成','当前seed42；PBMC的三seed不代表这些数据已有重复']]
    status=pd.DataFrame(status_rows,columns=['方案任务','状态','证据/边界'])
    status.to_csv(O/'tables/plan_completion.csv',index=False)
    # Keep the full audit ledger, but show only completed evaluations in the report.
    displayed_status=status[status['状态'].isin(['完成','条件表达任务完成','本次补完首轮'])].copy()
    displayed_status.to_csv(O/'tables/completed_evaluations.csv',index=False)
    report=["""# 组合扰动预测测评：最终汇总与任务完成审计

结果审计日期：2026-10-27；报告修订日期：2026-10-28。范围：2026-10-20 带教汇报简版方案的三类表达主实验、后续 PBMC 验证、新增 PerturbNet/scBalFlow，以及已完成的功能协同基线。

**本报告仅展示已完成正式评测并通过结果完整性核验的模型与基线。** 未正式评测或工程检查未通过的模型不列入正文；相关历史记录仍保留用于追溯。已完成但未超过基线的结果，以及指标本身的适用限制，均如实保留。

## 1. 给带教的核心结论

1. 三类表达任务的两档主实验已经完成，新增 PerturbNet 和 scBalFlow 也已完成全折评测。
2. **没有组合实验时，当前模型尚未稳定超过强单因子/加和参照。** PBMC 的 IFN-β-only、Norman 和 ComboSciPlex 的加和均是不能省略的基线。
3. **有组合经验不保证更好，模型和数据存在明显交互。** CODEX 在 PBMC 和 ComboSciPlex 的组合留出任务有收益；scBalFlow 本次 LOCO 反而下降，不能概括为所有模型都会因加入组合而改善。
4. PBMC 的 CODEX 条件均值在同 donor 的 LOCO 中出现可重复的小幅第二因子增量收益，但跨 donor 后不再稳定优于忽略第二因子。CellFlow 的总响应较好不代表组合特异增量恢复成功。
5. 新增 PerturbNet 未超过 Norman 加和；scBalFlow 单药档优于本次 CODEX 抽样输出，但仍未超过加和，LOCO 则明显弱于 CODEX。不能据本地适配、单seed结果断言论文模型在所有场景失效。
6. 本次补完 O’Neil 功能协同基线，说明简单身份特征也可产生预测收益；**表达变化预测、非加和交互恢复、功能协同评分是三种不同证据，不合并总榜。**

## 2. 已完成的评测任务
""", table(displayed_status), f"""

本次核验 **{audit['main_outputs']} 个主评测输出、{audit['followup_train_eval_runs']} 个 PBMC 后续训练/评测任务**。40 个主输出对应 36 个独立训练，CellFlow 的两个预算是同一训练的两个输出，不能算成独立重复；52 个后续任务另计。所有正式输出检查完成标记、主指标有限值与范围、文件清单；每个输出抽检首/末预测文件，不声称全量逐元素复算。

审计见 [主任务](audit/main_run_audit.csv)、[后续任务](audit/followup_run_audit.csv)、[结果说明](audit/COMPLETE.json)。SAMS-VAE 的早期指标字段与当前口径不同，主比较使用新增模型目录中已统一重算的 `comparators/SAMS_VAE`，未把缺少新列误判成训练失败。

## 3. 数据、划分与公平性

| 数据 | 内容 | 实际主任务 | 有效支持与边界 |
|---|---|---|---|
| Dong/CINEMA-OT PBMC | 103,518细胞；3 donor；Day2/7；6单因子、3组合、7类细胞 | singles只看对照/单因子；LOCO分别留一个组合 | 每档99组合×context，63个四臂≥20进入v2主表；5类细胞；不是Parse-PBMC90因子数据 |
| Norman | 111,255细胞；K562；105单基因、131双基因CRISPRa | singles及5折无序基因对留出，两个组分均在训练单因子中出现 | 全部131组合、1,048技术背景组；主表117组合、843组；GEM不是患者 |
| ComboSciPlex | 63,378细胞；A549；6单药、25组合 | 仅7个四臂完整组合参与主实验；singles及7折LOCO | LOCO另留一个完整组合验证；其余5组合训练；18个缺单药组合不伪造交互 |
| O’Neil整理版 | 23,052标签行；38药；39细胞系；583药对 | 无序药对整体5折留出 | 合并重复药对×细胞系后22,737单位；不是单细胞数据 |

PBMC singles 的 train/validation/test 为61,575/11,129/30,552；原始总量差262是无匹配对照context排除。Norman singles 为66,078/3,492/41,685；ComboSciPlex singles 为11,815/622/11,447。[所有冻结折数目](tables/frozen_splits.csv)。

PBMC LOCO 的非测试组合允许划出独立验证细胞；ComboSciPlex LOCO 额外留整药对验证，两者验证难度不同，不能混称完全同一合同。各数据集训练对照/单因子确定各自2,000基因、PCA100和带宽；并非Parse公共HVG，也不是跨数据集相同坐标。表达在全库total10,000归一化后log1p尺度评价；负二项模型训练用counts。

PBMC按类型→时间→donor→组合等权；Norman先平均技术背景再平均组合；ComboSciPlex平均组合。不按细胞数加权，不把细胞视为独立患者。低细胞组仍在全量表，不补零。跨donor基线仅来自训练donor，不能使用留出donor的处理细胞构造预测基线。

**ComboSciPlex 的剂量/时间核验仍是缺口。** 当前本地输入无法可靠恢复药理剂量网格，只能解释为已有条件标签下的表达预测。scBalFlow接口中的剂量常数1不是实测剂量，不作剂量外推或临床协同宣称。

## 4. 模型与本地训练合同

| 模型 | 本次使用方式与主要配置 | 解释边界 |
|---|---|---|
| CellFlow | PCA100；hidden2048×3，decoder4096×3；batch1024、lr5e-5、梯度累积20；100k及≤500k验证选点 | 500k采样iterations约25k优化器更新；PCA解码影响DE |
| CODEX | hidden1024/512/256，latent256，batch1024；lr1e-3；最多1000epochs，独立验证早停 | 已修正control输入和单细胞条件分支；条件均值与Gaussian抽样分开 |
| SAMS-VAE | latent200、hidden400、负二项解码、batch512、lr3e-4、固定30k steps | 首轮单seed，固定预算；不能与验证选checkpoint视为同等预算 |
| PerturbNet | GO注释编码器；表达VAE hidden128/latent10/1层/ZINB，700epochs；cINN20 flows、hidden1024、50epochs | 每折从头训练响应模型，仅复用GO先验；生成条件分布，不读取完整control状态做个体输运 |
| scBalFlow | 881位分子指纹双槽；响应MLP1024/512/256；FM dim256、4层、6头、EMA；两阶段各200epochs | 单药仅6个独立响应标签；固定虚拟剂量；不按测试R2路由；本地适配而非原论文逐字复现 |

完整模型合同和架构见[历史模型说明](../reports_curated_20261023/03_组合预测模型原理架构与适用边界_zh.md)及[新增模型配置](../new_models_benchmark_20261023/README.md)。这些文件有历史启动快照，**完成状态以本报告2026-10-27审计为准**。不同模型的预训练先验、预算及输出分布并不相同，本报告不是严格等算力架构竞赛。

## 5. 指标分层与基线

设均值为μC、μA、μB、μAB，真实总效应Δ=μAB−μC，真实增量J=μAB−μA，交互I=μAB−μA−μB+μC。

| 层次 | 计算思路 | 如何判断 | 易混淆或相关指标 |
|---|---|---|---|
| 总效应 | Delta RMSE=sqrt(mean((预测Δ−真实Δ)²))；cosine为效应向量夹角余弦 | RMSE低、cosine高；同时看方向与幅度 | cosine与Spearman常相关；高方向一致不代表强度正确 |
| 基线增益 | 基线RMSE−模型RMSE | 正值才超过基线 | 是RMSE的相对表达，不是额外独立证据 |
| 第二因子增量 | 比较预测AB−预测A与真实J | 优于零增量才说明B有可恢复价值 | 只看AB总响应会被强A掩盖 |
| 内在交互 | 预测I=预测AB−预测A−预测B+实际输入C；比较真实I | 优于零交互，且并列检查A/B误差 | 用真实A/B扣预测AB的oracle残差误差等于总效应误差，不能重复证明交互 |
| 关键基因 | 按绝对效应取top100/500，重叠且方向正确数除K | 高好；100偏强效应，500偏广覆盖 | 不是FDR显著DE；两个K通常相关 |
| 分布 | 同一训练PCA中Energy、有偏MMD²、64投影SW | 低好；等量抽样，不要求逐细胞配对 | 三者部分相关；不覆盖PCA丢失信息 |
| 显著DE辅助 | 每臂同n，MWU+BH<0.05，重复3次；precision/recall及真实/预测DE数 | 检查漏报/误报，不能越多越好 | 受抽样、方差、解码和负值影响；不是native cell-eval |
| 稳健性 | 逐组合/类型/donor与多seed；组合bootstrap | 看收益是否跨条件保留 | 只有3donor；bootstrap不代表病人总体CI，种子不是患者 |

基线：不变化Δ=0；A-only/B-only使用实测训练单因子效应；加和ΔA+ΔB；零交互I=0。PBMC所有组合共享IFN-β，必须额外报告IFN-β-only。基线有实测单因子信息，不是仅用control的应用设定。不能按测试AB误差选择“最好单因子”后声称那是可部署预测规则。

## 6. 表达任务结果

### 6.1 PBMC：总响应改善不等于组合机制恢复

下面是v2抽样/transport口径，CellFlow选≤500k验证最优；CODEX这里是Gaussian抽样，不与后面的条件均值混算。
""",table(pb, ['model','task','delta_rmse','delta_cosine','gain_vs_additive','gain_vs_IFNb_only','gain_vs_zero_interaction']),"""

v2 IFN-β-only RMSE=0.0825，加和=0.1272，不变化=0.2026。CellFlow LOCO RMSE=0.0872，接近但未超过IFN-β-only；CODEX抽样LOCO也没有超过。更长训练的总效应改善不能推出第二因子增量准确。

![条件均值与抽样差异](figures/PBMC_mean_vs_sampled.png)

CODEX同donor LOCO条件均值的第二因子增量RMSE=0.0778，优于零增量0.0825，改善约5.7%；抽样均值为0.1091。条件均值收益不是生成分布准确性的证明。单因子→组合即使用条件均值也未超过零增量。

三seed结果均使用独立验证选择，不按测试挑选最佳seed；下表std是训练seed间标准差，不是患者误差条：
""",table(seed_summary),"""

![多seed和留donor增量](figures/PBMC_seed_and_donor_increment.png)

左图每点一个训练seed，右图每点一个留出donor，菱形为均值；横轴大于0才优于忽略第二因子。CODEX在同donor LOCO的三seed增量收益均为正，但留donor三个实验均为负；CellFlow两类实验未稳定优于零增量。留donor有时总响应超过搬用IFN-β效应，不代表第二因子增量也通过。

![PBMC分层增量](figures/PBMC_context_increment.png)

此热图复用历史抽样口径，不与条件均值表混排。CODEX条件均值的事后分层诊断显示IL-6/IFNγ组合较好、TNFα组合较差，Monocyte尤为困难；属于定位证据，不据此重新选择主分析。类型、时间、donor的异质性不能靠一个总体分数概括。

![PCA对DE的影响](figures/PBMC_pca_de_calibration.png)

仅一侧PBS经过PCA编解码、再与原PBS比较，就会出现大量显著DE；所以本轮DE只作辅助，不据DE precision高低宣布生成模型更懂生物学。

### 6.2 Norman：新增PerturbNet并未超过加和
""",table(main_metrics[main_metrics.dataset=='Norman'],['model','task','n_pairs','delta_rmse','delta_cosine','gain_vs_additive','gain_vs_zero_interaction']),"""

主表117组合，加和RMSE=0.1219。SAMS-VAE约0.1275–0.1278、PerturbNet约0.1307–0.1317，两者平均都弱于加和；PerturbNet cosine在组合留出中略高，但不能抵消幅度误差和交互恢复不足。

新增模型与旧模型使用相同预测基因空间及重算评测器。PerturbNet对SAMS-VAE的配对RMSE改善均值为负，但组合bootstrap区间跨0，**不宣称两者已有稳健的统计胜负**。主表之外的131组合全覆盖结果另存，不能把14个低支持组合误说成没预测。

### 6.3 ComboSciPlex：新增scBalFlow的收益依赖任务
""",table(main_metrics[main_metrics.dataset=='ComboSciPlex'],['model','task','n_pairs','delta_rmse','delta_cosine','gain_vs_additive','gain_vs_zero_interaction']),"""

加和RMSE=0.1903、不变化=0.3124。scBalFlow singles=0.2370，优于CODEX抽样0.3493，但仍弱于加和；LOCO=0.3169，甚至略差于不变化。CODEX LOCO=0.1639优于加和，但内在交互仍弱于零交互，不能称为机制协同恢复成功。

scBalFlow只有6个单药独立响应标签，dummy剂量、两阶段路由、不同验证组合和生成器拟合都可能影响表现；这些是待检验原因，不是已证明因果。已补导出[测试路由诊断](tables/scBalFlow_test_routing_diagnostic.csv)，不根据测试真值调整路由或阈值。

### 6.4 新旧模型配对差异与多层指标

配对改善=旧模型RMSE−新增模型RMSE，正值新增模型更好；先对组合内技术背景平均，再对组合等权。区间为2,000次组合bootstrap描述性95%区间，不能当作外部临床验证。
""",table(paired),"""

![新增模型的配对基线增益](figures/new_models_paired_gains.png)

灰点为单个组合（Norman117个、ComboSciPlex7个），菱形为组合宏平均，横线为描述性bootstrap区间。左列比较总响应对加和的改善，右列比较内在交互对零交互的改善；不把二者混成一个“协同分数”。

其他层级的主表如下。DE为辅助；预测DE数多、precision高或recall高，均不能单独推出机制恢复可靠。
""",table(main_metrics,['dataset','model','task','signed_effect_recovery_at_100','signed_effect_recovery_at_500',
    'energy_pca_biased','sliced_wasserstein_pca','real_deg','pred_deg','deg_precision','deg_recall','pred_negative_fraction']),"""

完整主分析/全覆盖、各组合指标和不确定性保存在 [all layers](tables/new_models_all_layers.csv)、[pair metrics](tables/new_models_pair_metrics.csv)、[覆盖审计](tables/new_models_coverage.csv)。不同模型负预测比例和噪声不同，本次保留原数值并报告，不静默裁剪以改善DE。

## 7. 本次补完：O’Neil功能协同基线

### 为什么补做

它是原方案明确单列的后续支线，之前只有下载和审计，没有预测性能。此次先完成可追溯的低成本基线，而不是强行把表达生成模型迁入功能终点。

数据来自[DeepSynergy作者数据发布](https://www.bioinf.jku.at/software/DeepSynergy/)，标签对应论文所述Loewe功能协同分数；本地行数以文件实际23,052为准，不以论文文字总量替代。原论文解释了由剂量响应曲面计算评分的方法。[原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5925774/)

### 如何做

- 合并同一无序药对×细胞系的重复标签，保留来源条数/min/max；得到22,737个键，不把重复行作为独立验证。
- 复用作者提供的5个fold，并重新检查每个无序药对只在一个fold。每次下一个fold作验证，余下3折选超参数，之后以4个非测试fold重拟合，最终测试该外折。
- 用药物身份multi-hot和细胞系one-hot：没有读取表达特征、未执行下载的pickle、不使用目标组合评分作特征；适用“已知药和细胞系中的新药对”，不是新药外推。
- 基线为训练总均值、训练细胞系均值、Ridge、ExtraTrees。Ridge在1/10/100中选alpha；树200棵、深度16、叶子5/20在验证集中选择；固定seed42。
- 高协同候选定义为高于各非测试训练标签90分位；比较预测top10%的命中富集。预测并列时采用分数权重平分截止位，不让药物名字决定排序。

本次是新冻结的首轮简单基线，不是DeepSynergy复现。高分门槛是相对筛选门槛，不是临床有效或原论文分类阈值；无匹配单药曲线，不重建Bliss/Loewe曲面。
""",table(oneil),"""

![功能评分基线](figures/oneil_baselines.png)

黑点为5个外折，柱为折均值；折间训练集重叠，不视作5个独立实验。训练均值的Spearman未定义，不填成0；其所有样本并列，期望富集为1。

身份特征模型比常数基线有改善，说明**药物身份及细胞背景本身就带来强可预测性**；这不等于模型学到了新药分子机制。后续复杂模型须超过这些基线，才有增量价值。评分单位与表达RMSE不同，不跨任务比较数值大小。

详细产物：[合同](oneil/contract.json)、[冻结标签和fold](oneil/deduplicated_labels_frozen_folds.csv)、[验证选点](oneil/validation_selection.csv)、[每个测试样本预测](oneil/oof_predictions.csv)、[分折指标](oneil/fold_metrics.csv)、[配对区间](oneil/paired_gain_ci.csv)。

## 8. 已完成结果的局限与下一步

| 项目 | 当前不足 | 下一步与解释边界 |
|---|---|---|
| ComboSciPlex剂量时间 | 当前h5ad没有可靠完整元数据 | 回溯原始样本表再冻结剂量合同；当前只作条件表达评测 |
| Norman/药物多seed | 首轮seed42完成，不是多seed确认 | 单独冻结重复预算后再确认，不因本轮差结果盲目调大网络 |
| 未见组分、剂量/细胞系、sciPlex4 | 未包含在当前正式两档结果 | 单列新任务，勿把下载完成当作评测完成 |
| 功能协同深模型/外部验证 | 本次仅简单基线，跨库存在原study重叠 | 核实特征及实验来源，训练复杂模型并做去重外部验证；不声称药效验证完成 |

可以支撑的应用结论是：优先采用强基线对候选组合做初筛，模型只有在总效应、第二因子增量、交互、跨背景稳定性均得到独立证据时，才升级为可靠筛选辅助。当前不能把任一单指标优势解释为“可直接发现有效组合疗法”。

## 9. 本次执行、文件与复现

1. 只读审阅简版方案、v2、PBMC后续实验、新增模型的配置/日志/完成标记；未通过进程列表推断状态。
2. 新建独立目录 `final_review_20261027`，检查冻结划分不重叠、完整组合排除、两组分可见性；核验40个主输出和52个后续任务。
3. SAMS旧评测字段不兼容时转为读取已存在的统一重算结果；初次审计日志保留，未改模型或真值。
4. 补算新旧模型的同支持集配对差异、组合bootstrap、全部支持/主分析双口径及scBalFlow路由诊断。
5. 补做O’Neil身份基线；首轮检查发现常数预测的排序并列需特殊处理，保留初版为`oneil_initial_tie_diagnostic_not_final`，最终改为分数权重处理并列。正式报告只引用`oneil/`。
6. 生成本报告、6组PNG/PDF和明细CSV；历史图明确标出口径，历史文件不覆盖。
7. 2026-10-28仅调整报告展示范围：移除未正式评测及工程检查未通过的模型介绍，同步更新生成脚本；不改变已完成模型的指标、图片和结论。修订前版本保存在`audit/report_revision_20261028_before/`，完整任务台账仍保留在`tables/plan_completion.csv`。

复核主脚本为 `scripts/audit_and_summarize.py`，功能基线为 `scripts/oneil_baselines.py`，本报告与图片由 `scripts/build_report.py` 生成。入口 `run_review.sh` 自动tee日志并严格检查退出码；默认不重新训练已完成的功能基线。输入与脚本哈希见 `audit/source_hashes.json` 和 `oneil/contract.json`。所有命令和结果日志在 `logs/`。

旧报告入口：[主结果与定义](../reports_curated_20261023/01_组合预测主结果与评测说明_zh.md)、[PBMC验证解释](../reports_curated_20261023/02_PBMC组合增量与泛化验证_zh.md)、[原冻结方案](../benchmark_plan_20261020/组合扰动预测测评方案_带教汇报简版_zh.md)。
"""]
    path=O/'组合扰动预测测评_最终汇总与完成审计_zh.md'
    path.write_text(revise_report('\n\n'.join(report)))
    print(path,flush=True)


if __name__ == '__main__':
    main()
