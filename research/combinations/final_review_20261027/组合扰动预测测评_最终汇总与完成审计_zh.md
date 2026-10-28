# 组合扰动预测测评：最终汇总与任务完成审计
报告日期：2026-10-28。范围：2026-10-20 实验方案的三类表达主实验、后续 PBMC 验证、新增 PerturbNet/scBalFlow，以及已完成的功能协同基线。



## 1. 核心结论

1. 三类表达任务的两档主实验已经完成，新增 PerturbNet 和 scBalFlow 也已完成全折评测。
2. **没有组合实验时，当前模型尚未稳定超过强单因子/加和参照。** PBMC 的 IFN-β-only、Norman 和 ComboSciPlex 的加和均是不能省略的基线。
3. **有组合经验不保证更好，模型和数据存在明显交互。** CODEX 在 PBMC 和 ComboSciPlex 的组合留出任务有收益；scBalFlow 本次 LOCO 反而下降，不能概括为所有模型都会因加入组合而改善。
4. PBMC 的 CODEX 条件均值在同 donor 的 LOCO 中出现可重复的小幅第二因子增量收益，但跨 donor 后不再稳定优于忽略第二因子。CellFlow 的总响应较好不代表组合特异增量恢复成功。
5. 新增 PerturbNet 未超过 Norman 加和；scBalFlow 单药档优于本次 CODEX 抽样输出，但仍未超过加和，LOCO 则明显弱于 CODEX。不能据本地适配、单seed结果断言论文模型在所有场景失效。
6. 本次补完 O’Neil 功能协同基线，说明简单身份特征也可产生预测收益；**表达变化预测、非加和交互恢复、功能协同评分是三种不同证据，不合并总榜。**

## 2. 已完成的评测任务


| 方案任务                      | 状态       | 证据/边界                                           |
|:--------------------------|:---------|:------------------------------------------------|
| PBMC 单因子→组合及 LOCO         | 完成       | CellFlow、修正版 CODEX，各4个训练；CellFlow保留两个预算输出       |
| PBMC 增量、标签敏感性、PCA/DE校准    | 完成       | 已有独立诊断；本次汇总而不重训                                 |
| PBMC 多seed、留donor、编码对照    | 完成       | 24个多seed训练 + 24个留donor训练 + 4个编码对照               |
| Norman 单基因→组合及5折组合留出      | 完成       | SAMS-VAE 6/6；新增PerturbNet 6/6                   |
| ComboSciPlex 单药→组合及7折LOCO | 条件表达任务完成 | CODEX 8/8；新增scBalFlow 8/8；剂量/时间验证未完成            |
| O’Neil 未见药对功能评分基线         | 本次补完首轮   | 5外折，训练均值/细胞系均值/Ridge/ExtraTrees；不是DeepSynergy复现 |



本次核验 **40 个主评测输出、52 个 PBMC 后续训练/评测任务**。40 个主输出对应 36 个独立训练，CellFlow 的两个预算是同一训练的两个输出，不能算成独立重复；52 个后续任务另计。所有正式输出检查完成标记、主指标有限值与范围、文件清单；每个输出抽检首/末预测文件，不声称全量逐元素复算。

审计见 [主任务](../../../docs/local_only_research_sources.md#source-b36349b11f47c69d)、[后续任务](../../../docs/local_only_research_sources.md#source-fb8ca6e023a9a488)、[结果说明](../../../docs/local_only_research_sources.md#source-1260681e439145ce)。SAMS-VAE 的早期指标字段与当前口径不同，主比较使用新增模型目录中已统一重算的 `comparators/SAMS_VAE`，未把缺少新列误判成训练失败。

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


| model    | task    |   delta_rmse |   delta_cosine |   gain_vs_additive |   gain_vs_IFNb_only |   gain_vs_zero_interaction |
|:---------|:--------|-------------:|---------------:|-------------------:|--------------------:|---------------------------:|
| CODEX    | LOCO    |       0.093  |         0.8881 |             0.0343 |             -0.0105 |                    -0.0032 |
| CODEX    | singles |       0.1212 |         0.8052 |             0.006  |             -0.0387 |                    -0.0238 |
| CellFlow | LOCO    |       0.0872 |         0.9185 |             0.0401 |             -0.0047 |                     0.0007 |
| CellFlow | singles |       0.0998 |         0.8949 |             0.0275 |             -0.0172 |                    -0.0155 |



v2 IFN-β-only RMSE=0.0825，加和=0.1272，不变化=0.2026。CellFlow LOCO RMSE=0.0872，接近但未超过IFN-β-only；CODEX抽样LOCO也没有超过。更长训练的总效应改善不能推出第二因子增量准确。

![条件均值与抽样差异](figures/PBMC_mean_vs_sampled.png)

CODEX同donor LOCO条件均值的第二因子增量RMSE=0.0778，优于零增量0.0825，改善约5.7%；抽样均值为0.1091。条件均值收益不是生成分布准确性的证明。单因子→组合即使用条件均值也未超过零增量。

<!-- comparability:pbmc-contract:start -->
**前后两表不是同一预算/输出方式的重复实验。** 上表 CellFlow 使用最高500k预算内验证选点，CODEX使用Gaussian抽样；下面三seed表则使用CODEX条件均值及CellFlow的100k预算内验证选点。不能把前后数字变化归因于seed，也不能声称已完成CellFlow 500k三seed验证。

| 结果位置 | 模型 | 输出方式 | 检查点/预算口径 |
|---|---|---|---|
| v2主表 | CellFlow | transport样本的均值 | 最高500k预算，验证集选点 |
| v2主表 | CODEX | Gaussian抽样均值 | v2验证集选点，不是条件均值 |
| 下方三seed表 | CellFlow | transport样本的均值 | selected100k，100k预算内验证选点 |
| 下方三seed表 | CODEX | 条件均值 | 各seed独立验证选点，不是Gaussian抽样 |

条件均值用于比较平均效应恢复；抽样结果另用于评价生成分布，两者不能互相替代。
<!-- comparability:pbmc-contract:end -->

三seed结果均使用独立验证选择，不按测试挑选最佳seed；下表std是训练seed间标准差，不是患者误差条：


| model    | task    |   response_rmse_mean |   response_rmse_std |   response_gain_vs_IFNb_mean |   response_gain_vs_IFNb_std |   increment_gain_mean |   increment_gain_std |   interaction_gain_mean |   interaction_gain_std |
|:---------|:--------|---------------------:|--------------------:|-----------------------------:|----------------------------:|----------------------:|---------------------:|------------------------:|-----------------------:|
| CODEX    | LOCO    |               0.0734 |              0.0013 |                       0.0091 |                      0.0013 |                0.0059 |               0.0013 |                  0.0359 |                 0.0011 |
| CODEX    | singles |               0.1134 |              0.0051 |                      -0.0308 |                      0.0051 |               -0.032  |               0.0052 |                  0.0026 |                 0.0054 |
| CellFlow | LOCO    |               0.0922 |              0.0013 |                      -0.0096 |                      0.0013 |               -0.0225 |               0.0057 |                 -0.0021 |                 0.0069 |
| CellFlow | singles |               0.111  |              0.0051 |                      -0.0285 |                      0.0051 |               -0.0255 |               0.0031 |                 -0.0069 |                 0.0047 |



![多seed和留donor增量](figures/PBMC_seed_and_donor_increment.png)

左图每点一个训练seed，右图每点一个留出donor，菱形为均值；横轴大于0才优于忽略第二因子。CODEX在同donor LOCO的三seed增量收益均为正，但留donor三个实验均为负；CellFlow两类实验未稳定优于零增量。留donor有时总响应超过搬用IFN-β效应，不代表第二因子增量也通过。

<!-- comparability:donor-support:start -->
**留donor分析的支持范围与流程不同。** 同donor主分析每档为63个组合×实验条件组；留出H1/H2/H3时，满足四臂细胞数及训练基线支持要求的组分别为9、16、16。未纳入的组不能当作模型预测失败，也不能将这41组与原63组视为同一支持集。

每个留donor折的基因选择和PCA仅在另外两个donor上拟合，故与同donor实验不保证是同一组2000基因；CellFlow也改用type/day编码，避免未训练的donor one-hot。已有 `known_type_day` 编码对照，详见[PBMC后续报告](../pbmc_followup_20261022/report/PBMC组合增量与标签敏感性报告_zh.md)及[逐实验明细](../pbmc_followup_20261022/report/followup_seed_macro.csv)。

因此，当前结论限定为“本次留donor流程下，第二因子增量收益未稳定保留”，不能把全部前后差距因果归于donor泛化下降。跨设置比较应优先统一支持条件、检查编码对照，并在各自空间内比较相对基线增益；不能直接把不同基因/PCA空间的绝对误差当成严格配对比较。本报告未新增共同支持条件的跨设置重评测。
<!-- comparability:donor-support:end -->

![PBMC分层增量](figures/PBMC_context_increment.png)

此热图复用历史抽样口径，不与条件均值表混排。CODEX条件均值的事后分层诊断显示IL-6/IFNγ组合较好、TNFα组合较差，Monocyte尤为困难；属于定位证据，不据此重新选择主分析。类型、时间、donor的异质性不能靠一个总体分数概括。

![PCA对DE的影响](figures/PBMC_pca_de_calibration.png)

仅一侧PBS经过PCA编解码、再与原PBS比较，就会出现大量显著DE；所以本轮DE只作辅助，不据DE precision高低宣布生成模型更懂生物学。

### 6.2 Norman：新增PerturbNet并未超过加和


| model      | task                  |   n_pairs |   delta_rmse |   delta_cosine |   gain_vs_additive |   gain_vs_zero_interaction |
|:-----------|:----------------------|----------:|-------------:|---------------:|-------------------:|---------------------------:|
| PerturbNet | combination_holdout   |       117 |       0.1317 |         0.5221 |            -0.0098 |                    -0.0279 |
| PerturbNet | single_to_combination |       117 |       0.1307 |         0.4957 |            -0.0088 |                    -0.0272 |
| SAMS_VAE   | combination_holdout   |       117 |       0.1278 |         0.5067 |            -0.0059 |                    -0.02   |
| SAMS_VAE   | single_to_combination |       117 |       0.1275 |         0.5094 |            -0.0056 |                    -0.0217 |



主表117组合，加和RMSE=0.1219。SAMS-VAE约0.1275–0.1278、PerturbNet约0.1307–0.1317，两者平均都弱于加和；PerturbNet cosine在组合留出中略高，但不能抵消幅度误差和交互恢复不足。

新增模型与旧模型使用相同预测基因空间及重算评测器。PerturbNet对SAMS-VAE的配对RMSE改善均值为负，但组合bootstrap区间跨0，**不宣称两者已有稳健的统计胜负**。主表之外的131组合全覆盖结果另存，不能把14个低支持组合误说成没预测。

### 6.3 ComboSciPlex：新增scBalFlow的收益依赖任务


| model     | task                  |   n_pairs |   delta_rmse |   delta_cosine |   gain_vs_additive |   gain_vs_zero_interaction |
|:----------|:----------------------|----------:|-------------:|---------------:|-------------------:|---------------------------:|
| CODEX     | combination_holdout   |         7 |       0.1639 |         0.7855 |             0.0264 |                    -0.0246 |
| CODEX     | single_to_combination |         7 |       0.3493 |         0.3602 |            -0.1591 |                    -0.1912 |
| scBalFlow | combination_holdout   |         7 |       0.3169 |         0.3737 |            -0.1266 |                    -0.1304 |
| scBalFlow | single_to_combination |         7 |       0.237  |         0.5146 |            -0.0468 |                    -0.0607 |



加和RMSE=0.1903、不变化=0.3124。scBalFlow singles=0.2370，优于CODEX抽样0.3493，但仍弱于加和；LOCO=0.3169，甚至略差于不变化。CODEX LOCO=0.1639优于加和，但内在交互仍弱于零交互，不能称为机制协同恢复成功。

<!-- comparability:codex-mean:start -->
**补充：CODEX条件均值结果。** 上表及后续配对图仍保留历史抽样口径；为与PBMC的均值恢复分析对应，补充相同7组合上的已有条件均值RMSE：

| 任务                    |   组合数 |   抽样RMSE |   条件均值RMSE |
|:----------------------|------:|---------:|-----------:|
| combination_holdout   |     7 |   0.1639 |     0.1417 |
| single_to_combination |     7 |   0.3493 |     0.3376 |

条件均值下，CODEX单因子→组合RMSE为0.3376，仍弱于scBalFlow的0.2370和加和的0.1903；组合留出为0.1417，优于其抽样结果0.1639。主要胜负关系不变，但均值改善不能证明生成分布或交互恢复更好。此处没有把条件均值替换进抽样分布指标、历史配对区间或内在交互指标。

数值来源：[CODEX双口径明细](tables/ComboSciPlex_CODEX_mean_vs_sampled.csv)。
<!-- comparability:codex-mean:end -->

scBalFlow只有6个单药独立响应标签，dummy剂量、两阶段路由、不同验证组合和生成器拟合都可能影响表现；这些是待检验原因，不是已证明因果。已补导出[测试路由诊断](tables/scBalFlow_test_routing_diagnostic.csv)，不根据测试真值调整路由或阈值。

### 6.4 新旧模型配对差异与多层指标

配对改善=旧模型RMSE−新增模型RMSE，正值新增模型更好；先对组合内技术背景平均，再对组合等权。区间为2,000次组合bootstrap描述性95%区间，不能当作外部临床验证。


| dataset      | task                  | new_model   | comparator   |   n_pairs |   rmse_improvement_new |      lo |      hi |   winning_pairs |
|:-------------|:----------------------|:------------|:-------------|----------:|-----------------------:|--------:|--------:|----------------:|
| Norman       | combination_holdout   | PerturbNet  | SAMS_VAE     |       117 |                -0.0039 | -0.0094 |  0.0014 |              55 |
| Norman       | single_to_combination | PerturbNet  | SAMS_VAE     |       117 |                -0.0032 | -0.0072 |  0.0009 |              55 |
| ComboSciPlex | combination_holdout   | scBalFlow   | CODEX        |         7 |                -0.153  | -0.2269 | -0.0803 |               0 |
| ComboSciPlex | single_to_combination | scBalFlow   | CODEX        |         7 |                 0.1123 |  0.0594 |  0.1611 |               6 |



![新增模型的配对基线增益](figures/new_models_paired_gains.png)

灰点为单个组合（Norman117个、ComboSciPlex7个），菱形为组合宏平均，横线为描述性bootstrap区间。左列比较总响应对加和的改善，右列比较内在交互对零交互的改善；不把二者混成一个“协同分数”。

其他层级的主表如下。DE为辅助；预测DE数多、precision高或recall高，均不能单独推出机制恢复可靠。


| dataset      | model      | task                  |   signed_effect_recovery_at_100 |   signed_effect_recovery_at_500 |   energy_pca_biased |   sliced_wasserstein_pca |   real_deg |   pred_deg |   deg_precision |   deg_recall |   pred_negative_fraction |
|:-------------|:-----------|:----------------------|--------------------------------:|--------------------------------:|--------------------:|-------------------------:|-----------:|-----------:|----------------:|-------------:|-------------------------:|
| Norman       | PerturbNet | combination_holdout   |                          0.2965 |                          0.4121 |              2.0501 |                   0.3973 |    88.5495 |    87.6947 |          0.2853 |       0.1792 |                   0      |
| Norman       | PerturbNet | single_to_combination |                          0.2691 |                          0.3932 |              2.0555 |                   0.3995 |    88.5495 |    44.6175 |          0.3342 |       0.1069 |                   0      |
| Norman       | SAMS_VAE   | combination_holdout   |                          0.3143 |                          0.3467 |              2.0677 |                   0.3704 |    88.5495 |    16.666  |          0.6685 |       0.1552 |                   0      |
| Norman       | SAMS_VAE   | single_to_combination |                          0.3117 |                          0.3484 |              2.0178 |                   0.3719 |    88.5495 |    26.8922 |          0.5703 |       0.1909 |                   0      |
| ComboSciPlex | CODEX      | combination_holdout   |                          0.6014 |                          0.6469 |              2.7371 |                   0.5006 |   625.952  |   683.476  |          0.4827 |       0.5591 |                   0.2109 |
| ComboSciPlex | CODEX      | single_to_combination |                          0.29   |                          0.3623 |             12.3319 |                   0.9645 |   625.952  |  1159.67   |          0.3038 |       0.6171 |                   0.1643 |
| ComboSciPlex | scBalFlow  | combination_holdout   |                          0.26   |                          0.322  |              9.907  |                   0.9818 |   625.952  |   589.143  |          0.4028 |       0.3637 |                   0.2528 |
| ComboSciPlex | scBalFlow  | single_to_combination |                          0.3514 |                          0.4374 |              5.4188 |                   0.7639 |   625.952  |   555.762  |          0.4439 |       0.3302 |                   0.2095 |



<!-- comparability:de-support:start -->
**DE表的缺失值与有效覆盖须单独解释。** 无预测DEG时precision未定义；无真实DEG时recall未定义。当前评估器先对三次重复使用普通均值，因此任一次未定义会使该组相应指标为NaN；随后组合内、组合间汇总跳过NaN。这意味着上表各模型的precision并非来自完全相同的组，不能直接据其高低排名。

| 数据集          | 模型         | 任务                    |   主分析组数 |   precision有效组数 |   recall有效组数 |   三次均无预测DEG组数 |
|:-------------|:-----------|:----------------------|--------:|----------------:|-------------:|--------------:|
| Norman       | PerturbNet | combination_holdout   |     843 |             537 |          772 |            84 |
| Norman       | PerturbNet | single_to_combination |     843 |             414 |          772 |           115 |
| Norman       | SAMS_VAE   | combination_holdout   |     843 |             574 |          772 |           121 |
| Norman       | SAMS_VAE   | single_to_combination |     843 |             607 |          772 |            96 |
| ComboSciPlex | CODEX      | combination_holdout   |       7 |               7 |            7 |             0 |
| ComboSciPlex | CODEX      | single_to_combination |       7 |               7 |            7 |             0 |
| ComboSciPlex | scBalFlow  | combination_holdout   |       7 |               6 |            7 |             1 |
| ComboSciPlex | scBalFlow  | single_to_combination |       7 |               5 |            7 |             2 |

“三次均无预测DEG”来自三次平均pred_deg等于0；不等同于“至少一次无预测DEG”。现有汇总未保存逐重复计数，不能据此还原每组有效重复次数或至少一次为零的精确频率。原始NaN保留，不填零，也不改写历史DE结果。

下表仅在同数据集、同任务的两个模型precision均有效的相同组合×背景组上比较，再先组合内平均、后组合等权平均：

| 数据集          | 任务                    | 模型         |   共同有效组数 |   共同有效组合数 |   共同支持precision |
|:-------------|:----------------------|:-----------|---------:|----------:|----------------:|
| Norman       | combination_holdout   | PerturbNet |      409 |        83 |          0.2997 |
| Norman       | combination_holdout   | SAMS_VAE   |      409 |        83 |          0.6651 |
| Norman       | single_to_combination | PerturbNet |      332 |        72 |          0.3742 |
| Norman       | single_to_combination | SAMS_VAE   |      332 |        72 |          0.6099 |
| ComboSciPlex | combination_holdout   | CODEX      |        6 |         6 |          0.5318 |
| ComboSciPlex | combination_holdout   | scBalFlow  |        6 |         6 |          0.4028 |
| ComboSciPlex | single_to_combination | CODEX      |        5 |         5 |          0.3666 |
| ComboSciPlex | single_to_combination | scBalFlow  |        5 |         5 |          0.4439 |

这是**共同有效子集的条件性对照**，仍排除了无预测DEG等未定义情况，不能取代全覆盖表现，也不能据此消除PCA解码和方差差异的影响。完整覆盖计数及子集结果：[DE有效支持](tables/DE_valid_support.csv)、[共同有效组precision](tables/DE_precision_matched_support.csv)。
<!-- comparability:de-support:end -->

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


| model           |   pair_macro_rmse |    rmse |     mae | spearman   |   high_score_prevalence |   precision_top10pct |   enrichment_top10pct |
|:----------------|------------------:|--------:|--------:|:-----------|------------------------:|---------------------:|----------------------:|
| ExtraTrees_ID   |           18.0077 | 20.1471 | 13.0245 | 0.4494     |                  0.1008 |               0.3485 |                3.5805 |
| Ridge_ID        |           18.1669 | 20.2118 | 12.8628 | 0.5008     |                  0.1008 |               0.3841 |                3.8043 |
| train_cell_mean |           20.1282 | 22.4649 | 14.8112 | 0.1230     |                  0.1008 |               0.1393 |                1.3935 |
| train_mean      |           20.2793 | 22.689  | 14.8293 | 不适用/未定义    |                  0.1008 |               0.1008 |                1      |



![功能评分基线](figures/oneil_baselines.png)

黑点为5个外折，柱为折均值；折间训练集重叠，不视作5个独立实验。训练均值的Spearman未定义，不填成0；其所有样本并列，期望富集为1。

身份特征模型比常数基线有改善，说明**药物身份及细胞背景本身就带来强可预测性**；这不等于模型学到了新药分子机制。后续复杂模型须超过这些基线，才有增量价值。评分单位与表达RMSE不同，不跨任务比较数值大小。

详细产物：[合同](oneil/contract.json)、[冻结标签和fold](../../../docs/local_only_research_sources.md#source-fd067d468c8668b2)、[验证选点](oneil/validation_selection.csv)、[每个测试样本预测](../../../docs/local_only_research_sources.md#source-89e3f511a51baf76)、[分折指标](oneil/fold_metrics.csv)、[配对区间](oneil/paired_gain_ci.csv)。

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

<!-- comparability:revision-log:start -->
8. 2026-10-28补充可比性审查修订：标注DE有效支持与缺失处理，补充共同有效子集precision、PBMC预算/输出方式合同、留donor覆盖与编码边界，以及ComboSciPlex的CODEX条件均值。只读取现有CSV生成补充表，不重训、不重算DE、不修改历史预测或主表指标。修订前报告与生成脚本保存在 `audit/comparability_revision_20261028_before/`；修订逻辑为 `scripts/report_comparability.py`，生成脚本也调用同一逻辑。
<!-- comparability:revision-log:end -->

复核主脚本为 `scripts/audit_and_summarize.py`，功能基线为 `scripts/oneil_baselines.py`，本报告与图片由 `scripts/build_report.py` 生成。入口 `run_review.sh` 自动tee日志并严格检查退出码；默认不重新训练已完成的功能基线。输入与脚本哈希见 `audit/source_hashes.json` 和 `oneil/contract.json`。所有命令和结果日志在 `logs/`。

旧报告入口：[主结果与定义](../reports_curated_20261023/01_组合预测主结果与评测说明_zh.md)、[PBMC验证解释](../reports_curated_20261023/02_PBMC组合增量与泛化验证_zh.md)、[原冻结方案](../benchmark_plan_20261020/组合扰动预测测评方案_带教汇报简版_zh.md)。
