# SLE三分支整合、State训练与90细胞因子预测报告

日期：2026-10-15；数据快照：本次三分支流水线05:43完成后的结果。

## 1. 摘要与结论

本轮比较三条路线：Parse-only encoder直接编码（Unadapted）、用SLE Healthy进行query adaptation（Mapping）、Parse与SLE Healthy联合reference（Joint）。三者均将支持类型的SLE Healthy以PBS条件纳入State训练；不是把旧State检查点直接应用到SLE。

**工程上三条路线均完成；科学上尚不能认定迁移预测可靠。** Joint的C4细胞类型识别明显更好，但来源差异仍需看高维QC；在各自latent内的Parse真实留出响应测试中，三条路线的State均未超过Parse真实效应搬用基线。SLE90因子排名反映与Flare观察性疾病方向的相似性，不是SLE真实扰动验证，也不等价于药效或可阻断靶点。

本报告集中嵌入统一UMAP、训练曲线、内部验证图、90因子热图、跨分支稳定性图及全部14类细胞的排名对照图。相邻`tables/`保存可追溯数值。

本轮关键数值：三分支逐类型来源AUROC中位数均为1.000，Joint虽改善局部混合和类型识别，仍未消除高维来源差异。跨方法90因子排名的逐类型Spearman中位数仅0.113–0.306；14类中12类没有三分支共同Top10。**目前未形成稳健的跨方法SLE靶点清单。**

## 2. 实验问题与数据范围

目标是检验：让模型接触SLE Healthy，并采用不同reference/query处理后，是否改善整合及预测；预测的细胞因子效应与C3 Flare疾病方向如何对应？

SLE来源为前期已下载审计的Science单细胞SLE数据（PMID35389781），本轮沿用项目的C1–C4、Healthy/Managed/Flare注释与类型映射；不重新合并跨cohort疾病signature。原始路径：`/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad`，计数来自`raw/X`。Parse来源为`/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad`。

| 项目 | 本轮设置 |
|---|---|
| 共同基因输入 | 17,517基因；不是旧2000HVG/六类型pilot |
| reference latent | 128维scVI/scANVI |
| Parse reference | 6,182,854细胞，训练donor的PBS和干预细胞；不是仅PBS reference |
| SLE reference/query | 316,021 Healthy细胞；C1–C3候选、排除C4 donor身份；不使用Managed/Flare拟合 |
| State Healthy辅助目标 | 255,074细胞；同cohort×donor×类型独立抽取Healthy集合，在PBS条件下重建其分布 |
| State规模 | 8层、768隐藏维、12头、约1.057亿参数；150k步；seed42；每集合最多512细胞 |
| State选择 | 仅按Parse Donor1验证结果选检查点；Donor3/4/6测试；不用Flare相似度选择模型 |
| 标准化 | 各分支仅使用Parse训练细胞估计均值和标准差 |
| 预测 | 所有支持类型的Healthy细胞，无每donor细胞数截断；ICC_control及不明确类型不进入预测 |

Healthy辅助目标约占训练目标细胞4%，它提供健康状态约束，**没有提供SLE受cytokine干预后的真值**。不能称为已经学会SLE特异扰动效应。

### 2.1 三条路线

| 路线 | reference与输入处理 | State训练 |
|---|---|---|
| Unadapted | Parse-only scVI→scANVI；SLE直接通过该encoder并使用Parse batch编码 | Parse扰动监督＋SLE Healthy PBS辅助 |
| Mapping | 同一Parse reference上做Healthy-only scArches；分类器冻结，部分共享encoder/decoder参数可更新；Parse与SLE都重新编码 | 相同训练目标，使用新latent |
| Joint | 复用已有Parse＋Healthy all-types联合reference | 重新训练含Healthy辅助的State |

Unadapted不是“原始表达完全不处理”，而是**没有SLE域适配的编码**。Joint复用历史reference，不是三条路线相同训练时长的严格消融；本次对照主要保证基因、latent维数、State框架、检查点选择和绘图细胞合同一致。

## 3. UMAP及定量整合QC

同一批100,000个细胞用于三分支展示。每个domain×cohort×donor×cell type先最多抽256个，再全局抽至10万；只展示Parse PBS与SLE Healthy。三分支分别拟合UMAP（seed42、30邻居、min_dist0.3），因此**只比较每个面板内的混合与类型结构，不比较不同面板坐标位置**。这只是展示抽样，不是reference训练仅用10万细胞。

![图1：相同细胞的三分支UMAP；上排来源，下排类型。](figures/three_branch_all_display.png)

*图1：相同细胞的三分支UMAP；上排来源，下排类型。*

![图2：上述同一UMAP中的Parse测试donor及C4 Healthy子集；不是独立UMAP transform验证。](figures/three_branch_heldout.png)

*图2：上述同一UMAP中的Parse测试donor及C4 Healthy子集；不是独立UMAP transform验证。*

### 3.1 如何判断整合

- 来源AUROC：每个类型内，用训练来源细胞拟合二分类器，再在Parse测试donor＋C4 Healthy上测试。接近0.5表示较难区分来源，接近1表示差异明显；不能单独作为成功标准。
- balanced cross-kNN：在同类型留出细胞中平衡两个来源，计算30近邻中异来源比例，理想随机混合约0.5；过度混合也可能破坏生物差异。
- C4类型识别：仅用Parse训练细胞拟合类型分类器，测试C4 Healthy；下表为各类型recall宏平均。反映跨域类型保留，不是扰动预测正确率。

| branch | domain_auc_median | balanced_cross_knn_median | C4_type_balanced_accuracy | n_types_auc |
|---|---|---|---|---|
| unadapted | 1.0000 | 0.0007 | 0.2939 | 14 |
| mapping | 1.0000 | 0.0004 | 0.2908 | 14 |
| joint | 1.0000 | 0.1049 | 0.7035 | 14 |

C4类型识别约为Unadapted **29.4%**、Mapping **29.1%**、Joint **70.4%**。此次Mapping没有改善这一指标。标签映射差异、稀有类型和缺乏支持会影响解释，应结合逐类型表而非只看整体值。Joint优于前两者的类型识别，不自动意味着cytokine响应也预测更好。

Mapping不是无操作：相同抽样细胞的latent位移中位数为Parse 1.547、SLE 2.912。位移本身只证明表示改变，不证明批次效应被合理消除。QC的ENGINEERING_PASS只是工程完成标记，scientific_gate_pass仍为false。C4以前已被查看，本轮不能包装为从未使用过的最终确认集。

## 4. State训练及Parse真实响应验证

| branch | completed_steps | selected_step | selected_validation_energy |
|---|---|---|---|
| unadapted | 150000 | 150000 | 1.0626 |
| mapping | 150000 | 135000 | 1.0275 |
| joint | 150000 | 35000 | 1.0018 |

![图3：训练和验证轨迹，虚线为各自选择的检查点。不同latent的loss数值不是统一性能刻度。](figures/training_three_branches.png)

*图3：训练和验证轨迹，虚线为各自选择的检查点。不同latent的loss数值不是统一性能刻度。*

State完成150k步并不意味着使用最后一步：Unadapted用150k、Mapping用135k、Joint用35k检查点。Joint后期验证不再改善，因此使用较早检查点。

### 4.1 计算口径

在每个分支的标准化latent中：

```text
真实响应 t = 测试donor干预均值 − 同donor同类型PBS均值
State响应 p = State(该donor PBS, cytokine)均值 − State(同一PBS, PBS)均值
搬用基线 p = Parse训练donor的[干预均值 − 同类型PBS均值]的donor等权平均
不变化基线 p = 0
cosine = (t·p) / (||t|| ||p||)
distance gain = 1 − ||t−p|| / ||t||
effect norm = ||p||
```

distance gain>0表示比不变化基线更接近目标；<0表示反而更远。零向量基线的cosine未定义，不应记作0来比较。cosine看方向，不惩罚幅度失真；distance gain同时反映方向和幅度。

聚合先在donor×类型内等权平均cytokine，再等权平均类型、最后平均donor；不按大细胞群细胞数加权。

| branch | method | cosine | distance_gain |
|---|---|---|---|
| unadapted | No_change | NA | 0.0000 |
| unadapted | Parse_train_transfer | 0.4740 | 0.1150 |
| unadapted | State_scANVI | 0.4338 | -0.0100 |
| mapping | No_change | NA | 0.0000 |
| mapping | Parse_train_transfer | 0.4842 | 0.1284 |
| mapping | State_scANVI | 0.4408 | -0.0675 |
| joint | No_change | NA | 0.0000 |
| joint | Parse_train_transfer | 0.4846 | 0.1227 |
| joint | State_scANVI | 0.4616 | 0.1068 |

![图4：只比较同分支内State与真实效应搬用基线。跨分支latent不同，不是common-space排行榜。](figures/parse_validation.png)

*图4：只比较同分支内State与真实效应搬用基线。跨分支latent不同，不是common-space排行榜。*

**关键结论：三条路线的State在cosine和distance gain上均未胜过同空间搬用基线。** Unadapted和Mapping的State平均distance gain为负，说明某些幅度/方向错误抵消了正向贡献；Joint为正，但仍不及搬用基线。因此“整合图好看”与“患者特异干预预测可靠”必须分开评价。本次是Parse域内留出验证，不包含新的Kang测试或真实SLE扰动测量。

## 5. SLE90因子排名的计算与覆盖

每个cohort、每种类型先按病人求均值，再对病人等权平均，疾病方向为该cohort Flare均值−Healthy均值。本报告主体选C3，因为其中支持Healthy与Flare的同cohort比较。对每个Healthy donor施加90因子，预测delta为预测干预−预测PBS，再计算与疾病方向的cosine、distance gain和effect norm。每类内平均Healthy donor得分，以cosine降序排名。

高正cosine = 模拟疾病方向的候选；负cosine = 相反方向的线索。**这不是证明高排名因子导致疾病，也不是证明反方向因子能够治疗疾病**。炎症共性、代偿反应、用药、病人异质性均可能影响疾病signature。先平均donor的cosine与先平均delta后算cosine不是同一计算，本轮采用前者。

| branch | contexts | healthy_cells | cohort_donor_pairs | cell_types |
|---|---|---|---|---|
| unadapted | 1787 | 394325 | 130 | 14 |
| mapping | 1787 | 394325 | 130 | 14 |
| joint | 1787 | 394325 | 130 | 14 |

C3逐类型疾病signature支持数：

| cell_type | n_healthy_donors | n_flare_donors |
|---|---|---|
| B Intermediate/Memory | 17 | 15 |
| B Naive | 17 | 15 |
| CD14 Mono | 18 | 19 |
| CD16 Mono | 18 | 19 |
| CD4 Memory | 17 | 15 |
| CD4 Naive | 17 | 15 |
| CD8 Naive | 17 | 15 |
| MAIT | 17 | 14 |
| NK | 17 | 15 |
| NK CD56bright | 17 | 13 |
| Plasmablast | 14 | 18 |
| Treg | 17 | 15 |
| cDC | 18 | 17 |
| pDC | 18 | 16 |

覆盖表的cohort_donor_pairs是cohort×donor组合数，不等于互不重复的独立病人数；同一身份跨cohort可能重复。本轮每分支预测394,325个Healthy细胞、1,787个cohort×donor×类型组合。

Healthy训练暴露分层：

| branch | exposure | n_cell_types | min_healthy_donors | max_healthy_donors |
|---|---|---|---|---|
| joint | all_healthy | 14 | 14 | 18 |
| joint | fit_seen | 14 | 11 | 15 |
| joint | heldout_identity | 14 | 3 | 3 |
| mapping | all_healthy | 14 | 14 | 18 |
| mapping | fit_seen | 14 | 11 | 15 |
| mapping | heldout_identity | 14 | 3 | 3 |
| unadapted | all_healthy | 14 | 14 | 18 |
| unadapted | fit_seen | 14 | 11 | 15 |
| unadapted | heldout_identity | 14 | 3 | 3 |

`all_healthy`为主显示，另保留`fit_seen`和`heldout_identity`。不能把纳入训练的Healthy当作完全独立泛化验证。置信区间仅对Healthy donor bootstrap 500次，Flare signature固定，**没有覆盖疾病端全部不确定性**；本次也没有针对SLE加入独立生信候选真值或药效终点。

### 5.1 90因子方向分布

三图均显示cosine，但属于各自标准化latent，不能据绝对颜色更红判定哪条路线生物学更准确。应结合各图内候选、跨方法排序一致性及前述真实响应验证。

![图5-unadapted：Unadapted的90因子×14细胞类型方向相似性。](figures/unadapted_90_cosine.png)

*图5-unadapted：Unadapted的90因子×14细胞类型方向相似性。*

![图5-mapping：Mapping的90因子×14细胞类型方向相似性。](figures/mapping_90_cosine.png)

*图5-mapping：Mapping的90因子×14细胞类型方向相似性。*

![图5-joint：Joint的90因子×14细胞类型方向相似性。](figures/joint_90_cosine.png)

*图5-joint：Joint的90因子×14细胞类型方向相似性。*

### 5.2 每类首位与稳定性

| cell_type | unadapted | mapping | joint |
|---|---|---|---|
| B Intermediate/Memory | LT-alpha2-beta1 | FLT3L | IFN-beta |
| B Naive | IL-2 | IL-9 | IFN-alpha1 |
| CD14 Mono | IL-35 | FLT3L | IL-20 |
| CD16 Mono | FGF-beta | IL-23 | IFN-alpha1 |
| CD4 Memory | 4-1BBL | IL-34 | IL-36-alpha |
| CD4 Naive | LT-alpha2-beta1 | IL-33 | IL-36-alpha |
| CD8 Naive | TL1A | FLT3L | IL-36-alpha |
| MAIT | IL-2 | IL-9 | IL-36-alpha |
| NK | FGF-beta | FGF-beta | EPO |
| NK CD56bright | IL-8 | FLT3L | CD40L |
| Plasmablast | TRAIL | ADSF | IL-36Ra |
| Treg | IL-16 | IL-32-beta | M-CSF |
| cDC | IL-8 | IL-23 | IFN-alpha1 |
| pDC | IL-35 | OX40L | IFN-omega |

![图6：跨方法90因子排序Spearman与Top10交集；稳定不等于正确。](figures/rank_stability.png)

*图6：跨方法90因子排序Spearman与Top10交集；稳定不等于正确。*
| comparison | median_rho | min_rho | max_rho | median_top10_overlap |
|---|---|---|---|---|
| mapping vs joint | 0.1132 | -0.2537 | 0.2801 | 1.0000 |
| unadapted vs joint | 0.2069 | -0.0758 | 0.4083 | 1.5000 |
| unadapted vs mapping | 0.3059 | -0.0796 | 0.5718 | 2.0000 |

三条路线均进入Top10的候选：

| cell_type | three_branch_top10_count | shared_cytokines |
|---|---|---|
| B Intermediate/Memory | 0 | 无 |
| B Naive | 0 | 无 |
| CD14 Mono | 0 | 无 |
| CD16 Mono | 2 | HGF; IL-5 |
| CD4 Memory | 0 | 无 |
| CD4 Naive | 0 | 无 |
| CD8 Naive | 0 | 无 |
| MAIT | 0 | 无 |
| NK | 0 | 无 |
| NK CD56bright | 0 | 无 |
| Plasmablast | 0 | 无 |
| Treg | 1 | M-CSF |
| cDC | 0 | 无 |
| pDC | 0 | 无 |

本轮实际结果：Unadapted–Mapping的Spearman中位数为0.306、Top10交集中位数2；Unadapted–Joint为0.207、1.5；Mapping–Joint为0.113、1。三分支共同Top10仅见于CD16 Mono（HGF、IL-5）和Treg（M-CSF），其余12类为空。**说明排名对latent与适配方法高度敏感，不能将一条路线的首位因子当作稳定结论。**

上表应作为后续核验清单，而不是按三方法投票就认定为靶点。三分支共享Parse训练信息和State结构，误差并非独立。若某类型Top10交集少，应报告“候选对处理方法敏感”，不能挑选最符合预期的一条路线。

## 6. 分细胞类型完整排名对照图

每图展示任一分支Top10的并集，颜色为在各自90因子中的名次（1最好）；不是cosine值。没有画出的因子不是没有预测，完整90因子见CSV。

### B Intermediate/Memory

![B Intermediate/Memory：三分支疾病方向名次对照。](figures/rank_B_Intermediate_Memory.png)

*B Intermediate/Memory：三分支疾病方向名次对照。*

### B Naive

![B Naive：三分支疾病方向名次对照。](figures/rank_B_Naive.png)

*B Naive：三分支疾病方向名次对照。*

### CD14 Mono

![CD14 Mono：三分支疾病方向名次对照。](figures/rank_CD14_Mono.png)

*CD14 Mono：三分支疾病方向名次对照。*

### CD16 Mono

![CD16 Mono：三分支疾病方向名次对照。](figures/rank_CD16_Mono.png)

*CD16 Mono：三分支疾病方向名次对照。*

### CD4 Memory

![CD4 Memory：三分支疾病方向名次对照。](figures/rank_CD4_Memory.png)

*CD4 Memory：三分支疾病方向名次对照。*

### CD4 Naive

![CD4 Naive：三分支疾病方向名次对照。](figures/rank_CD4_Naive.png)

*CD4 Naive：三分支疾病方向名次对照。*

### CD8 Naive

![CD8 Naive：三分支疾病方向名次对照。](figures/rank_CD8_Naive.png)

*CD8 Naive：三分支疾病方向名次对照。*

### MAIT

![MAIT：三分支疾病方向名次对照。](figures/rank_MAIT.png)

*MAIT：三分支疾病方向名次对照。*

### NK

![NK：三分支疾病方向名次对照。](figures/rank_NK.png)

*NK：三分支疾病方向名次对照。*

### NK CD56bright

![NK CD56bright：三分支疾病方向名次对照。](figures/rank_NK_CD56bright.png)

*NK CD56bright：三分支疾病方向名次对照。*

### Plasmablast

![Plasmablast：三分支疾病方向名次对照。](figures/rank_Plasmablast.png)

*Plasmablast：三分支疾病方向名次对照。*

### Treg

![Treg：三分支疾病方向名次对照。](figures/rank_Treg.png)

*Treg：三分支疾病方向名次对照。*

### cDC

![cDC：三分支疾病方向名次对照。](figures/rank_cDC.png)

*cDC：三分支疾病方向名次对照。*

### pDC

![pDC：三分支疾病方向名次对照。](figures/rank_pDC.png)

*pDC：三分支疾病方向名次对照。*

## 7. 能得到什么结论，不能得到什么结论

| 证据层次 | 可支持的结论 | 不能推出 |
|---|---|---|
| 工程完成 | 三分支训练、编码和90因子筛选可重复执行 | 科学gate已通过 |
| 整合与类型保留 | Joint在本次C4类型识别更好；Mapping未改善此项 | 已消除全部批次差异或保留全部干预机制 |
| Parse真实响应验证 | 三条State均未超过真实效应搬用基线 | State已提供额外患者个体化预测价值 |
| SLE90排名 | 可形成分类型、带方法敏感性的疾病方向候选 | 因果驱动、疗效、阻断方向或临床靶点被证实 |
| 方法一致性 | 可以优先审查跨分支稳定候选 | 多个相似模型共识就是独立实验验证 |

后续应先补共同表达/可解释基因signature层面的验证，避免只在encoder自己的空间比较；并使用独立公开真实扰动数据验证患者control输入是否带来超过不变化和搬用基线的增益。对于SLE候选，应联合病人级稳定性、细胞类型支持、独立生信证据核验。当前不建议继续仅以UMAP混合好坏筛选adapter或以Flare排名调参。

## 8. 文件及复现记录

- 原始结果根目录：`/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013`。
- 三分支协议：`experiment_contract.json`。
- UMAP细胞合同：`comparison/fixed_umap_cells.csv`；逐类型QC：`comparison/heldout_qc_by_type.csv`。
- 各分支训练：`<branch>/state/training_history.csv`；内部验证：`parse_test_metrics.csv`、`parse_test_summary.csv`。
- 各分支SLE：`<branch>/state/sle/prediction_contract.json`、`prediction_manifest.csv`、`donor_type_scores.csv`、`rankings.csv`。
- 三分支主排名：`flare_comparison/C3_Flare_celltype_rankings.csv`。
- 最终完成：2026-10-15 05:43:19，`PARALLEL_STATUS.log`标记ALL_BRANCHES_AND_RANKINGS_COMPLETE。
- 两次工程修复：未使用Unknown类别位置导致标签越界；小型loader样本导致18/19分类数误判。修复后复用正式reference权重，完成编码与训练，未将工程测试当作科学结果。
- 本报告生成脚本：`/data/zyfeng/State/Script/sle_three_branch_20261013/build_final_report.py`。

本报告没有重新预测或更改训练结果；新增的排名稳定性为事后描述性分析，未用其选择训练检查点。
