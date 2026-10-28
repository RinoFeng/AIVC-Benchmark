# C3 Flare：五分支 cytokine 排名整合报告

## 范围与结论

合并此前三个 scANVI 分支与当前两个原始 SE 分支，未重新训练或预测。五分支 donor×celltype×cytokine 身份集合完全一致，均为 239 个 Healthy donor×celltype 组合、14 类细胞、90 因子，每分支 1,260 条类型级排名，总计 6,300 条。

共同问题是预测 delta 是否与 C3 Flare−Healthy 群体差异同方向；这不是临床药效排名，也不是疾病细胞真实 cytokine 扰动验证。Healthy 包含拟合见过的身份，不能称全部患者独立验证。

## 主要发现

1. SE 未适配与 SE Diagonal 的排名最一致：14 类细胞的 Spearman 中位数 0.830，Top10 重叠中位数 6/10。
2. scANVI joint 与两个 SE 分支的相关性中位数约 0.37–0.38，Top10 重叠中位数 3/10，属于部分一致而非稳定复现。
3. scANVI mapping 与两个 SE 分支相关性中位数约 −0.11 至 −0.04，Top10 重叠中位数为 0；这不能单独证明哪种方法正确，但说明候选对表示空间和处理策略敏感。
4. 14 类细胞均没有五分支共同 Top10 因子。不是没有生物信号，而是目前无法给出严格跨五分支一致的 Top10 候选。不能事后排除不一致分支并声称获得独立稳健验证。
5. 这些比较来自同一批 Healthy donor/type 输入，但疾病 signature 的 latent 表示随分支变化，因此排名差异同时包含表示空间及预测模型的影响。

## Cytokine × 细胞类型 × 方法综合图

五个面板分别代表五个分支，横轴为14类细胞，纵轴为因子，颜色为各细胞类型内90因子排名（1最好）。所有面板行列顺序完全一致。

### 前20因子气泡矩阵

先对14类细胞、五个分支的排名等权平均，选取平均名次最靠前的20个因子，再按平均名次从小到大排列。气泡越大表示排名越靠前，大小是排名的非线性视觉编码，不是效应量或显著性；颜色同样表示排名。

![前20气泡矩阵](bubble_top20.png)

[气泡矩阵高清PDF](bubble_top20.pdf)

总体Top20可能漏掉仅在个别细胞类型靠前的因子，请结合下图及分类型Top10并集查看。

### 完整90因子热图

采用相同平均名次顺序，保留所有因子；建议打开PDF放大查看。

![完整90因子热图](heatmap_all90.png)

[完整热图高清PDF](heatmap_all90.pdf)

## 比较合同

- 每个类型中先对 Healthy donor 等权汇总 cosine，再按降序排列 90 因子，1 为最同方向；沿用原分支 rank（并列采用 min）。
- scANVI 三个 latent 与 SE latent 不同，不跨分支平均 cosine、distance gain 或 effect norm；所有横向图片仅比较排名。
- SE Diagonal 的主表沿用其适配空间排名；另保留 rank_original_SE 作为回到原始 SE 坐标的敏感性表，不能静默混替主结果。
- 总览是每分支对 14 个类型等权平均排名，并非把所有细胞混合计算。跨五分支平均排名只是描述性共识，五分支高度相关，不是五次独立证据。
- Flare 不参与 adapter/reference 拟合或 State checkpoint 选择。参考空间训练、损失和维度不一致，不能把分支差异全部归因于 adapter。
- 稀少类型/少细胞 donor 的排名不确定性更高；本次未重算五分支统一 bootstrap，原 scANVI 的置信区间仅对 Healthy donor 重采样，不能直接比较五分支显著性。

## 跨类型概览

![平均排名](overall_mean_rank.png)

## 分支一致性

![一致性](stability.png)

| branch_a | branch_b | spearman | top10_overlap |
| --- | --- | --- | --- |
| SE unadapted | SE diagonal | 0.83 | 6.0 |
| scANVI joint | SE diagonal | 0.384 | 3.0 |
| scANVI joint | SE unadapted | 0.374 | 3.0 |
| scANVI mapping | SE diagonal | -0.037 | 0.0 |
| scANVI mapping | SE unadapted | -0.105 | 0.0 |
| scANVI mapping | scANVI joint | 0.113 | 1.0 |
| scANVI unadapted | SE diagonal | 0.328 | 2.5 |
| scANVI unadapted | SE unadapted | 0.236 | 2.0 |
| scANVI unadapted | scANVI joint | 0.207 | 1.5 |
| scANVI unadapted | scANVI mapping | 0.306 | 2.0 |

## 每类型 Top3 与五分支共同 Top10

| cell_type | scANVI unadapted | scANVI mapping | scANVI joint | SE unadapted | SE diagonal | all5_top10 |
| --- | --- | --- | --- | --- | --- | --- |
| B Intermediate/Memory | LT-alpha2-beta1, IL-2, IFN-alpha1 | FLT3L, IL-33, Leptin | IFN-beta, IL-2, IFN-alpha1 | IFN-omega, GM-CSF, IL-7 | IFN-omega, GM-CSF, IL-7 | None |
| B Naive | IL-2, LT-alpha2-beta1, IL-15 | IL-9, IL-6, IFN-alpha1 | IFN-alpha1, IL-36-alpha, IFN-gamma | IFN-omega, IFN-beta, IL-7 | GM-CSF, IFN-omega, IL-7 | None |
| CD14 Mono | IL-35, OX40L, SCF | FLT3L, LIF, FasL | IL-20, IL-5, Decorin | IL-12, IFN-omega, IL-1-alpha | IL-35, IFN-omega, IFN-lambda1 | None |
| CD16 Mono | FGF-beta, IL-35, IL-5 | IL-23, FGF-beta, HGF | IFN-alpha1, IL-20, C5a | IL-1-alpha, IL-12, IL-7 | IL-35, IFN-omega, IFN-lambda1 | None |
| CD4 Memory | 4-1BBL, LT-alpha2-beta1, IL-2 | IL-34, IL-33, IL-17E | IL-36-alpha, C5a, M-CSF | IFN-omega, GM-CSF, IL-12 | GM-CSF, IFN-omega, IL-7 | None |
| CD4 Naive | LT-alpha2-beta1, IL-2, IL-15 | IL-33, IL-4, IFN-omega | IL-36-alpha, IFN-beta, IGF-1 | IFN-omega, IL-7, IFN-beta | GM-CSF, IFN-omega, IL-7 | None |
| CD8 Naive | TL1A, Noggin, IFN-alpha1 | FLT3L, 4-1BBL, GDNF | IL-36-alpha, IFN-beta, IFN-omega | IL-7, IL-12, GM-CSF | GM-CSF, IL-7, IL-15 | None |
| MAIT | IL-2, IL-15, IFN-alpha1 | IL-9, IL-33, BAFF | IL-36-alpha, IL-1-alpha, VEGF | IL-12, GM-CSF, IL-1-alpha | GM-CSF, IL-7, IL-35 | None |
| NK | FGF-beta, HGF, IL-8 | FGF-beta, FLT3L, FasL | EPO, IFN-alpha1, CD40L | IL-7, IL-12, GM-CSF | IL-7, GM-CSF, IFN-omega | None |
| NK CD56bright | IL-8, LT-alpha2-beta1, IL-21 | FLT3L, TPO, IL-9 | CD40L, IL-15, IL-1-alpha | IFN-omega, IL-12, IL-7 | IFN-omega, IL-7, GM-CSF | None |
| Plasmablast | TRAIL, SCF, IL-23 | ADSF, OX40L, TRAIL | IL-36Ra, TWEAK, OX40L | GM-CSF, IL-12, IL-7 | TL1A, IL-7, GM-CSF | None |
| Treg | IL-16, IL-8, IL-2 | IL-32-beta, Decorin, VEGF | M-CSF, IGF-1, IL-21 | IL-12, IL-7, GM-CSF | GM-CSF, IL-7, IL-35 | None |
| cDC | IL-8, 4-1BBL, IL-35 | IL-23, OX40L, Decorin | IFN-alpha1, IL-20, IL-23 | IFN-omega, GM-CSF, IL-1-alpha | IFN-omega, IL-35, IFN-alpha1 | None |
| pDC | IL-35, HGF, IL-8 | OX40L, TPO, IL-13 | IFN-omega, IL-15, IFN-beta | IFN-lambda1, IFN-omega, IL-1-alpha | IFN-lambda1, IFN-omega, IL-7 | None |

## 分类型排名图

图中保留任一分支 Top10 的并集，数字为各分支实际排名；完整 90 因子图与表格亦保留。

### B Intermediate/Memory

![B Intermediate/Memory](top10_B_Intermediate_Memory.png)

[完整90因子图](all90_B_Intermediate_Memory.png)

### B Naive

![B Naive](top10_B_Naive.png)

[完整90因子图](all90_B_Naive.png)

### CD14 Mono

![CD14 Mono](top10_CD14_Mono.png)

[完整90因子图](all90_CD14_Mono.png)

### CD16 Mono

![CD16 Mono](top10_CD16_Mono.png)

[完整90因子图](all90_CD16_Mono.png)

### CD4 Memory

![CD4 Memory](top10_CD4_Memory.png)

[完整90因子图](all90_CD4_Memory.png)

### CD4 Naive

![CD4 Naive](top10_CD4_Naive.png)

[完整90因子图](all90_CD4_Naive.png)

### CD8 Naive

![CD8 Naive](top10_CD8_Naive.png)

[完整90因子图](all90_CD8_Naive.png)

### MAIT

![MAIT](top10_MAIT.png)

[完整90因子图](all90_MAIT.png)

### NK

![NK](top10_NK.png)

[完整90因子图](all90_NK.png)

### NK CD56bright

![NK CD56bright](top10_NK_CD56bright.png)

[完整90因子图](all90_NK_CD56bright.png)

### Plasmablast

![Plasmablast](top10_Plasmablast.png)

[完整90因子图](all90_Plasmablast.png)

### Treg

![Treg](top10_Treg.png)

[完整90因子图](all90_Treg.png)

### cDC

![cDC](top10_cDC.png)

[完整90因子图](all90_cDC.png)

### pDC

![pDC](top10_pDC.png)

[完整90因子图](all90_pDC.png)

## 风险与下一步

排名稳定不等于预测正确。当前 SE 两分支 Parse 留出测试仍未超过真实效应搬用基线，且多数 SLE 因子的 distance gain 为负；方向相似可能伴随强度过大。不同分支一致靠前的因子仅作为待验证候选，应同时检查 donor 稳定性、效应大小、低支持类型和真实扰动证据。反方向因子也不能直接称有效治疗因子。

## 文件索引

- five_branch_native_scores_and_ranks.csv：原始分支分数和排名（含各自坐标定义）。
- five_branch_ranks_wide.csv：14×90 行、五分支列的完整排名矩阵。
- descriptive_consensus_by_celltype.csv：平均名次、最差名次与 Top10 支持分支数。
- SE_original_coordinate_sensitivity.csv：SE 原始坐标敏感性结果。
- pairwise_stability_by_celltype.csv：逐类型排名相关性及 Top10 重叠。


## Flare 反方向候选补充

新增cosine升序排名（需同时为负才属于反方向）。[读图说明、图片和表格](opposite_direction/opposite_direction_readme_zh.md)。这不是已证实的疾病抑制效应。
