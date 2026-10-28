# 三分支与 SE Diagonal 的 UMAP 补充比较

## 目的与方法
保留原报告的 scANVI 未适配、mapping 和 joint reference；新增原始 SE 未适配与 Diagonal 两张配对图。Diagonal 使用本次重训的 14 类扩展版本，不是历史六类参数直接套用。

五个面板展示完全相同的 18,680 个细胞，限 14 个支持类型，每种类型两个来源等量、各最多 750 个，seed=42。这是绘图抽样，不是 adapter 拟合规模；完整细胞清单见 fixed_display_cells.csv。并未保证每位 donor 等权展示，不可据图推断 donor 泛化。

原三个面板复用既有 100,000 细胞拟合的 UMAP 坐标后取子集；两个 SE 面板在相同展示子集上分别重新拟合，n_neighbors=30、min_dist=0.3、Euclidean、seed=42。由于背景拟合细胞和 latent 不同，五面板不能视为严格方法排行榜；SE 前后配对是本次主要对照。不同面板的轴位置和簇间距离不可直接比较。

## 五视图总览
![五视图](five_views.png)

## SE Diagonal 配对对照
![SE 前后](SE_before_after.png)

## Diagonal 具体含义
冻结 SE 编码器，只处理前 2048 个生物学维度，最后 10 个数据集维度保留且不用于本图。对每种类型：

`z_new = z + 0.25 * [(mu_Parse - mu_SLE) + (z - mu_SLE) * (s - 1)]`

`s = clip(sd_Parse / sd_SLE, 0.5, 2)`。

均值和方差使用 donor 等权矩估计；Parse 仅训练 donor PBS，SLE 仅 C2 合格 Healthy donor；不使用 Flare，排除 C4 donor 身份。参数固定，不因图是否混合而再调参。

## 如何解读与风险
优先比较 SE 前后同类细胞的来源分离，同时检查不同类型是否被混在一起。来源靠近仅说明几何位置改变，不证明保留 cytokine 响应。UMAP 为非线性降维，视觉分离不能单独否定迁移，视觉混合也不能证明有效。

这不是 State 预测后 UMAP。两条 State 重训仍需通过 Parse 留出真实扰动评价及 SLE 排名稳定性分析；本图不能替代上述结果。既有 scANVI 高维 domain AUROC 仍较高的结论不因二维图改变而被推翻。

## 本次图片观察
SE 未适配与 Diagonal 后均存在明显来源分离，未见同类细胞广泛跨来源混合。不能将两个面板中簇位置的旋转、移动解释为定量距离改善。该结果不支持“Diagonal 已消除跨域差异”的说法；是否改善扰动预测仍由正在进行的 State 配对实验判断。
