# C3 Flare 反方向 cytokine 候选：双向排名与读图说明

## 科学含义

预测效应为 Healthy 输入经模型预测的 cytokine−PBS；疾病差异为同类型 C3 Flare−Healthy。cosine>0 表示同方向，cosine<0 表示反方向，接近0表示方向关系弱。

**正向不能直接称“激活Flare”，负向不能直接称“抑制Flare”。** 当前输入是Healthy，不是Flare细胞；在Healthy上产生疾病反方向变化，不代表在Flare上可逆转疾病，也不证明阻断正向因子有效。结果属于探索性候选。

## 排名合同

- 在每个方法×细胞类型内，对90个因子的donor等权平均cosine排序。
- `rank_same_direction`：从大到小，1表示最同方向。
- `rank_opposite_direction`：从小到大，1表示最反方向；直接从cosine重算，非简单91减原rank，以正确处理并列。
- 反向候选还须满足 `cosine_negative=True`。若一列所有cosine均为正，即使排反向第1也不属于反方向。
- 表格保留native cosine、distance gain以及原有SE坐标敏感性字段；不同latent的cosine幅度不视为统一预测准确性。
- rank是每列内部的相对优先级，不能据此判断跨细胞类型绝对效应强弱。

## 1. 反向前20气泡图

![反向候选气泡](opposite_top20_bubble.png)

[PDF](opposite_top20_bubble.pdf)

横轴为14类细胞（英文名称顺序），纵轴为因子，五个面板为方法。**气泡大小表示反向排名，颜色表示实际cosine**：越大越靠前；蓝色负值、红色正值、白色接近0。大红点说明只是该列相对较低，并不是真正反方向。

前20按14类型×五方法的平均反向名次选取，不筛选疾病结果调模型；五分支等权是描述性展示，不是五个独立验证。不同方法的颜色绝对深浅不用于判定哪种模型更可靠。

## 2. 反向前20排名热图

![反向排名](opposite_top20_rank_heatmap.png)

[PDF](opposite_top20_rank_heatmap.pdf)

相同因子和顺序，颜色只表示反向名次。用于比较候选相对优先级，需结合上一图的正负号。

## 3. 完整90因子cosine热图

![90因子cosine](signed_cosine_all90.png)

[PDF](signed_cosine_all90.pdf)

全部因子同一行序、色标固定[-1,1]，不对各面板分别拉伸颜色。用于核查哪些类型和方法有真实负值、哪些只是接近0。若颜色浅，说明绝对方向相似度弱，而不是没有数据。

## 表格路径与字段

- [五方法完整数值与双向排名](all_methods_cosine_bidirectional_ranks.csv)：6300行，包含方法、细胞类型、因子、cosine、正反向名次、cosine是否为负。
- [cosine宽表](cosine_wide.csv)：每行celltype×cytokine，五方法分别一列。
- [反向排名宽表](rank_opposite_direction_wide.csv)。
- [同方向排名宽表](rank_same_direction_wide.csv)。
- [每种方法的跨类型等权汇总](celltype_equal_summary_by_method.csv)：不跨方法平均cosine；主排序按各类型等权平均反向名次。
- [各类型负cosine个数](negative_cosine_counts_by_type.csv)。

- [scANVI unadapted独立表](scANVI_unadapted_cosine_bidirectional_ranks.csv)。
- [scANVI mapping独立表](scANVI_mapping_cosine_bidirectional_ranks.csv)。
- [scANVI joint独立表](scANVI_joint_cosine_bidirectional_ranks.csv)。
- [SE unadapted独立表](SE_unadapted_cosine_bidirectional_ranks.csv)。
- [SE diagonal独立表](SE_diagonal_cosine_bidirectional_ranks.csv)。

## 可靠性限制

本轮只对已有结果重新排序，不重训或新增预测，不代表通过输入gate或真实SLE扰动验证。部分Healthy身份参与训练，低细胞数类型不稳定。反向排名不是显著性检验，cosine幅度、donor一致性、效应强度与真实扰动验证仍需一起考虑。原先distance gain是朝Flare方向的距离变化，不应被直接用作逆转效果指标。
