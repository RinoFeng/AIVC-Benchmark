# v2 修正后结果汇总（自动更新）

只汇总已生成 EVAL_COMPLETE 的结果。请先查看完成覆盖，不把部分 LOCO 当成全部结果。

## 完成情况

| dataset      | model    | fold      | budget       | status    |
|:-------------|:---------|:----------|:-------------|:----------|
| PBMC         | CODEX    | singles   | selected     | evaluated |
| PBMC         | CODEX    | IFNb+IL-6 | selected     | evaluated |
| PBMC         | CODEX    | IFNb+TNFa | selected     | evaluated |
| PBMC         | CODEX    | IFNb+IFNg | selected     | evaluated |
| PBMC         | CellFlow | singles   | budget100k   | evaluated |
| PBMC         | CellFlow | singles   | selected500k | evaluated |
| PBMC         | CellFlow | IFNb+IL-6 | budget100k   | evaluated |
| PBMC         | CellFlow | IFNb+IL-6 | selected500k | evaluated |
| PBMC         | CellFlow | IFNb+TNFa | budget100k   | evaluated |
| PBMC         | CellFlow | IFNb+TNFa | selected500k | evaluated |
| PBMC         | CellFlow | IFNb+IFNg | budget100k   | evaluated |
| PBMC         | CellFlow | IFNb+IFNg | selected500k | evaluated |
| ComboSciPlex | CODEX    | singles   | selected     | evaluated |
| ComboSciPlex | CODEX    | loco_1    | selected     | evaluated |
| ComboSciPlex | CODEX    | loco_2    | selected     | evaluated |
| ComboSciPlex | CODEX    | loco_3    | selected     | evaluated |
| ComboSciPlex | CODEX    | loco_4    | selected     | evaluated |
| ComboSciPlex | CODEX    | loco_5    | selected     | evaluated |
| ComboSciPlex | CODEX    | loco_6    | selected     | evaluated |
| ComboSciPlex | CODEX    | loco_7    | selected     | evaluated |

## 比较规则

- PBMC 采用训练细胞重新选出的 2000 基因/PCA，不能与旧版结果直接归因比较；旧版 CODEX 实现有输入错误，已留档。
- 四臂各至少 20 个细胞为主分析；其余保留在 all_groups.csv。宏平均按类型、时间、donor、组合逐层等权。
- 必须同时比较加和、IFN-beta-only（仅适用 PBMC）、零交互；单独超过加和不说明掌握组合机制。
- CellFlow 的 DE precision/recall 仅为诊断，不用于本轮主要生物学排名。
- selected500k 是最多 500k 预算内按验证集选出的 checkpoint，不一定是最后一步。
- 这些是 seed42 的探索性后续实验，不是全新独立确认性试验。

## 已完成结果

| dataset      | model    | task    | budget       |   completed_pairs |   expected_pairs |
|:-------------|:---------|:--------|:-------------|------------------:|-----------------:|
| ComboSciPlex | CODEX    | LOCO    | selected     |                 7 |                7 |
| ComboSciPlex | CODEX    | singles | selected     |                 7 |                7 |
| PBMC         | CODEX    | LOCO    | selected     |                 3 |                3 |
| PBMC         | CODEX    | singles | selected     |                 3 |                3 |
| PBMC         | CellFlow | LOCO    | budget100k   |                 3 |                3 |
| PBMC         | CellFlow | LOCO    | selected500k |                 3 |                3 |
| PBMC         | CellFlow | singles | budget100k   |                 3 |                3 |
| PBMC         | CellFlow | singles | selected500k |                 3 |                3 |

RMSE 越低越好；gain 为“基线误差减模型误差”，正值才表示模型优于对应基线。

| dataset      | model    | task    | budget       |   delta_rmse |   delta_cosine |   additive_rmse |   IFNb_only_rmse |   A_only_rmse |   B_only_rmse |   identity_rmse |   gain_vs_additive |   gain_vs_IFNb_only |   interaction_model_intrinsic_rmse |   zero_interaction_rmse |   gain_vs_zero_interaction |
|:-------------|:---------|:--------|:-------------|-------------:|---------------:|----------------:|-----------------:|--------------:|--------------:|----------------:|-------------------:|--------------------:|-----------------------------------:|------------------------:|---------------------------:|
| ComboSciPlex | CODEX    | LOCO    | selected     |    0.163901  |       0.785524 |        0.190264 |      nan         |     0.233694  |      0.224686 |        0.312421 |         0.0263628  |        nan          |                           0.214814 |                0.190264 |               -0.0245504   |
| ComboSciPlex | CODEX    | singles | selected     |    0.349333  |       0.360206 |        0.190264 |      nan         |     0.233694  |      0.224686 |        0.312421 |        -0.159069   |        nan          |                           0.381432 |                0.190264 |               -0.191168    |
| PBMC         | CODEX    | LOCO    | selected     |    0.0929913 |       0.888131 |        0.127242 |        0.0825179 |     0.0825179 |      0.184109 |        0.202647 |         0.0342509  |         -0.0104735  |                           0.130444 |                0.127242 |               -0.00320132  |
| PBMC         | CODEX    | singles | selected     |    0.121207  |       0.805212 |        0.127242 |        0.0825179 |     0.0825179 |      0.184109 |        0.202647 |         0.00603549 |         -0.0386889  |                           0.151045 |                0.127242 |               -0.0238032   |
| PBMC         | CellFlow | LOCO    | budget100k   |    0.0950186 |       0.902354 |        0.127242 |        0.0825179 |     0.0825179 |      0.184109 |        0.202647 |         0.0322236  |         -0.0125008  |                           0.126303 |                0.127242 |                0.000939595 |
| PBMC         | CellFlow | LOCO    | selected500k |    0.0871857 |       0.918526 |        0.127242 |        0.0825179 |     0.0825179 |      0.184109 |        0.202647 |         0.0400566  |         -0.00466783 |                           0.126538 |                0.127242 |                0.000704417 |
| PBMC         | CellFlow | singles | budget100k   |    0.105125  |       0.873436 |        0.127242 |        0.0825179 |     0.0825179 |      0.184109 |        0.202647 |         0.022117   |         -0.0226074  |                           0.131345 |                0.127242 |               -0.00410268  |
| PBMC         | CellFlow | singles | selected500k |    0.0997539 |       0.894915 |        0.127242 |        0.0825179 |     0.0825179 |      0.184109 |        0.202647 |         0.0274884  |         -0.017236   |                           0.14277  |                0.127242 |               -0.0155275   |

## 逐条件胜过基线的数量

| dataset      | model    | task    | budget       |   n_groups |   gain_vs_additive_wins |   gain_vs_additive_eligible |   gain_vs_IFNb_only_wins |   gain_vs_IFNb_only_eligible |   gain_vs_zero_interaction_wins |   gain_vs_zero_interaction_eligible |
|:-------------|:---------|:--------|:-------------|-----------:|------------------------:|----------------------------:|-------------------------:|-----------------------------:|--------------------------------:|------------------------------------:|
| ComboSciPlex | CODEX    | LOCO    | selected     |          7 |                       4 |                           7 |                        0 |                            0 |                               3 |                                   7 |
| ComboSciPlex | CODEX    | singles | selected     |          7 |                       0 |                           7 |                        0 |                            0 |                               0 |                                   7 |
| PBMC         | CODEX    | LOCO    | selected     |         63 |                      55 |                          63 |                       10 |                           63 |                              21 |                                  63 |
| PBMC         | CODEX    | singles | selected     |         63 |                      33 |                          63 |                        4 |                           63 |                               9 |                                  63 |
| PBMC         | CellFlow | LOCO    | budget100k   |         63 |                      47 |                          63 |                       20 |                           63 |                              33 |                                  63 |
| PBMC         | CellFlow | LOCO    | selected500k |         63 |                      50 |                          63 |                       22 |                           63 |                              34 |                                  63 |
| PBMC         | CellFlow | singles | budget100k   |         63 |                      43 |                          63 |                        9 |                           63 |                              24 |                                  63 |
| PBMC         | CellFlow | singles | selected500k |         63 |                      43 |                          63 |                       17 |                           63 |                              22 |                                  63 |

[ComboSciPlex baseline comparison](../../../../docs/local_only_research_sources.md#source-db8cebd09899bab1)

[PBMC baseline comparison](../../../../docs/local_only_research_sources.md#source-cedd62643a3c1d6a)

CellFlow 相同条件的逐项预算比较见 `cellflow_paired_budget_comparison.csv`。正 gain 表示验证选出的延长预算模型误差更低。

## PCA/DE 校准

独立 PBS 的 raw/raw 检出 DE 平均约 0.016 个，而 decoded/raw 约 1510 个；真实组合两臂都解码也明显改变 DE 数量。

[PCA DE calibration](../../../../docs/local_only_research_sources.md#source-c3e3ebf061f11c14)

完整配置、校准结果和限制见 [执行记录](../../../../docs/local_only_research_sources.md#source-c6b5a636239132c2)。