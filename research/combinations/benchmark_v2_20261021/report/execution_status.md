# v2 Execution Status

Only EVAL_COMPLETE outputs enter comparisons. Old v1 CODEX results are superseded, not deleted.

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

## Interim Macro Results

LOCO may be partial: consult comparison_coverage.csv. No final significance claim from seed42.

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

## Paired Baseline Wins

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
