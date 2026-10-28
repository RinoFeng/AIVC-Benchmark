# 全类型联合 reference 与原规模 State 正式流程

本次明确为正式全覆盖训练方案，不是六类pilot。独立输出，不覆盖旧实验。

## 1. 实际范围

| 项目 | 范围 |
|---|---|
| Parse原始数据 | 9,697,974 cells、18 types、91 conditions |
| reference允许的Parse池 | 8个训练donor全部条件，6,182,854 cells |
| reference允许的SLE池 | C1-C3 Healthy 316,021 cells、55 donor；排除C4及出现在C4的同ID donor、含混ID |
| SLE编码 | 全部1,263,676 cells，包含Healthy/Managed/Flare/Treated |
| 可直接对应的SLE类型 | 保守规则覆盖990,014 cells；并非实验验证后的标签真实性保证 |
| 尚不确定的SLE类型 | 273,662 cells保留Unknown，Healthy可参加非监督reference目标，全部可编码，不强制State类型赋值 |
| 基因 | 全部17,517个无歧义共同基因；不沿用六类选出的6000基因 |
| reference | 新训练scVI→scANVI，latent128，hidden256，两层，NB；不复用旧六类checkpoint |
| State | 原主干8层、hidden768、12 heads、MLP各4层、set512、有效batch32、150k steps |

Parse训练donor：Donor2/5/7/8/9/10/11/12；Donor1验证；Donor3/4/6测试。
所有Parse类型进入新reference和State，不要求它们都能在SLE找到一一对应类型。

## 2. 明确的抽样/保留合同

- 表达矩阵准备、冻结编码和State训练没有每donor/type/condition细胞上限。
- reference允许池内部按domain/donor/type/cytokine固定seed预留约5%细胞做早停验证，其余训练；这是内部cell-level验证，不是独立donor验证。
- scANVI `n_samples_per_label=None`，不人为截断标签样本。使用自然细胞比例，不声称已平衡Parse/SLE域；Parse约占拟合池95%，必须检查SLE端质量。
- 原规模State逐epoch覆盖全部可用目标细胞，组内打乱；PBS同donor/type动态抽样。短组/末尾组补抽到512，重复细胞不是新增独立重复。
- State验证使用Donor1全部可用组，每组最多512cells/arm以控制验证成本；正式Parse测试使用全处理组均值和全部PBS输入。
- QC分类/UMAP明确抽样：每donor/type最多256；UMAP总上限100k，记录实际细胞行号。同一嵌入坐标用于两个panel。该抽样不限制reference/State训练。
- 可选SLE预测对可确定类型使用全部Healthy细胞，无256上限；Unknown单独报告、不强行预测。

## 3. 注释与身份保护

粗类与细类必须一致才能作为监督标签，例如B cell中的T4_naive不能被直接当作CD4 Naive。
CD8 cytotoxic→CD8 Memory、progenitor→HSPC只是候选映射，当前留Unknown，不自动纳入主预测。
C4冻结同时排除C1-C3出现的同ID donor；只合并形如1004_1004的明确重复ID，其他别名需临床crosswalk才能保证身份独立。
原来的gate未被覆盖；扩大reference不能保证消除跨域差异。

## 4. 执行顺序与作用

1. `audit.py`：只读元数据，输出类型crosswalk、全stratum计数、训练排除清单、基因列表、磁盘预算。
2. `prepare.py`：顺序读取两套raw CSR，只将reference允许池写入fit.h5ad；逐块可恢复，不生成所有query的大表达副本。
3. `reference.py`：全允许池新训练scVI/scANVI；保存验证最佳状态、逐epoch检查点、CSV训练曲线。
4. `encode.py`：冻结reference后编码全部Parse和SLE；包括全部query/疾病，但不更新参数。
5. `qc.py`：标签保留、逐类型域AUROC、覆盖检查、统一UMAP。`ENGINEERING_PASS`不等于生物/迁移gate通过。
6. `state_common.py`、`state_train.py`：把新18类latent接入原规模State，仅Parse训练donor优化，Donor1选模。
7. `predict_parse.py`：完整held-out donor测试，与同参考空间真实训练效应迁移和不变化比较。
8. `predict_sle.py`：单独显式启动探索性90因子排名；不允许根据疾病排名选模型。

`STAGE=all`自动执行1–7；SLE排名明确分开，以便先审阅reference及Parse结果。
新的共同基因/reference与旧Kang缓存不兼容，不能直接套用旧6000gene Kang latent；独立外部验证须用同一新reference重编码Kang，未完成前不得宣称临床迁移已验证。
当前QC没有完整因果/效应保留gate；原规模State的Parse heldout表现是后续必要检查之一。
C4在历史实验中已被查看，不得称全新独立盲测。SLE disease排名是观察性同向/反向相似性，不是病因或阻断效果。

## 5. 启动、恢复与监控

```bash
cd /data/zyfeng/State/Script/scanvi_state_alltypes
mkdir -p logs
GPU_ID=7 STAGE=all MICRO_BATCH=8 REF_BATCH=512 \
MAX_REFERENCE_RAM_GIB=200 REFERENCE_LOAD=auto \
nohup bash run.sh > logs/alltypes.$(date +%Y%m%d_%H%M%S).nohup.log 2>&1 &
```

重跑保持参数和ROOT不变；完成阶段跳过，准备/编码逐块恢复，reference每epoch恢复，State每5000步恢复。
不要重复启动：总入口持有文件锁。可以只运行STAGE=prepare/reference/encode/qc/state/parse_test。

```bash
ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008
tail -n 30 "$ROOT/STAGE_STATUS.log"
tail -n 60 "$(ls -t "$ROOT"/logs/pipeline.*.log | head -1)"
```

审阅后显式SLE探索性预测：
```bash
GPU_ID=7 STAGE=sle nohup bash run.sh > logs/sle_exploratory.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## 6. 资源与结果文件

- reference未压缩CSR保守上界81.7GiB，使用LZF后实际通常更小，但不保证压缩比。
- 全部latent合计5.23GiB，另留checkpoint、元数据和日志空间；建议总预留120GiB。
- 本次检查/data约356GiB可用；不删除任何原始数据。
- reference自动评估CSR加载峰值，安全估计<200GiB且小于MemAvailable的60%才加载RAM，否则backed。此为估计保护，不是OS硬限额。
- State默认GPU7、microbatch8×累积4=有效32；失败时需明确调整配置，新run不能与旧配置混用。
- 原规模运行很可能显著长于pilot；以正式首epoch/前100步日志估时，不套用pilot耗时。
- reference默认100epoch scVI＋30epoch scANVI（含早停），所有训练上限在training_contract.json中固定。

主要输出：audit/audit_report_zh.md、audit/annotation_crosswalk.csv、reference/scanvi/model、encoded/*latent.npy、qc/alltypes_reference_umap.png、state/training_history.csv、state/parse_test_summary.csv。

## 7. 工程检查（不是科学pilot）

checks/synthetic_backed_reference.log：合成800cells、128genes，用于验证backed CSR、18标签＋Unknown、scVI/scANVI训练和最佳checkpoint加载。它不参与正式训练，不产生科学结论。
正式任务完成状态以STAGE_STATUS.log及每阶段COMPLETE标记为准，不能因为工程检查通过就称任务已完成。

## 启动记录（2026-10-08）

正式总流程已于14:06:21在GPU7启动，STAGE=all。
14:08日志确认prepare正常推进，Parse已扫描超过100万行；该状态不等于reference已拟合完成。
GPU全形状合成工程检查通过：18 types、set512、microbatch8、累积4，有效batch32；前反向梯度均有限，峰值分配显存约2.79GiB。该合成检查不是泛化实验，也不能直接承诺完整训练耗时。
启动日志：logs/formal_alltypes.20261008_140621.nohup.log。
