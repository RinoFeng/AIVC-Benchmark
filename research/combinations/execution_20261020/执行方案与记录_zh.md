# 多扰动组合预测：分阶段执行记录

> 2026-10-21 更新：PBMC 12项及报告已完成；Norman / ComboSciPlex 已改为GPU1 / GPU2独立并行，见[最新启动记录](训练启动与工具补充记录_20261021_zh.md)。下文保留2026-10-20的原始排程和当时进度。

日期：2026-10-20。对应前期《组合扰动预测测评方案_带教汇报简版》。本轮实际启动的是**三类数据的首轮可运行模型队列**，不是所有已收集模型同时开跑，也不包括SLE。

## 1. 执行顺序与当前范围

| 顺序 | 数据与模型 | 划分和正式任务数 | 处理方式 |
|---|---|---|---|
| 1 | PBMC：SAMS-VAE、CODEX、CellFlow | 每模型singles+3个LOCO，共12项 | 实际7项已完成；仅续跑CODEX剩余2项和CellFlow剩余3项，不改冻结合同、不覆盖旧结果 |
| 2 | Norman：SAMS-VAE | singles+未见基因对5折，共6项 | 全部131对整组划分，两个组分均在训练单基因中出现 |
| 3 | ComboSciPlex：修正CODEX | singles+7折LOCO，共8项 | 仅7个完整四臂组合，其他18组合不加入本轮训练/验证/测试 |

本轮总排程26项，其中PBMC的7项已完成并复用，剩余19项顺序执行。Norman的GEARS及CellFlow、药物的CellFlow/CPA/chemCPA等后续扩展尚未启动；需要完成相应输入/部署检查，不能把当前结果称为全部模型比较。功能协同、Wessels、sciPlex4仍按先前方案后置，原始资源保留。

## 2. 划分如何防止泄漏

### PBMC

严格复用`pbmc_main_v1_20261019/PROTOCOL_zh.md`：对照/单因子训练预测三个组合，以及训练另外两个组合预测留出的一个。沿用原数据、基因/PCA、模型预算、预测cap500和checkpoint，不更改以适应新实验。

原`PROGRESS.json`在其他模型结束前写入，已经过时。本轮重新依据每折TRAIN/PREDICT/EVAL_COMPLETE标记检查，启动时完成7/12，非旧表的5/12。CODEX TNF分支从约34,000步checkpoint恢复；CellFlow IL-6从约35,000步恢复。

### Norman

- 全量111,255个细胞，105种单基因、131种双基因、1对照。
- 仅对照和单基因中，在每技术批次×条件留出5%细胞作为验证，剩余66,078个细胞用于singles训练；验证3,492个，全部组合41,685个为测试。
- 131个无序基因对按seed42打乱分成5组。第i组整组测试、下一组整组验证，其余3组与训练对照/单因子共同训练。
- 同一双基因组合的全部细胞跨GEM group归入同一用途，不能把同一组合拆到train/test。
- 评估按GEM group分层后组合等权汇总；GEM是技术批次，不称为donor或独立患者。

### ComboSciPlex

- 原文件63,378个细胞，6种单药、25种组合；选取7个单药A/B均实测的组合。
- singles：11,815个训练对照/单药细胞，622个验证，11,447个组合测试细胞。
- 7折LOCO：每折一个药对整组测试、另一个药对整组验证，其余5对进入训练。
- 将control+A与A+control合并为单药A，AB/BA规范化为同一无序组合。
- 不使用文件原有随机细胞train/test作为组合泛化划分。其余18组记录在pair_coverage.csv，不填缺失单药。
- **剂量和暴露时间仍未充分确认。本轮可开展条件标签表达预测，不宣称严格药理协同、剂量外推或新细胞系泛化。**

每个数据集的具体组合去向、细胞行号、训练/验证/测试数目均在`shared/frozen_splits.json`与各折`indices.npz`，不是只在报告描述规则。

## 3. 预处理与模型预算

新数据集分别从原始counts开始，以完整原基因库归一化到total10,000后log1p。只在训练对照/单因子细胞上按方差选2000基因，拟合PCA100与MMD gamma；排除所有组合及验证细胞。不是复用Parse-PBMC的HVG表，也不是Seurat HVG算法。模型比较只能在同一数据集、相同gene space内进行。

| 模型 | 正式规模和预算 | 输入 |
|---|---|---|
| Norman SAMS-VAE | latent200、hidden400、basal/decoder2层、embedding4层、batch512、lr3e-4、5 particles、30,000步；因子数改为105 | counts，6折相同固定预算 |
| ComboSciPlex CODEX | hidden=[1024,512,256]、6因子、dropout0.2、batch1024、lr0.001、weight_decay1e-7、1,000完整shuffle passes | 共同2000基因log表达；沿用已验证singleton修正 |

模型宽度依据本地官方配置和已通过的工程实现；本轮没有以测试组合调参。**验证集已预留，但首轮采用固定最终预算，不做验证早停或最佳测试checkpoint筛选。** 可能过拟合，需如实解释；后续改变选择规则必须另立版本，不能覆盖当前结果。

对每个组合×context只输入该折训练control，最多128个细胞，逐组固定seed。分别生成A、B、AB。训练没有128细胞cap。此预测预算与旧PBMC的500不同，只允许各数据集内部比较，不将不同数据集的分布/DE数值混排。

## 4. 比较什么

- 效应恢复：delta cosine、RMSE、Spearman。
- 强基线：不变化、实测A-only、实测B-only、实测单因子加和；新任务基线仅使用训练行的control/A/B，不拿测试AB选择较好单因子。
- 基因恢复：signed effect recovery@100/500；等量重复DE的真实/预测数量、precision、recall/F1。
- 分布：相同冻结PCA下Energy、MMD、Sliced Wasserstein。
- 交互：AB−A−B+C的真实残差，对比模型自身单因子定义的残差以及零交互。
- 稳健性：每组合、每context结果与覆盖标记；四臂>=20作为主汇总，同时保留低覆盖和缺臂，不补0。

DE是3次重复等量Mann-Whitney/BH FDR0.05，不是原生cell-eval，不以生成细胞数充当生物重复。新任务预测cap128会限制DE功效。若没有超过强基线，也作为正式结果保留。

本轮尚未增加全部生成control校准、多seed复现以及论文中所有辅助模型；这些是后续步骤，不因训练完成而自动视为已验证。

## 5. 工程检查与资源管理

PBMC输入hash、整数counts、尺度、四折互斥预检查已通过。新数据集分别检查input hash、train/validation/test不交叉、每测试组分单因子可见、所有组合恰好在一个外层测试折、归一化复算一致。

新模型先做4步工程训练，并在一个context生成组合及完整指标；仅证明代码链可运行，工程目录不能作为性能结果。通过后正式训练从头开始，不使用工程权重。

GPU2串行，避免占用当前GPU3–7任务；不删除或改动SLE结果。启动时/data约23GiB可用，准备后约21GiB。阶段开始要求至少8GiB，新增预测文件前要求至少6GiB；不足时显式停止、保留checkpoint，不自动清理任何文件。只保存共享数据、滚动checkpoint和限量预测，避免整份大AnnData复制。

## 6. 文件与检查

入口：`scripts/run_all.sh`。当前已启动，不需要再执行第二份。

主日志：`logs/launch.log`；带时间戳日志：`logs/pipeline.*.log`。失败记录：`logs/failures.tsv`。

新数据结果：`Norman/runs/SAMS_VAE/`、`ComboSciPlex/runs/CODEX/`；每折TRAIN_COMPLETE、PREDICT_COMPLETE、EVAL_COMPLETE分别代表三个阶段，不能混为一谈。各数据集全部折完成后生成`report/report_zh.md`及配对表。PBMC继续保留原结果目录。

查看完成情况：

```bash
/data/zyfeng/CellFlow/combination_resources_20261012/envs/modern_combo/bin/python \
  /data/zyfeng/CellFlow/combination_resources_20261012/execution_20261020/scripts/status.py

tail -n 40 /data/zyfeng/CellFlow/combination_resources_20261012/execution_20261020/logs/launch.log
```

若中断，确认原任务结束并解决报错后，用下述命令续跑。文件锁会阻止重复队列；已完成的正式任务会跳过。

```bash
E=/data/zyfeng/CellFlow/combination_resources_20261012/execution_20261020
GPU=2 nohup bash "$E/scripts/run_all.sh" \
  > "$E/logs/resume.$(date +%Y%m%d_%H%M%S).log" 2>&1 &
```

## 7. 本轮实际执行检查点

截至2026-10-20 16:45左右：

- PBMC preflight通过；CODEX TNF分支已从34,000步恢复并推进到60,000步以上，loss有限；其余已完成7项不重复训练。
- Norman准备完成：105单基因、131完整组合；6个任务索引、共享表达和PCA已保存。preflight全部通过。
- ComboSciPlex准备完成：7个完整组合、8个任务索引；18个不完整组合另列。preflight全部通过。
- Norman SAMS-VAE：CPU工程4步训练、AHR+FEV/GEM1的128细胞预测及完整指标检查通过。
- ComboSciPlex CODEX：CPU工程4步训练、Alvespimycin+Panobinostat/A549的128细胞预测及完整指标检查通过。
- 工程结果只证明流程可执行，不能用4步模型的指标评价算法表现。GPU正式训练不会复用这些工程权重。
- 当前后台队列采用持续执行会话；每步log持续落盘。GPU2负责本队列，其他占用GPU未停止。
