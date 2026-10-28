# PBMC 组合预测：CODEX 修正、CellFlow 校准与预算验证

日期：2026-10-21。版本：`benchmark_v2_20261021`。

## 1. 本次做什么、哪些已经完成

| 工作 | 当前状态 | 说明 |
|---|---|---|
| 旧 CODEX 结果留档 | 已完成 | 原始权重、预测、日志不删除、不覆盖；另存小文件副本、旧训练代码和校验清单 |
| CODEX 输入/目标修正 | 已完成并通过工程检查 | 同 context 的训练 control 输入，独立抽取 treated 目标，不再用 treated 自重建 |
| PBMC CODEX 四折重训 | 已启动 | singles + 3 个 LOCO，训练后自动预测和评估 |
| ComboSciPlex CODEX 八折重训 | 已启动 | 同一实现问题也影响该数据；singles + 7 个 LOCO |
| PCA/DE 独立校准 | 已完成 | 不依赖任何 CellFlow 预测，检查真实细胞 PCA 往返及 PBS 空白对照 |
| CellFlow 独立验证合同 | 已冻结 | 留出细胞，训练部分重新选基因/PCA；不使用测试组合挑 checkpoint |
| CellFlow 100k/500k 预算比较 | 已启动，尚无最终比较结论 | 原网络不增大；每折训练到 500k 后才评估 100k 与验证集选择的模型 |
| 加和/IFN-beta-only/交互残差并列报告 | 代码已完成 | 每折自动输出；不能以“胜过加和”替代组合机制证据 |

以上“已启动”不是“训练已完成”，工程检查的指标也不属于科学结果。实时汇总见 [execution_status.md](report/execution_status.md)，完整流水线日志为最终是否完成的依据。

## 2. 为什么旧 CODEX 必须撤出正式比较

旧本地训练接口实际执行 `model(treated, treatment) -> treated`，但推理时执行 `model(control, treatment)`。这使训练和推理输入语义不一致。上游 CODEX 的重建训练使用 control 输入、treated 目标；旧本地结果不能作为正确复现 CODEX 的证据。

新版流程：

```text
当前 fold 的训练 treated cells
-> 按 context 为每个目标独立抽取训练 control
-> CODEX(control, factor IDs) 输出 Gaussian mean / variance
-> Gaussian NLL 对照 treated 目标
-> 独立验证集选择 checkpoint
-> 最后推理测试组合
```

PBMC context 是 `donor × day × cell_type`，不是把不同细胞类型的 PBS 混在一起。ComboSciPlex 使用当前冻结的 A549 context。control 和 treated 不是真正配对的同一细胞，新脚本不声称有细胞级配对。

保留原网络结构与优化参数：2000 个输入基因、原 `[1024,512,256]` 构造参数、256 维潜表示、6 个因子分支、dropout 0.2、batch 1024、Adam 学习率 0.001、weight decay 1e-7。每个 epoch 遍历全部训练 treated 目标。最多 1000 epochs，每 25 epochs 独立验证；至少训练 100 epochs，连续 8 次验证未改善停止。

验证使用 Gaussian 条件均值；测试同时保存条件均值与 Gaussian 抽样输出。主分布评估使用抽样输出，并记录负值比例；条件均值 RMSE 单列。Gaussian 输出的 DE 也只是辅助诊断，不因修正输入而自动成为可靠的显著性恢复指标。

沿用之前隔离的 `SafeCODEX.forward`，修复上游 singleton 分支问题；没有修改上游仓库。无因子的 forward 不能被当成学会的 PBS 生成器。交互残差里的 control 为实际输入 control 均值。

留档目录：[audit/v1_archive](../../../docs/local_only_research_sources.md#source-8b0ef64b710217c1)。`manifest.json` 记录 322 项旧文件及位置；权重仍在原处，表格、合同、训练脚本有副本。旧 CODEX 结果标记为 superseded，不从历史中抹去。

## 3. 验证集先于训练冻结

### PBMC

从每个 `context × condition` 中确定性留出验证细胞：组内不少于 50 个时，留出 `min(128, max(20, round(20% × n)))`；不足 50 个不建立该组独立验证。各 fold 的测试组合仍全部留出。

- 单因子到组合：训练/验证都不含组合细胞，三个组合仅用于测试。
- LOCO：一个完整组合留作测试；其余已知条件可出现在训练和验证，但细胞互不重叠。
- CODEX 使用所有满足 control/target 各至少 20 个验证细胞的组。
- CellFlow 在训练前确定最多 36 个验证组，按 condition 轮转、context 哈希排序选择；每臂最多 128 个细胞。
- 验证分数是每个 condition 内 context RMSE 的均值，再对 condition 等权平均。control 在预测/真实 delta 中相同，因此等价于比较两者组均值的 RMSE。

| PBMC fold | 训练细胞 | 验证细胞 | 测试细胞 | CODEX 验证组 | CellFlow 验证组 |
|---|---:|---:|---:|---:|---:|
| singles | 61,575 | 11,129 | 30,552 | 122 | 36 |
| IFNb+IL-6 | 78,406 | 14,253 | 10,597 | 164 | 36 |
| IFNb+TNFa | 79,209 | 14,324 | 9,723 | 164 | 36 |
| IFNb+IFNg | 78,878 | 14,146 | 10,232 | 164 | 36 |

这是**同一已知 context 内的独立细胞验证**，不是独立 donor 验证，也不等于未见组合泛化验证。重复来自同一个 donor 的细胞不能被当作独立生物学重复。

仅用 v2 singles 的训练部分重新选 2000 个高变异 log-expression 基因、拟合 PCA100 和 MMD gamma；不使用验证/测试细胞。与 v1 有 1990 个基因相同。因此 **v1→v2 的差异不只来自模型修正或预算，还包含验证留出及 10 个特征变化**。训练预算的正式比较必须在 v2 内进行，不能直接拿 v1 100k 与 v2 500k 做因果比较。SAMS_VAE v1 未重训，暂不和 v2 拼成完全同口径的三模型排名。

### ComboSciPlex

沿用已有的冻结训练/验证/测试划分和特征空间，不修改测试组合。singles：训练 11,815、验证 622、测试 11,447。LOCO 共 7 折，详细计数见 `logs/prepare_ComboSciPlex.log`。验证集原先已留出，本次实际用于选择模型。

这里尚未完成剂量、时间及生物学重复的全面一致性核验，不能把表达预测增益直接称为药物协同预测成功。

## 4. PCA/DE 校准：已经得到的结果

不使用 CellFlow 输出，直接取真实数据：

1. **PBS 空白对照**：同 context 内把训练 PBS 无放回拆为互不重叠的两组。
2. **真实组合往返**：真实组合和同 context PBS，检查 PCA 编码/解码之前和之后的 DE。
3. 每组重复 3 次，每臂最多 500、至少 20 个细胞；固定随机种子。
4. DE 方法为逐基因 Mann–Whitney asymptotic + 每次比较内 BH FDR 0.05，不加 effect-size 阈值、不截断负值；**这是扩展诊断，不是 cell-eval 原生 DE 复算**。

“Raw”指已完成 full-library total10000 + log1p 的真实表达，不是原始 counts；“Decoded”指 `PCA.inverse_transform(PCA.transform(raw))`。

| 检查 | 两臂表示 | 平均 DE 数/2000 | 中位 DE 数 |
|---|---|---:|---:|
| PBS 对 PBS，63 次 | raw / raw | 0.016 | 0 |
| PBS 对 PBS，63 次 | decoded / raw | 1510.016 | 1642 |
| PBS 对 PBS，63 次 | decoded / decoded | 10.333 | 0 |
| 真实组合对 PBS，189 次 | raw / raw | 181.085 | 0 |
| 真实组合对 PBS，189 次 | decoded / raw | 1713.000 | 1773 |
| 真实组合对 PBS，189 次 | decoded / decoded | 1232.910 | 1349 |

表中是诊断比较的简单平均，不是生物学独立样本的置信区间，也不是最终模型宏平均。真实组合各组响应差异很大，因此均值和中位数差异明显。空白对照的检出基因比例不是生物学真实 FDR 的直接估计。

[PCA DE calibration](../../../docs/local_only_research_sources.md#source-2f1273937a391951)

图左侧最重要：**没有干预差别，只改变其中一臂的数据表示，就产生大量 DE**。图右侧说明把两臂都解码也不能恢复原表达空间的 DE 口径。

PCA100 在训练数据上的解释方差约 **23.02%**。这不是“只保留 23% 生物信号”的结论，但说明维度截断显著改变单细胞分布。PCA 解码会改变零值、方差和分布形状，约 2.4% 的真实组合重建值为负；它可能仍保留较好的均值，同时严重改变秩检验结果。

**本轮处理不是通过调 FDR 让 DE 数量看起来正常，也不是直接对负值截断后声称问题解决。** CellFlow 的 PCA 分布距离仍在统一 PCA 内比较；关键基因恢复主看 effect-size 排序、signed recovery、delta cosine/RMSE。解码后 DE precision/recall 保留为带警告的辅助列，不能用于判定生物学能力。若以后要主张基因级显著性恢复，需要独立验证能保留分布的解码策略，再重做校准。

文件：`audit/pca_de_calibration/per_group.csv`、`summary.csv`、`COMPLETE.json`、PNG/PDF。

环境兼容性也单独核对：PCA 拟合环境 scikit-learn 1.9.1、CellFlow 环境 1.5.1，加载时会发出版本警告。对固定抽取的 1000 行验证，CellFlow 环境重投影与保存坐标最大误差为 0，反变换与显式矩阵公式误差为 0；投影与先中心化矩阵公式差约 1.53e-5。因此本轮具体 PCA 运算通过数值检查，不意味着任意跨版本 pickle 都安全。检查脚本为 `scripts/check_pca_environment.py`，结果见 `audit/pca_cross_environment_check.json`，另存了可移植 PCA 数组。

## 5. CellFlow 预算比较，不盲目加大模型

保持原 PBMC 级网络：condition 1024×2、context 256×2、time 1024×3、hidden 2048×3、decoder 4096×3，condition embedding 256，原 dropout、OT 设置不变，batch 1024、Adam 5e-5、梯度累计 20。

- 训练到 500,000 个 sampler iterations，相当于约 25,000 个 optimizer updates。
- 固定保存 100,000 iteration 模型，约 5,000 optimizer updates。
- 每 50,000 iterations 验证一次；只按独立验证 delta RMSE 选择最优 checkpoint，平分时保留更早者。
- 500k 跑完、选择冻结后，才对测试组分别预测 100k 和 selected500k。
- `selected500k` 意为“最多 500k 搜索预算内选中”，不保证选中的是第 500k 步，也可能选择早于 100k 的 checkpoint。

目前因子/context 使用 one-hot；文献 PBMC 设置还涉及不同的条件表示。此次不是论文所有配置的精确复现，不能把结果全部归因于网络容量或数据量。先看训练预算/验证曲线，再决定是否需要专门的条件表示对照。

## 6. 每个结果必须同时回答三个问题

令 `delta_A = mean(A) - mean(PBS)`，B、AB 类似；全部单因子基线只使用训练细胞，不使用验证/测试 AB。

| 问题 | 同时报告的对照 | 判断方式 |
|---|---|---|
| 是否比简单相加更好？ | 加和 `delta_A + delta_B`、不变化、A-only、B-only | 同一 pair×context 的 RMSE、cosine、配对差值 |
| 是否只是预测了 IFN 主效应？ | PBMC 的 IFN-beta-only | 与 IFNb-only 比较；不适用于不含 IFNb 的药物组合 |
| 是否恢复了组合非加和部分？ | 真实交互 `delta_AB - delta_A - delta_B`；零交互基线 | 模型内在交互 `ABhat - Ahat - Bhat + source_PBS` 的 RMSE/cosine，及超过零交互的幅度 |

另报“模型 AB 相对真实单因子的 oracle 残差”，但它和模型内在交互不是同一问题。**仅优于加和，但不优于 IFN-beta-only 或零交互，不能解释为掌握了组合机制。**

预测 A/B/AB 使用同一批 control 行；内在交互公式里的 PBS 使用这些实际输入细胞，避免换成另一个 PBS 均值产生残差偏移。此处 PBS 不是模型生成的无干预状态，仍须在报告中保留这个限制。

主要指标：delta RMSE/cosine、signed effect recovery@100/@500、统一 PCA 下的 Energy/MMD/sliced Wasserstein、上述三组基线差值。DE 数量/precision/recall 为诊断列，不进入主要能力结论。

主分析四臂各至少 20 个细胞；低细胞/缺臂组保留在全表，明确标注。PBMC 宏平均按细胞类型→天→donor→组合等权聚合，不按细胞数加权。当前单 seed42，所有测试组合已有历史探索，不称为全新、未查看过的确认性实验；后续需要多 seed、donor 配对不确定性和更广泛组合。

## 7. 脚本、日志和续跑

根目录：

```text
/data/zyfeng/CellFlow/combination_resources_20261012/benchmark_v2_20261021
```

| 脚本 | 用途 |
|---|---|
| `scripts/prepare.py` | 冻结划分、验证集、特征/PCA/gamma及哈希 |
| `scripts/archive_v1.py` | 旧 CODEX 追溯档案，不删除旧文件 |
| `scripts/check_contracts.py` | 检查训练/验证/测试互斥、control 来源和预测序列化 |
| `scripts/train_codex.py` | 修正后的 CODEX 训练、选择、预测 |
| `scripts/train_cellflow.py` | 固定网络 100k/500k 预算比较 |
| `scripts/calibrate_pca_de.py` | 表示空间 DE 偏差和 PBS null 检查 |
| `scripts/evaluate.py` | 同口径基线、交互残差、分布与辅助 DE |
| `scripts/summarize.py` | 只汇总完成评估的结果；标注 LOCO 未完成覆盖 |

已启动，无需重复提交。以下只在任务中断后使用，必须确认对应 GPU 空闲；同一分支有锁防止重复运行：

```bash
cd /data/zyfeng/CellFlow/combination_resources_20261012/benchmark_v2_20261021
mkdir -p logs
CUDA_VISIBLE_DEVICES=1 MPLCONFIGDIR=/tmp/aivc-v2-mpl \
  nohup bash run_codex.sh PBMC > logs/resume_CODEX_PBMC.$(date +%Y%m%d_%H%M%S).log 2>&1 &
CUDA_VISIBLE_DEVICES=2 MPLCONFIGDIR=/tmp/aivc-v2-mpl \
  nohup bash run_codex.sh ComboSciPlex > logs/resume_CODEX_ComboSciPlex.$(date +%Y%m%d_%H%M%S).log 2>&1 &
CUDA_VISIBLE_DEVICES=0 MPLCONFIGDIR=/tmp/aivc-v2-mpl \
  nohup bash run_cellflow.sh > logs/resume_CellFlow_PBMC.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

总日志：

```text
logs/CODEX_PBMC.pipeline.log
logs/CODEX_ComboSciPlex.pipeline.log
logs/CellFlow_PBMC.pipeline.log
```

训练细节分别在 `logs/CODEX_PBMC_singles.train.log`、`logs/CODEX_ComboSciPlex_singles.train.log`、`logs/CellFlow_PBMC_singles.train.log`，之后各 fold 有同名独立日志。CellFlow 每 1000 steps 记录训练进度，每 50k 记录验证。

刷新状态，不查看进程：

```bash
/data/zyfeng/CellFlow/combination_resources_20261012/envs/modern_combo/bin/python \
  scripts/summarize.py 2>&1 | tee logs/review_status.$(date +%Y%m%d_%H%M%S).log
```

模型完成后自动生成 `report/all_groups.csv`、`macro.csv`、`pair_macro.csv`、`wins.csv`、`comparison_coverage.csv` 及 PNG/PDF；CellFlow 两个预算均完成后生成 `cellflow_paired_budget_comparison.csv`。只有 `EVAL_COMPLETE.json` 存在的输出才进入汇总，未跑完的 LOCO 必须结合 coverage 表阅读。

## 8. 执行检查记录

- 15:18 首次准备任务因缺少 `hashlib` 导入停止，已修复；15:25 PBMC 四折全部写出 `READY.json`。旧报错保留在准备日志开头，不代表当前任务失败。
- 15:24 ComboSciPlex 数据合同准备完成。
- 15:28–15:29 PBMC CODEX、ComboSciPlex CODEX、CellFlow 原规模网络工程检查通过；PCA/DE 校准完成。
- 15:32 三条正式流水线启动，GPU0/1/2 分别用于 CellFlow、PBMC CODEX、ComboSciPlex CODEX。
- 数据互斥和预测序列化检查覆盖全部 12 个 CODEX folds；评估器使用 no-change stub 做了 PBMC/ComboSciPlex 回归检查，这些文件隔离在 `audit/engineering_evaluator`，不进入正式汇总。
- 原始数据与 canonical metadata 使用原先的 batch 名称映射和去空格规则核对，细胞条码顺序、条件、细胞类型、基因列、5 个原始 QC 字段均一致。检查记录 `audit/raw_metadata_identity.json`。
- 15:43 CellFlow 完成 50k 的首次正式独立验证并继续训练；PBMC CODEX singles 在 epoch675 早停，选中 epoch475，随后开始测试预测/评估。

后续进展以自动汇总和日志为准，上述是实施阶段的时间快照，不是承诺的最终完成状态。

### 首个 PBMC 修正结果（15:44 快照）

CODEX singles 四臂主分析已完成，v2 内部同口径宏平均：

| 指标/对照 | RMSE，低好 |
|---|---:|
| CODEX 组合效应 | 0.12121 |
| 真实单因子加和 | 0.12724 |
| IFN-beta-only | 0.08252 |
| CODEX 内在交互残差 | 0.15105 |
| 零交互残差 | 0.12724 |

修正后的 CODEX 在这档任务中略优于加和，但仍不如 IFN-beta-only，也未优于零交互。它恰好说明不能把超过加和直接解释为恢复了组合机制。这里只是本次 seed42 的初步结果；不能将与旧版的差异全部归因为代码修正，原因见第 3 节。

## 9. 本阶段能够确认的结论

1. 旧 CODEX 本地实现有明确的训练/推理输入不一致，必须重训；它不能用于否定 CODEX 方法本身。
2. CellFlow 解码输出的 DE 评估存在强烈的表示空间混杂，已被与模型无关的 PBS 空白对照证实。
3. 更长训练是否改善组合泛化尚待结果；训练 loss 降低或验证分数改善并不自动意味着测试组合机制被恢复。
4. 本次设计把“修正实现”“验证选择”“预算变化”“基线强度”“交互恢复”分开记录，避免用单一胜负解释模型生物学能力。
