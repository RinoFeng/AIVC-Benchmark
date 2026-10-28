# SLE 三分支统一 UMAP、Healthy 辅助训练与 Flare 排名

日期：2026-10-13。正式全类型实验，不是六类型pilot。新目录独立，旧模型、报告和结果不覆盖。

## 1. 本轮问题与纠正

旧 `scanvi_state_alltypes/state_train.py` 只用Parse训练donor更新State；Healthy只进入reference。因此本轮必须重新训练三个State，不把旧权重的预测冒充Healthy辅助训练。

未适配指“没有跨域适配”，不是跳过counts/基因检查，也不是原始counts的UMAP。第一列为Parse-only encoder编码SLE，第二列为其Healthy query适配后编码，第三列为全类型joint reference编码。

## 2. 冻结范围

- 同一17,517共同基因，128维latent；Parse18类，SLE不确定类型保留Unknown。
- Parse reference池6,182,854 cells；SLE reference/query池316,021个C1-C3 Healthy cells，原合同全局排除C4同ID身份和含混身份。
- State Healthy辅助目标255,074 cells（已确认类型）；不训练Unknown，不将Managed/Flare当作PBS。
- State原规模8层、hidden768、set512、有效batch32、150k步。三分支相同随机种子与自然目标细胞epoch权重。
- Healthy辅助训练：同cohort、donor、类型内独立抽取两个Healthy细胞集合，PBS条件下计算相同energy distribution loss。不是cytokine响应监督；小组补抽不能算独立重复。
- Scaler仅Parse训练细胞拟合；checkpoint只按Parse Donor1选取。C3 Flare及其相似度均不能选模型。
- 部分C3 Healthy参与训练，主排名是control可见的探索性任务；另列fit-seen/heldout-identity，不称全部C3是独立外部验证。

## 3. 三分支

| 分支 | reference | State |
|---|---|---|
| unadapted | 新Parse-only scVI100/scANVI30epochs；SLE按Parse batch直接编码 | Parse＋合格Healthy PBS，重新训练 |
| mapping | 从上述reference出发；Healthy-only scArches15epochs、lr1e-4；允许encoder expression首层更新，冻结classifier及BN | 同一适配后encoder重新编码Parse和SLE，再重训State |
| joint | 复用已有同基因、全类型联合reference | 不复用旧State，重新加入Healthy PBS训练 |

mapping并非严格只有新batch参数的经典scArches，而是显式允许共享encoder部分更新的分支。必须同时看Parse变化，不能把旧Parse latent与新SLE latent拼接。joint复用已完成reference，故本轮不是相同墙钟预算的reference算法消融；是三种实际处理流程比较。

## 4. UMAP与QC

重新生成一份固定细胞行号：Parse PBS＋SLE Healthy，按domain/cohort/donor/type最多256，固定seed后总上限100,000，覆盖全部可用donor与类型。该上限仅用于可视化，不限制reference或State训练。

3列×2行：来源着色／细胞类型着色，三分支完全相同细胞。同参数UMAP分别拟合，不能跨图比较轴坐标。另画同坐标的留出细胞子集，不把它冒充冻结UMAP transform验证。

定量QC在128维完成：逐类型domain AUROC（Parse训练与Healthy拟合池训练分类器；Parse测试与C4测试）、C4类型识别、等source数量的类型内跨域近邻。低支持记NA。mapping no-op与非有限值为工程停止条件；生物指标不好仍可明确作为探索性预测，但绝不标记为科学gate通过。

## 5. Flare排名

主比较C3内donor等权的Flare−Healthy；90因子预测为pred(cytokine)−pred(PBS)。每种细胞类型单独输出cosine、distance gain、effect norm、排名、Healthy donor数、Flare donor数及Healthy拟合暴露。

当前脚本输出**各分支自身标准化latent中的探索性排名**。三分支可以比较名次稳定性，不能直接比较cosine绝对值判定准确率。尚未实现统一表达空间解码/基因级富集基线；不可称已经完成与传统生信方法的公平准确率比较。区间当前只重采样Healthy donor，Flare signature固定，不代表完整病例不确定性。

## 6. 分阶段执行

```bash
cd /data/zyfeng/State/Script/sle_three_branch_20261013
# 第一阶段：新Parse reference + query mapping；其次全量编码和统一QC。
GPU_ID=7 STAGE=reference_qc nohup bash run.sh \
  > /data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013/logs/reference_qc.nohup.log 2>&1 &

# QC后：三模型串行训练、Parse验证、Healthy90预测、Flare分类型排名。
GPU_ID=7 STAGE=state nohup bash run.sh \
  > /data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013/logs/state_three_branches.nohup.log 2>&1 &
```

入口加锁，失败立即退出；source元数据/基因列表链接到旧不可变审计，表达文件不重复生成。每个阶段有时间和退出码，reference逐epochcheckpoint，State每5000步checkpoint。`STAGE=reference/encode/qc`可单独执行。不要在正式运行时重复启动相同root。

## 7. 资源与进度边界

只读复用49GiB fit.h5ad；未适配reference先在内存物理剔除SLE再注册，防止意外训练暴露。CSR载入/分离保守估计约189GiB，超过200GiB或MemAvailable60%拒绝运行；不是OS硬内存上限。新增两份全量latent约10.5GiB、三份State拼接latent约14.3GiB，加checkpoint/UMAP预计还需数十GiB；不足80GiB停止大阶段。joint的已有latent仅链接。

这是长任务，reference未完成前不会产生新的统一UMAP。工程合成测试不是正式结果；下游代码完成语法与接口检查不等于真实全流程已跑通。最终状态以 `STAGE_STATUS.log` 和分阶段产物为准。

## 9. 2026-10-13 独立并行调度更新

串行State入口已改为并行调度；不使用DDP，不改变有效batch、每分支步数和模型结构。

| GPU默认值 | 工作 | 启动条件 |
|---|---|---|
| 7 | Parse reference→mapping→编码→统一QC | 没有已持锁的reference流水线时启动 |
| 0 | joint State→Parse评估→SLE90 | 已有joint reference/编码完成标记及hash、全部latent有限性检查通过即可启动 |
| 1 | unadapted State→Parse评估→SLE90 | 新三分支QC完成 |
| 2 | mapping State→Parse评估→SLE90 | 新三分支QC完成 |

joint不等待新UMAP，但使用已完成reference的既有QC，并补做输入校验；写state/INPUT_READY.json，不伪造新的QC通过。新两分支如果QC/编码失败，不继续训练。两个待启动worker不加载GPU模型，不代表现在已有三张GPU同时优化。

```bash
cd /data/zyfeng/State/Script/sle_three_branch_20261013
# 可在持久终端/tmux中运行；已启动时不要重复执行。
GPU_JOINT=0 GPU_UNADAPTED=1 GPU_MAPPING=2 GPU_REFERENCE=7 \
bash run_state_parallel.sh
```

也可沿用STAGE=state bash run.sh，它现在转到上述调度器。每分支state.lock互斥，调度器state_parallel.lock互斥，reference仍使用pipeline.lock。不要对同一branch另开旧版state_train.py绕过锁。

所有分支完成后自动调用rank_flare.py。一个分支失败，另外分支继续，最后调度器返回非零并保留已完成产物。reference失败会显式写parallel_reference.failed；待启动worker停止等待，不把缺失结果视作完成。

监控：主目录PARALLEL_STATUS.log；每个branch的STATE_STATUS.log与logs/state_worker.*.log；reference主目录STAGE_STATUS.log。不通过ps判断计算是否成功。

注意：先前11:11入口日志只有START initialize，11:22锁检查已释放，不能算仍在训练。新调度于11:25:05启动，使用前台长运行执行会话而非仅留下nohup子进程。
