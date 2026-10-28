# 新增模型组合预测执行记录

日期：2026-10-23。执行顺序：PerturbNet–Norman → scBalFlow–ComboSciPlex → MAP。

启动快照：14:11:37正式启动，GPU0/1/2分别执行Norman singles/pair_fold_1/pair_fold_2，后续三折由各worker接续。14:12已观察到三个任务进入表达VAE训练，loss有限且日志持续更新。scBalFlow仅完成工程检查，正式训练排在Norman全部结束之后。MAP尚未具备完整运行条件。

本目录是独立实验版本。PBMC不迁入这三个模型，继续使用已有CellFlow和CODEX；不覆盖历史权重、预测或评测。

## 1. 冻结任务

| 模型/数据 | 任务 | 数据规模与边界 |
|---|---|---|
| PerturbNet–Norman | 单因子→组合；五折组合留出，共6次训练 | 111,255细胞，105个单因子，131个双因子组合；GEM是技术背景，不是患者 |
| scBalFlow–ComboSciPlex | 单药→组合；7个组合逐个留出，共8次训练 | 原始63,378细胞；主实验只纳入具有完整对照/A/B/AB的6种单药和7个组合，其余18个组合不混入主训练 |
| MAP | 最后接入ComboSciPlex | 暂受官方组合入口模块缺失阻塞，不能视为已部署完成 |

两数据集继续使用原冻结的2000基因、训练单因子/对照拟合的100维PCA、MMD带宽和划分。每个测试组合在所有技术背景下都不进入训练/验证，A+B与B+A视为同一组合。

`scripts/audit_frozen_inputs.py`验证全部准备文件的SHA-256、样本不相交和测试组合排除；`audit/frozen_split_counts.csv`保存每折数目。

## 2. PerturbNet处理合同

使用[官方PerturbNet](https://github.com/welch-lab/PerturbNet)的GenotypeVAE、scVI VAE和条件流网络模块，通过独立训练器接入冻结划分，不是作者原划分的逐字复现。

- 表达VAE：2000基因输入，hidden=128，latent=10，1层，ZINB，batch=128，lr=0.001，700 epochs；KL按400 epochs预热。
- 条件流：20 flows，hidden=1024，depth=2，cell/condition latent=10，batch=128，lr=4.5e-6，Adam betas=(0.5,0.9)、AMSGrad，50 epochs。
- 表达VAE和条件流均从头拟合。分别按验证集完整负ELBO、固定随机数的验证NLL选checkpoint，不按测试结果选择。
- 仅复用作者GO注释GenotypeVAE。使用示例文件的注释特征，不使用其响应表达；程序逐组合验证其特征是两个单因子GO特征的OR并集。C3orf72/C19orf26只做大小写一致化。
- 不使用作者Norman cell-VAE/cINN预训练响应权重，以免已有测试响应进入模型。
- 预测是条件分布生成，不应描述成读取control完整表达后做状态转移。control提供测序文库大小；采样ZINB后按该control的全库大小进行total10000/log1p转换。
- 不使用test处理细胞的表达或文库大小生成预测。A/B/AB使用相同control行和随机种子，降低交互残差的采样噪声。
- 每折独立训练表达VAE；不能复用其他折含本折测试组合的表达VAE。

环境为`acquisition_20261022/deployment_20261023/envs/perturbnet_gpu310`：新环境覆盖GPU torch/torchvision，复用只读legacy依赖路径，不修改已有CPU部署环境。版本兼容性与作者环境不完全一致，需以工程检查为准。

## 3. scBalFlow处理合同

使用[官方scBalFlow](https://github.com/hanwenlv-cmd/scBalFlow)的ResidualMLP、GAILossMD、FM与Denoiser；数据接口独立改造，防止原流程读取全数据R2标签或发生单药/组合特征维度变化。

- PubChem按药物名获取CID、SMILES、InChIKey并用RDKit校验；PaDEL生成881位指纹，按位编号排序。原始响应和结构哈希保存于`audit/drug_features/`。
- 固定两个输入槽，单药A为(A,A)，组合为按药物名排序的(A,B)，均为1762维；不根据测试数据是否含组合来改变维度。
- 当前文件无可靠剂量/时间元数据。剂量输入固定为虚拟常数1，仅用于满足接口，**不是药物真实剂量**，不能声称剂量泛化。
- 阶段1：训练对照均值与训练处理均值的R2作为响应强弱目标；hidden=[1024,512,256]，batch=4，lr=2e-5，噪声lr=5e-4，GMM最多5成分，200 epochs。
- 同一condition的细胞共享该组R2标签，不能把细胞数当独立响应标签数；有效独立标签仅是训练condition数，尤其单药档只有6个单药条件。
- 阶段1用独立验证处理细胞的R2作宏平均MSE选checkpoint；标签按作者回归逻辑限制到[0,1]，原始R2另外保留。
- 阶段2：只拟合训练中R2<0.9的强响应；FM dim=256、4层、6头，200 epochs，batch=16，实际lr=5e-4×16/256，5 epochs warmup；BF16计算、FP32优化器、EMA=0.9999。
- 每5 epochs按独立验证均值RMSE选EMA权重，Heun 50步。测试时由阶段1预测R2决定生成响应或返回control，不读取测试R2进行路由。
- 保持2000基因共同评测空间，而非作者1000基因预处理。负预测值不静默截断，评测中记录比例。

## 4. 评测与比较

主指标为delta RMSE/cosine、相对加和基线增益、交互残差相对零交互增益。同时保留A-only、B-only和不变化基线，不能只比较较弱的一条。

保留signed effect recovery@100/@500、固定PCA中的Energy/MMD/Sliced Wasserstein。DE为3次等细胞数MWU+BH 0.05的辅助诊断，不是native cell-eval，也不能单独用DE precision决定生物学能力。

每个source control样本数上限128，和现有Norman/ComboSciPlex运行合同一致。主汇总使用四臂均至少20个细胞的条件，另保留全部条件；先对每个组合内技术背景平均，再对组合宏平均。bootstrap以组合为单位，不是细胞，也不是患者置信区间。

新模型训练预算、先验和验证选择规则与旧SAMS-VAE/CODEX不完全相同，应并列记录，不宣称等算力或原论文复现。单训练seed结果先作为初步比较。

模型对照：Norman与既有SAMS-VAE、ComboSciPlex与既有修正版CODEX比较。只读复用历史预测，以本版统一评测器重算到`comparators/`，尤其统一交互残差中的source-control定义；不覆盖历史指标。完成后生成`model_comparison.csv`和`paired_new_minus_existing.csv`。

## 5. 执行与日志

```bash
cd /data/zyfeng/CellFlow/combination_resources_20261012/new_models_benchmark_20261023
# 已启动时不要重复提交；脚本另有flock互斥保护。
GPUS="0 1 2" nohup bash run_ordered.sh > logs/ordered.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

正式队列要求两个模型的真实数据小规模工程检查通过。`engineering/`与`engineering_bf16/`中的两epoch结果**不是正式训练结果**。

同一数据集内独立折并行，但数据集之间严格按顺序。单GPU续跑可使用`GPU=0`并不设置`GPUS`；任何重启前应由日志和锁确认原队列已结束。已启动总日志为`logs/ordered.20261023_1412.log`。

- 总日志：`logs/ordered.*.log`；末次退出位置：`logs/last_exit.txt`。
- 分折日志：`logs/PerturbNet.<fold>.*.log`、`logs/scBalFlow.<fold>.*.log`。
- 权重/预测/评测：`runs/<model>/<fold>/`；`contract.json`记录配置与代码/数据哈希。
- `TRAIN_COMPLETE.json`仅表示训练结束；`PREDICT_COMPLETE.json`表示预测结束；`EVAL_COMPLETE.json`才表示该折评测完成。
- 每个模型全部折完成才写`reports/<dataset>/summary.csv`和`SUMMARY_COMPLETE.json`。
- 若中断，重新执行同一队列按last checkpoint续跑；配置或代码哈希变化会拒绝静默复用。已有完整预测会跳过，不重复评测。
- 不因日志静默判定全部完成，不把待运行任务标记为完成。

## 6. MAP阻塞记录

2026-10-23核对[官方MAP](https://github.com/MAGIC-AI4Med/MAP)主分支及公开开发分支，组合入口引用的以下文件均缺失：

```text
MAP/data/ds_combosciplex_lora_se.py
MAP/model/model_combosciplex_avg_emb.py
MAP/model/model_combosciplex_two_tokens.py
```

另外需要匹配的MolSTM `molecule_model.pth`及`bart_vocab.txt`，以及响应预训练模型的数据覆盖审计。树清单、commit和状态保存在`audit/MAP/`。

队列完成前两个模型后以42退出并明确标记`MAP_OFFICIAL_COMPONENTS_PENDING`。这不是前两项失败，也不是MAP已完成。缺失组件应从官方获取；不以随机嵌入、单药模型或擅自重建网络冒充MAP组合预测。
