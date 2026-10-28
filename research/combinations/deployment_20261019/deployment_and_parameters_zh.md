# 组合扰动模型部署与参数审计

日期：2026-10-19。范围：本机已下载仓库、现有 PBMC 数据准备和小规模工程测试。

## 1. 当前结论与边界

SLE 分析暂停，本轮未删除、移动或重写 SLE 的数据、模型、日志和报告。后续可从 `/data/zyfeng/State/results/summary/sle_external_validation_20260831/` 的综合报告及 `SLE_five_branch_cytokine_rankings_20261016/` 恢复。

本轮没有启动新的正式长训练，也没有修改 State/CellFlow 的现有环境。**下载源码、成功导入、训练预测跑通、正式评测完成，是四个不同状态。** 下表不将它们混为一谈。

## 2. PBMC 原有准备进度

原项目：`/data/zyfeng/CellFlow/cytokine_combinations_20261008/`。

- 原始数据：`raw/Integrated_raw.h5ad`；审计及条件表：`audit/full_validated/`。
- 三个组合：IFNb+IL-6、IFNb+TNFa、IFNb+IFNg。
- `models/` 下三个组合均已有 `TRAIN_COMPLETE.json` 与 `EVAL_COMPLETE.json`。因此 CellFlow 不只是完成资源准备，已经有训练及评估完成记录。本轮未重训，也未重新认定其预测性能。
- 正式复用必须沿用训练/验证/测试合同：被留出的组合不能参与训练、基因选择或超参数选择；不能仅看重构损失判断组合泛化能力。

## 3. 部署与运行状态

| 模型 | 本轮确认状态 | 下一步/限制 |
|---|---|---|
| CellFlow | 已有三个 PBMC 组合正式训练及评估完成记录 | 保留现有结果，作为后续统一评测参照 |
| SAMS-VAE | 真实 PBMC 子集训练与组合预测通过 | 优先扩展正式三组合留出流程 |
| scDisInFact | 真实 PBMC 子集训练与组合预测通过 | 双因子编码是本地适配，需要验证条件可辨识性 |
| CODEX | 原版训练预测可运行，但单细胞批次检查失败；独立 forward 修正通过 | 正式训练应从头用修正版，不沿用有缺陷的工程权重 |
| chemCPA | 包导入通过，未验证完整训练 | 化学结构条件不等于 cytokine；需要具体输入适配 |
| GEARS | 包导入通过，未训练 | 优先用于遗传双扰动，不直接把 cytokine 当被敲除基因 |
| biolord | 包导入通过，未训练 | 需要适配组合条件及预测合同 |
| Squidiff | 正确模块 `Squidiff.script_util` 导入通过 | 初次小写包名检测失败是检测入口错误；尚未验证训练/采样 |
| CPA | 导入失败，缺 rdkit；另有旧版 Python/依赖合同 | 应独立 Python 3.10 环境，不把旧依赖强装入现有环境 |
| scDFM | 导入失败，缺 timm；另发现模型维度未传递 | 先处理依赖和配置生效问题，再做实际训练检查 |
| scBIG | 源码在本机，未验证运行 | 需要检查额外先验/预训练资源 |
| AttentionPert | 源码在本机，未验证运行 | 遗传扰动数据路线，另核实许可证 |
| TxPert | 源码在本机，未验证运行 | 非商业许可需先确认适用性 |
| PopPert | 源码在本机，未验证运行 | 尚不能认定其组合预测接口可用 |
| PerturbedVAE | 源码在本机，未验证完整评估 | 先检查评估入口完整性 |
| PHAROS | 源码和复现仓库在本机，未验证运行 | 不等于已有可直接用于 PBMC 的独立模型 |
| PDGrapher | 源码在本机，未验证运行 | 图资源及任务定义需独立准备 |
| DeepSynergy / MatchMaker / MARSY | 源码在本机，未验证运行 | 主要是功能/协同终点，不与单细胞表达预测直接混排 |

因此“各模型都部署成功”尚不成立。完整源码版本和路径见上一级 `metadata/model_inventory_current.csv`；本轮结果以本目录 `results/` 为准。

## 4. 本轮真实数据工程测试

共同输入：H2D7 的 CD4 T，control/IFNb/IL-6 各 128 cells，共 384 cells。仅训练数据选择 512 个高变基因。测试输入为 16 个 control cells，生成 IFNb+IL-6 预测。**组合真实观测没有用于训练，本轮也未计算其预测准确率。** 这是小规模运行检查，不是正式实验结论，不代表全部 donor、类型或基因。

| 模型 | 工程参数 | 参数量 | 检查结果 |
|---|---|---:|---|
| SAMS-VAE | latent 200，hidden 400，basal/decoder 2 层，embedding 4 层；batch 64，5 steps，2 particles | 1,775,824 | 有限 loss、权重更新、16×512 有限预测 |
| scDisInFact | Ks=[8,4,4]；batch 64；lr=5e-4；native nepochs=1 | 434,516 | 权重更新、16×512 有限预测 |
| CODEX | [1024,512,256]；dropout .2；batch 64；5 steps | 2,625,792 | 有限预测、AB/BA 一致；原版 singleton 检查失败 |

这些参数量对应 **512 基因工程输入**，不能当作正式 2000/5000 基因模型参数量。训练 loss 不同量纲，不能跨模型比较。

CODEX 原版 `forward` 只在某扰动匹配细胞数 `>1` 时加入该扰动。单个匹配细胞会被漏掉，导致同一细胞预测依赖批大小。独立修正使用 `mask.any()`；通过 singleton 一致性、AB/BA 一致性、有限性和梯度更新回归测试。源码未改动。修正仅覆盖 forward，原版 weighted / predict_numpy 入口仍不应直接用于正式评测。原版 predict_numpy 还只返回第一行。

## 5. 模型规模与正式配置建议

以下依据**本机下载版本的官方仓库配置**，不是宣称论文所有数据都用一个统一配置。正式建议尚未执行，须验证输入、显存和早停规则。

| 模型/数据路线 | 仓库依据 | 建议 |
|---|---|---|
| CellFlow / PBMC cytokine | 本项目 `scripts/train_combo.py`：PCA100；condition256；hidden2048×3；decoder4096×3；batch1024；lr5e-5；100k iterations | 保持现有主模型，不为测试另换小网络；不同数据集重新拟合训练域 PCA |
| SAMS-VAE / Norman 原配置迁移至 PBMC | `models/SAMS_VAE/paper/experiments/norman_ood/configs/sweep_sams_vae_correlated_hvg.yaml`：latent200、hidden400、embedding4层、1/2/4层搜索、batch512、lr3e-4、30k steps、5 particles | PBMC 起始固定2层、200/400、5 particles；正式使用训练集选定的共同2000基因；组合分解编码，不把组合设成独立未知标签 |
| CODEX / ComboSciPlex | `models/CODEX/CODEX_combosciplex.py`：5000 genes、[1024,512,256]、batch1024、lr.001、dropout.2、最多1000 epochs、patience50 | 保留宽度；PBMC 可共同2000基因；必须修正 singleton；按验证集早停，不直接跑满1000 |
| scDisInFact / 多条件 count 数据 | `models/scDisInFact/scDisInFact/model.py`：Ks 默认[8,4]、hidden128、batch64、lr5e-4 | 本轮双 cytokine on/off 使用[8,4,4]；正式先每个组合单独验证，避免把生物 context 当纯批次抹除 |
| CPA / 分类扰动 | `models/CPA/cpa/_model.py` 示例 latent256、width256、depth3 | 先兼容环境及最小训练；这些是示例参数，不冒充所有论文实验设置 |
| chemCPA / 药物组合 | `models/chemCPA/chemCPA/model.py` seed0 默认 dim256、width512、depth4、batch128 | 药物数据优先；PBMC 若不用化学编码应明确为类别条件适配，不再宣称化学泛化 |
| GEARS / Norman 遗传双扰动 | `models/GEARS/gears/gears.py` 默认 hidden64、GO层1、gene层1、decoder16 | 先原规模跑遗传双扰动；不因 Parse 大数据规模就盲目增大模型 |
| Squidiff | `models/Squidiff/Squidiff/script_util.py` 与训练脚本有不同默认输入维度；MLP 构造还有独立宽度设置 | 完整打印实例参数后再决定规模；当前仅导入通过，不给未经验证的 PBMC 长训练命令 |
| scDFM | `models/scDFM/run.sh` 写 d_model128、4层 differential_perceiver；`src/models/instantiate_model.py` 未把 d_model 传入；origin 构造默认512 | **不能把命令行128当成实际128**。先修传参并记录实例形状，再比较128/512；不能以缺依赖环境启动正式训练 |

不同数据集应统一的是 gene selection、split、评测与预算记录，而不是强迫所有模型相同 latent 维度。count likelihood 模型保留非负 count；不能为了统一输入让它们吃 PCA 数值。CellFlow 的 PCA 输出可回到共同表达空间评价。

## 6. 后续优先级

1. P0：将已跑通的 SAMS-VAE 与修正 CODEX 扩展为正式三个组合留出；冻结相同训练基因、条件、验证规则，和既有 CellFlow/加和基线比较。
2. P1：scDisInFact 的双条件适配验证；单独部署 CPA 兼容环境。不要把包导入通过当成这些任务完成。
3. P1：药物组合用 ComboSciPlex；只把四臂齐全的组合用于真实交互主分析。遗传组合用 Norman+GEARS/SAMS-VAE，分开报告。
4. P2：scDFM/Squidiff 的依赖、实际模型大小、完整训练与组合接口验证；更重先验模型后置。

正式性能需至少报告：相对不变化/加和基线增益，真实交互 delta 恢复，DE方向/排序，donor/type 稳健性。不能仅凭完整表达相关性或几步重构 loss 判定组合预测成功。

## 7. 文件与复现

本目录：`/data/zyfeng/CellFlow/combination_resources_20261012/deployment_20261019/`

- `scripts/check_deployment.py`：独立子进程导入测试，CPU/线程限制，逐模型日志。
- `scripts/pbmc_engineering.py`：真实 PBMC 子集训练预测检查，非正式训练入口。
- `scripts/check_codex_fix.py`：独立 forward 修正及回归测试。
- `scripts/run_engineering_checks.sh`：复跑工程检查，生成带时间戳顶层日志。
- `results/imports.json`：初轮导入结果；Squidiff 更正证据见 `logs/Squidiff_correct_import.log`。
- `results/*_pbmc_smoke.json`：真实训练、参数量及检查结果。
- `results/CODEX_private_fix.json`：修正测试。
- `results/pbmc_input_contract.json` 与 `pbmc_engineering_input.npz`：抽样与输入追溯。
- `logs/`：每步运行输出；工程权重在 results 下，不能当正式训练权重使用。

本轮限制：尚未完成全部工具的完整运行验证；没有 GPU 显存/吞吐基准；没有新正式性能排名。环境隔离是轻量 venv 继承现有依赖，不等于完全独立的可迁移安装包。
