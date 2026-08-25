# 模型参数与来源

本页记录 benchmark 中**实际生效或由日志确认**的配置。机器可读版本位于
[`configs/models`](../configs/models)。第三方模型源码和 checkpoint 未纳入仓库。

## State ST+HVG

| 参数 | 值 |
|---|---:|
| gene space | 2000 HVG (`X_hvg`) |
| seed / max steps | 42 / 150,000 |
| batch size / cell set length | 16 / 256 |
| learning rate | 3e-4 |
| hidden dimension | 768 |
| encoder / decoder layers | 4 / 4 |
| attention heads | 12 |
| backbone | Llama |
| checkpoint / validation interval | 5,000 / 5,000 |
| validation subsample | 0.02 |
| workers | 16 |

来源：[`01_run_one_train_predict_full.sh`](../workflows/state_parse_pbmc/st_hvg/01_run_one_train_predict_full.sh)。

## State ST+SE

| 参数 | 值 |
|---|---:|
| input | `X_state` / State Embedding 600M |
| native output | full protein-coding space |
| common comparison | 提取 common 2000 HVG |
| seed / max steps | 42 / 150,000 |
| batch size / cell set length | 32 / 512 |
| learning rate | 3e-4 |
| hidden dimension | 768 |
| encoder / decoder layers | 4 / 4 |
| attention heads | 12 |
| checkpoint / validation interval | 5,000 / 5,000 |
| validation subsample | 0.02 |

训练 wrapper 默认不立即预测，预测由独立脚本从 best/final checkpoint 生成。来源：
[`01_run_one_train_predict_full.sh`](../workflows/state_parse_pbmc/st_se/01_run_one_train_predict_full.sh)。

## CellFlow

| 参数 | 值 |
|---|---:|
| gene space | common 2000 HVG |
| sample representation | 100-PC `X_pca` |
| iterations | 50,000 |
| batch size | 256 |
| learning rate | 5e-5 |
| gradient accumulation | 10 |
| validation interval | 5,000 |
| seed | 42 |
| cytokine embedding | ESM2 |
| donor embedding | donor embedding |

PCA 在 train-visible cells 上拟合，预测后 inverse transform 回 2000 genes。训练流程中的
minimal eval 只作监控，最终结果重新执行 full Cell-Eval。来源：
[`workflows/cellflow_parse_pbmc/README.md`](../workflows/cellflow_parse_pbmc/README.md)。

## PerturbDiff

| 参数 | 值 |
|---|---:|
| gene space | 2000 HVG |
| model | Cross-DiT / MM-DiT |
| depth / heads | 8 / 8 |
| hidden widths | 2000, 512 |
| diffusion steps | 1,000 |
| max training steps | 200,000 |
| micro batch / accumulation | 2,048 / 4 |
| AdamW learning rate | 2e-4 |
| weight decay | 0.01 |
| condition dropout | 0.5 |
| EMA decay | 0.99 |
| cell set length | 256 |
| seed | 42 |

详细项见 [`perturbdiff.yaml`](../configs/models/perturbdiff.yaml)。配置来自外部项目的实际训练
日志；目录名中的 GPU 数不作为证据，记录的 trainer 配置优先。

## Stack

| 参数 | 值 |
|---|---:|
| base checkpoint | `bc_large.ckpt` |
| native genes | 15,012 |
| sampled cells / kept cells | 512 / 128 |
| batch size | 8 |
| layers / heads | 9 / 8 |
| hidden / projection / token dim | 100 / 64 / 16 |
| replacement ratio | 0.75 |
| max epochs | 8 |
| effective learning rate | 1e-4 |
| effective weight decay | 1e-4 |
| seed | 42 |

Stack 的生成细胞数由 query/control 决定，通常不等于 real response 数。正式评估使用
real-stratified 匹配 pair。独立 `fine_tune_parse.yaml` 与 checkpoint `hparams.yaml` 存在差异；
本 benchmark 以生成 checkpoint 中的 hparams 作为实际生效参数。

## Baselines

### Context mean

对目标 context 中训练可见的非-control response 求均值，并将该均值作为各 cytokine 预测。
它测试模型是否仅恢复了 context 的典型状态。

### Perturbation mean

在训练可见 context 中计算某 cytokine 的平均 delta，再加到目标 context 的 PBS control。
它是更强的 baseline，测试复杂模型是否真正学到 context-specific modulation。

实现入口：
[`compute_state_official_mean_baselines.py`](../code/state/compute_state_official_mean_baselines.py)。

## 参数审计原则

- 配置中标为 effective 的参数来自实际日志或 checkpoint hparams。
- 仅存在于备用 YAML、但未证明被运行命令加载的参数不视为生效参数。
- 无日志可确认的信息写为 `not archived`，不根据常见默认值补猜。
- 环境、包版本和外部源码 commit 尚未完整冻结，是当前复现限制之一。
