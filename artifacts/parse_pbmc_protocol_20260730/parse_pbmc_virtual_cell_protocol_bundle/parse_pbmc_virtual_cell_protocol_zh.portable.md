# Parse-PBMC 虚拟细胞模型 Benchmark Protocol

版本：2026-07-30 v0.2  
项目根目录：`/data/zyfeng/State`  
CellFlow 根目录：`/data/zyfeng/CellFlow`  
当前文档定位：benchmark specification + execution SOP + provisional results。  
上一版备份：`/data/zyfeng/State/results/summary/parse_pbmc_protocol_20260730/parse_pbmc_virtual_cell_protocol_zh.backup_20260730_160500.md`

## 0. 文档控制与使用方式

这份 protocol 的目标不是单纯总结当前结果，而是把 Parse-PBMC cytokine 数据上的虚拟细胞模型评测固化成一套可复现、可扩展、可和其它模型公平比较的流程。

建议阅读顺序：

| 部分 | 目的 | 适用场景 |
|---|---|---|
| Part I | 冻结 benchmark 规范 | 设计新任务、判断 split 是否泄漏、决定哪些结果可以进入正式比较。 |
| Part II | 执行 SOP | 在服务器上复现实验、训练、预测、评估、排查 I/O 问题。 |
| Part III | 当前 provisional 结果 | 汇报目前 State、ST+SE、baseline、CellFlow 的已有结果和局限。 |
| Appendix | 路径、脚本、PDF 导出说明 | 维护和复现实验。 |

### 0.1 结果有效性分级

所有结果进入正式报告前必须标记状态：

| 状态 | 定义 | 是否可用于模型主排名 |
|---|---|---|
| Valid | split、gene space、checkpoint、prediction/evaluation space、baseline 和 cell-eval 均已核对；test 未用于调参或模型选择。 | 可以。 |
| Provisional | 流程可跑通，但存在 checkpoint policy、输出校准、latent-to-gene 反投影或任务口径未完全固定的问题。 | 只能作阶段性比较。 |
| Diagnostic only | 用于 debug、PCA 分布理解、I/O 测试、参数摸索或可视化，不应解释为模型能力结论。 | 不可以。 |

当前状态判断：

| 结果集合 | 状态 | 原因 |
|---|---|---|
| State ST+HVG 四任务 | Valid / near-valid | 使用同一 State 流程和 cell-eval minimal，可作为当前主比较。仍建议补 manifest hash。 |
| Baseline 四任务 | Valid / near-valid | 已修正为 test real/pred h5ad 对齐，均值来自训练可见信息。 |
| State ST+SE Donor1 zero-shot | Provisional | 已完成 donor zero-shot，但只覆盖一个任务，且 18,308 protein-coding gene space 的评估成本高。 |
| CellFlow state-matched 四任务 | Provisional / diagnostic | 当前结果受 State HVG + PCA 反投影、condition 粒度和输出 scale 影响，不能简单作为 CellFlow 最终能力结论。 |
| CellFlow original-condition IL15 | Diagnostic only | 更接近 CellFlow 文章设定，但任务难度、split 和 State 四任务不同。 |
| Donor-cytokine coverage k1/k2/k4/k8 | Provisional | k 已有阶段性结果，但 checkpoint policy、排序策略和训练成熟度不统一；k4/k8 为 midrun best，只用于观察趋势。 |
| PCA donor/celltype 分布图 | Diagnostic only | 用于解释数据难度，不用于模型选择或调参。 |

### 0.2 Benchmark Card 模板

每个正式任务必须生成一张 benchmark card，建议保存为 `benchmark_card.yaml`：

```yaml
benchmark_id: parse_pbmc_donor_zeroshot_donor1_seed42
dataset_version: parse_pbmc_hvg_only_2000_20260716
context_key: donor
perturbation_key: cytokine
control_label: PBS
train_contexts: [Donor2, Donor3, Donor4]
validation_contexts: []
test_contexts: [Donor1]
target_control_visible: true
target_perturbed_visible: false
target_support_perturbed_count: 0
source_context_coverage_k: null
gene_space: state_hvg_2000
hvg_hash: pending
split_manifest_hash: pending
data_file_sha256: pending
seed: 42
primary_validation_metric: val_loss
secondary_metrics: [pearson_delta, precision_at_N, overlap_at_N, mae, mse, discrimination_score_l1]
checkpoint_policy: best_validation_checkpoint
test_evaluations_allowed: 1
result_status: provisional
```

### 0.3 正式结果 QC checklist

正式汇报前每个 run 需要满足：

- `[ ]` 使用冻结 split manifest，而不只是 TOML。
- `[ ]` gene list 和 gene order 固定，并记录 hash。
- `[ ]` target test perturbation response 没有进入 training。
- `[ ]` target test perturbation response 没有用于 HVG fitting、PCA fitting、baseline 参数估计或 checkpoint 选择。
- `[ ]` checkpoint 只基于 validation 或预声明 final checkpoint。
- `[ ]` pred/real h5ad 的 `n_obs`、`n_vars`、`var_names`、obs key 一致。
- `[ ]` predicted cell count 与评估策略一致。
- `[ ]` 无 NaN/Inf，表达范围合理。
- `[ ]` inverse transform、clip、PCA reconstruction 等后处理已记录。
- `[ ]` 至少包含 identity/no-change baseline，或说明无法计算的原因。
- `[ ]` run metadata、软件版本、脚本路径、参数和耗时已保存。

# Part I. Frozen Benchmark Specification

## 1. Benchmark 范围与模型背景

### 1.1 虚拟细胞模型要预测什么

Parse-PBMC cytokine 数据中的虚拟细胞模型任务可以写成：

```text
给定某个 context 的 PBS/control basal cells
+ 指定 cytokine perturbation
+ donor/celltype 等 covariates
-> 预测该 context 在该 cytokine 下的 perturbed single-cell expression distribution
```

一个合格模型不应只拟合均值，而需要同时恢复：

| 层面 | 问题 |
|---|---|
| 平均响应 | perturbation-control delta 的方向和幅度是否正确。 |
| DE genes | 真实显著差异基因是否被找回。 |
| 分布形状 | 预测细胞分布是否接近真实 perturbation 分布。 |
| context 泛化 | unseen donor 或 unseen celltype 是否仍可预测。 |
| perturbation 泛化 | cytokine 在少数 donor 中可见时能否迁移到新 donor。 |
| baseline 超越 | 是否优于 identity、context mean、additive perturbation delta 等强 baseline。 |

### 1.2 State

State 的 ST 模型学习一个 state transition：

```text
control/basal cell state + perturbation representation -> perturbed cell state
```

当前使用的 State 变体：

| 模型 | 当前本地输入 | 当前本地输出 | 说明 |
|---|---|---|---|
| State ST+HVG | `X_hvg`, 2000 HVG 表达 | 2000 HVG gene expression | 不依赖 foundation encoder，是当前 Parse-PBMC 主比较版本。 |
| State ST+SE | `X_state`, SE-600M embedding | 当前本地实现为 18,308 matched protein-coding genes | 使用 SE 预训练 embedding。这里的 18,308 是本地 protein gene 过滤后的输出空间，不应泛化成 ST+SE 的唯一定义。 |

需要特别说明：ST+HVG 和 ST+SE 不是“只替换输入特征、其它完全相同”的 ablation。它们更像两个完整 State variant 的原生端到端配置：

```text
ST+HVG:
    2,000 HVG expression
    -> ST
    -> 2,000 HVG predicted expression
    -> Cell-Eval on HVG space

ST+SE:
    full protein-coding gene expression
    -> SE encoder
    -> X_state embedding
    -> ST predicts perturbed embedding
    -> gene decoder
    -> protein-coding gene expression
    -> Cell-Eval on protein-coding gene space
```

因此，当前报告中 `ST+SE vs ST+HVG` 更应理解为：

```text
SE foundation representation + decoder 的完整 State pipeline
vs
dataset-specific HVG expression 的完整 State pipeline
```

它比较的是两个模型配置的 native-space end-to-end performance，而不是严格控制相同输出基因集合后的 representation-only comparison。若要回答“在完全相同 gene space 下 SE embedding 是否优于 HVG expression”，需要额外做 common-space evaluation；但这个问题和原生 pipeline 性能问题不同。

State zero-shot 的关键可见性规则：held-out context 的 control/PBS cells 可以给模型使用，held-out context 的 perturbed response 不可见。

```text
允许：Donor10 + PBS 或 pDC + PBS
禁止：Donor10 + cytokine response 或 pDC + cytokine response
```

这不是 test 泄漏，因为预测任务本身需要 target context 的 basal state 作为输入。

### 1.3 CellFlow

CellFlow 是条件生成式 virtual cell model，典型流程是：

```text
control cells -> PCA/VAE latent
condition embedding: cytokine/drug/gene + donor/celltype/batch/dose/time
OT pairing control and perturbed cells
flow matching learns conditional vector field
predicted latent profiles -> inverse PCA / decoder -> gene expression
```

当前 CellFlow 实验分三类：

| 流程 | 目的 | 当前状态 |
|---|---|---|
| state-matched HVG/PCA | 使用 State 2000 HVG 和同一 split，尽量公平比较。 | 已完成四任务和 coverage 部分任务，但结果 provisional。 |
| official-condition PBMC | 尽量贴近 CellFlow 文章/官方 PBMC 任务设定。 | 已做 IL15/Donor8 诊断，不直接与 State 四任务主表比较。 |
| state HVG + official embeddings | 结合 State HVG 表达空间和 CellFlow 官方 cytokine/donor/celltype embeddings。 | 数据准备已做，用于后续更公平的 CellFlow 复现。 |

重要措辞：目前不能写成“CellFlow 一定差于 State”。更准确的结论是：在当前 State-matched preprocessing 和 gene-space cell-eval 口径下，State ST+HVG 得分更高；CellFlow 结果仍受 latent-to-gene reconstruction 与输出校准影响，属于 provisional。

## 2. Data Contract

### 2.1 数据文件

| 数据 | 路径 | 用途 | 状态 |
|---|---|---|---|
| State HVG-only processed | `/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad` | State ST+HVG 主输入，`n_obs=9,697,974`, `n_vars=2000`。 | 可用。 |
| 原 State processed 备份 | `/data_fast/zyfeng/Parse_PBMC/processed_data/train_data.h5ad` | 全量处理数据备份。 | 可读，I/O 较慢。 |
| State SE protein sorted | `/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad` | ST+SE donor zero-shot。 | 可用。 |
| Donor sorted HVG-only | `/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/donor8_train1_val3_test_zeroshot/train_data.h5ad` | donor8 train/1 val/3 test zero-shot。 | 可用。 |
| Celltype sorted HVG-only | `/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/celltype13_train1_val4_test_zeroshot/train_data.h5ad` | celltype13 train/1 val/4 test zero-shot。 | 可用。 |
| CellFlow official PBMC | `/data/zyfeng/CellFlow/Parse_PBMC/offical_dataset/pbmc_parse.h5ad` | CellFlow original-condition 对照。 | 可用。 |
| State HVG + CellFlow embeddings | `/data/zyfeng/CellFlow/Parse_PBMC/state_hvg_cellflow_embeddings/pbmc_state_hvg_cellflow_embeddings.h5ad` | CellFlow 使用 State 2000 HVG 表达，同时使用 CellFlow 官方 embeddings。 | 可用。 |
| 旧 CellFlow 结果 | `/data_fast/zyfeng/results/cellflow/Parse_PBMC` | 已迁移的历史结果。 | 可读。 |

### 2.2 必需字段

正式输入 h5ad 至少需要：

| 字段 | 类型 | 用途 |
|---|---|---|
| `.X` | float expression matrix | gene-space 训练或评估。 |
| `.obsm['X_hvg']` | float matrix | State ST+HVG 的 embed key。可与 `.X` hardlink。 |
| `.obsm['X_state']` | float matrix | State ST+SE embedding，仅 SE 数据需要。 |
| `.obs['donor']` | categorical/string | donor context。 |
| `.obs['cell_type']` | categorical/string | celltype context。 |
| `.obs['cytokine']` | categorical/string | perturbation key。 |
| `.obs['treatment']` | categorical/string | treatment 备选字段。 |
| `.obs['sample']` | categorical/string | sample/batch 追踪。 |
| `.var_names` | gene symbols | 必须在 pred/real/control 中顺序一致。 |
| `.var['highly_variable']` | bool | HVG provenance。 |

`.obs` 当前建议保留全部列，避免后续模型或诊断脚本需要额外 metadata。

### 2.3 Gene space

当前需要区分三种 gene space：

| gene space | 维度 | 用途 | 注意事项 |
|---|---:|---|---|
| State HVG | 2000 | ST+HVG、baseline、CellFlow state-matched 主比较。 | 当前主 benchmark 空间。 |
| Local ST+SE protein genes | 18,308 | ST+SE donor zero-shot。 | 来自本地 protein_embeddings 匹配，不等同于所有 ST+SE 实现。 |
| CellFlow official PBMC gene space | 取决于 official h5ad | CellFlow official-condition 诊断。 | 若与 State HVG 不同，不能直接放入 State 四任务主表。 |

正式比较要求：同一个对比表中的模型必须在相同 gene list 和 gene order 上输出并评估。

但对于 ST+HVG 与 ST+SE，需要区分两类问题：

| 结果层级 | ST+HVG | ST+SE | 用途 | 解释限制 |
|---|---|---|---|---|
| Native-space comparison | 2,000 HVGs | 18,308 protein-coding genes | 比较两个 State 原生完整配置的端到端表现。 | 不能解释为同一 gene universe 下的纯 representation ablation。 |
| Common-space diagnostic | 裁剪到共同基因 | 裁剪到共同基因 | 检查两者在同一输出基因集合上的相对趋势。 | 若共同基因少于原 2,000 HVG，会改变 benchmark gene universe。 |
| Re-defined protein-HVG benchmark | 重新训练在 protein-coding HVG set | 裁剪到同一 protein-coding HVG set | 最严格的同空间比较。 | 需要重新定义数据集和重训 ST+HVG，已不是原 2,000 HVG benchmark。 |

本地核对显示，原 State 2,000 HVG 中只有 1,382 个存在于 ST+SE 的 protein-coding output space；其余多为非 protein-coding、伪基因、lncRNA 或特殊 gene ID。因此，把两者都裁剪到 1,382 common genes 可以作为 sanity check，但不应替代主结果。当前主报告更适合把 ST+SE 作为 native full-pipeline performance 单独呈现，并在表格中明确标注 gene space。

### 2.4 排序和 consecutive loading 作为数据契约的一部分

对于大规模 h5ad，随机读取会成为训练瓶颈。正式数据应按任务主要 grouping key 排序，并保存 contiguity validation 文件。

| 任务 | sort columns | validate columns | 目的 |
|---|---|---|---|
| donor context | `donor,cytokine,cell_type` | `donor,cytokine` | 让 donor/cytokine group 连续，支持 `USE_CONSECUTIVE_LOADING=true`。 |
| celltype context | `cell_type,cytokine,donor` | `cell_type,cytokine` | 让 celltype/cytokine group 连续。 |
| donor-cytokine coverage | 依据 manifest 的 primary context 和 perturbation | primary context + cytokine | 避免 coverage 大量随机 group 读取。 |

经验结论：排序后的 h5ad 配合 `USE_CONSECUTIVE_LOADING=true` 可以显著减少随机 I/O，使训练进入约 10-12 batches/s。未排序直接开启会报错；未排序且关闭 consecutive loading 会显著变慢。

但排序/consecutive loading 不是纯粹“无代价加速”。当前 donor-cytokine coverage 的 k4/k8 midrun 结果提示，虽然 sorted consecutive 明显缩短 wall-clock time，但对应 `mae/mse` 和训练中的 `val_loss` 仍高于此前未排序 k1/k2 在相近步数下的水平。这说明排序后的连续采样可能改变 batch composition、有效随机性和 validation sampling 行为，模型可能需要更多 training batches 或更长 max steps 才能把 value-level reconstruction loss 压下来；最终 loss 是否一定能达到 non-consecutive/random loading 的水平还需要最终 checkpoint 和重复实验确认。因此正式报告中应把 `loader_strategy` 作为实验条件记录，不应把 sorted/consecutive 和 unsorted/non-consecutive 的 loss 直接视为同一训练过程。

### 2.5 PCA 分布诊断

PCA 诊断目录：

```text
/data/zyfeng/State/results/summary/parse_pbmc_pca_donor_celltype
```

图：

![PCA by cell type](assets/parse_pbmc_pca_donor_celltype/pca_by_cell_type.png)

![PCA by donor](assets/parse_pbmc_pca_donor_celltype/pca_by_donor.png)

Centroid 图更适合放在报告和 slides 中，因为它直接展示 context 之间的表达距离：

![PCA cell type centroids](assets/parse_pbmc_pca_donor_celltype/pca_cell_type_centroids.png)

![PCA donor centroids](assets/parse_pbmc_pca_donor_celltype/pca_donor_centroids.png)

关键数值：

| 分组 | centroid distance mean | median | min | max |
|---|---:|---:|---:|---:|
| donor | 1.595 | 1.423 | 0.464 | 3.692 |
| cell_type | 9.570 | 10.076 | 1.876 | 14.385 |

PC1/PC2 eta-squared：

| group | PC1 eta² | PC2 eta² |
|---|---:|---:|
| donor | 0.0068 | 0.0013 |
| cell_type | 0.9426 | 0.9309 |

解释：Parse-PBMC 的全局表达结构主要由 celltype 决定，而不是 donor。因此 celltype zero-shot 是更强的表达状态 OOD；donor zero-shot 更多测试 donor-specific basal shift 和 cytokine effect 的迁移。

注意：当前 PCA 图作为 dataset difficulty 诊断使用。如果 PCA fitting 包含 test perturbed cells，它不能用于模型选择或 OOD threshold，只能作为 descriptive analysis。正式 benchmark 的 OOD distance 应基于 training-visible cells、training controls 或 target controls 拟合。

## 3. Task Definitions

### 3.1 任务体系

| 协议 | 训练可见信息 | 测试内容 | 难度 | 当前状态 |
|---|---|---|---|---|
| In-distribution sanity check | 同一 context 内随机 train/val/test | 同分布 perturbation response | 低 | 尚未单独做，建议补 smoke test。 |
| Few-shot context generalization | 其他 context 全部 perturbation + 目标 context 少量 support perturbation + target control | 目标 context 未见 perturbation | 中 | pDC/Donor1 alpha=0.3 已完成。 |
| Zero-shot context generalization | 非目标 context perturbation + held-out context control | held-out context perturbation response | 高 | pDC/Donor1 已完成；多 donor/celltype 任务已完成。 |
| Target-context support curve | 固定目标 context，改变目标 context 内可见 perturbation 数量或比例 | 目标 context 其它 perturbation | 中到高 | 尚未系统做。 |
| Source-context coverage curve | 固定 target context，改变每个 cytokine 在多少 source donor 中可见，`k=1/2/4/8` | new donor cytokine response | 高 | State k1/k2、CellFlow k4 已做部分。 |
| Global perturbation holdout | 某 cytokine 在所有 context 中完全不可见 | unseen cytokine response | 很高 | 尚未完整做。 |
| Dose/time | 部分剂量/时间点可见 | 未见剂量/时间点 | 数据依赖 | Parse-PBMC cytokine 数据暂不支持。 |
| Cross-dataset transfer | 一个数据集训练，另一个数据集测试 | dataset/protocol OOD | 很高 | 尚未做。 |

### 3.2 Coverage 术语必须拆开

过去文档中 “coverage k=0/1/2/4/8” 容易混淆。正式定义如下：

| 名称 | 改变的变量 | 推荐符号 | k=0 或 s=0 含义 |
|---|---|---|---|
| Target-context support | 目标 donor/celltype 内可见多少 cytokine response | `s` 或 `alpha` | target 内没有 support perturbed cells，但 cytokine 可能在 source contexts 中可见。 |
| Source-context coverage | 每个 cytokine 在多少 source donors 中出现 | `k` | `k=0` 代表 global unseen perturbation，不应和 k=1/2/4/8 放在同一普通 coverage 曲线。 |
| Global perturbation holdout | cytokine 在所有训练 context 中完全不可见 | separate task | 只适合有 perturbation embedding 或文本/蛋白 embedding 的模型；one-hot State 不适合直接比较。 |

因此正式曲线建议：

```text
Support curve: alpha = 0, 0.05, 0.1, 0.3
Coverage curve: k = 1, 2, 4, 8
Global perturbation holdout: separate benchmark
```

### 3.3 信息可见性表

| Task | Source perturbed | Target control | Target support perturbed | Target test perturbed | Perturbation seen elsewhere |
|---|---|---|---|---|---|
| ID sanity | yes | yes | yes | no | yes |
| Few-shot context | yes | yes | partial | no | yes |
| Zero-shot context | yes | yes | no | no | yes |
| Target support alpha=0 | yes | yes | no | no | yes |
| Source coverage k=1/2/4/8 | selected source contexts only | yes | no | no | yes |
| Global perturbation holdout | no | yes | no | no | no |

“不可见”表示不得用于：

- 模型训练。
- checkpoint 选择。
- hyperparameter tuning。
- HVG fitting。
- PCA fitting。
- baseline 参数估计。
- 任何模型输出 calibration。

## 4. Split Specification

### 4.1 TOML 不是最终 split 规范

State 当前训练主要使用 TOML，但正式 benchmark 不能只依赖 TOML。原因是 TOML 中未列出的条件可能被 State 数据加载逻辑按默认规则纳入 train。正式 split 必须额外保存 manifest。

推荐 manifest 字段：

| 字段 | 说明 |
|---|---|
| `cell_id` 或 `obs_name` | 单细胞 ID。 |
| `donor` | donor label。 |
| `cell_type` | celltype label。 |
| `cytokine` | perturbation label。 |
| `role` | `train`, `train_control`, `val`, `test`, `drop`。 |
| `reason` | 为什么属于该 role，例如 `target_control_visible`。 |
| `seed` | split seed。 |
| `task_id` | 任务名。 |

`drop` 必须显式存在，避免未选中的 context/cytokine 被模型隐式看到。

### 4.2 每个 split 必须保存的 provenance

| 项 | 目的 |
|---|---|
| manifest SHA256 | 确保模型使用同一 cell-level split。 |
| TOML SHA256 | 复现 State loader。 |
| donor list | 明确 train/val/test context。 |
| celltype list | 明确 train/val/test context。 |
| cytokine list | 明确 train/test perturbation。 |
| HVG list SHA256 | 保证 gene order 不变。 |
| data file SHA256 | 保证输入 h5ad 不变。 |
| split script commit/hash | 保证 split 生成逻辑可追溯。 |
| seed | 保证随机选择可复现。 |

### 4.3 当前 split 路径

| 任务 | split 路径 |
|---|---|
| celltype few/zero-shot pDC | `/data/zyfeng/State/splits/parse_pbmc_celltypectx` |
| donor few/zero-shot Donor1 | `/data/zyfeng/State/splits/parse_pbmc_donorctx` |
| donor-cytokine coverage | `/data/zyfeng/State/splits/parse_pbmc_donor_cytokine_coverage/global/seed_42` |
| new donor/celltype zero-shot | `/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_reruns_sorted/seed_42` |
| ST+SE donor zero-shot | `/data/zyfeng/State/splits/parse_pbmc_donorctx_st_se/zeroshot/Donor1/alpha_na/seed_42` |

## 5. Baseline Definitions

Baseline 必须只使用训练可见信息。以下定义中的 `t` 表示 target context，`p` 表示 cytokine perturbation，`ctrl` 表示 PBS/control，`S_p` 表示训练中可见 cytokine `p` 的 source contexts。

### 5.1 Identity / no-change baseline

定义：

```text
prediction(t,p) = empirical distribution of target-context control cells x(t,ctrl)
```

用途：检测模型是否真正学习 perturbation effect。若模型不能超过 identity，说明它没有有效预测 cytokine response。

### 5.2 Additive perturbation delta baseline

推荐正式定义：

```text
mean_delta(p) = average over source contexts s in S_p of [mean(x(s,p)) - mean(x(s,ctrl))]
prediction_mean(t,p) = mean(x(t,ctrl)) + mean_delta(p)
```

对于 single-cell h5ad 输出，可以把 `prediction_mean(t,p)` 复制到与真实 test cells 同样数量的 rows，或在 target control cells 上加同一个 delta。必须在 `baseline_summary.json` 中记录采用哪一种。

### 5.3 Context mean baseline

必须明确是哪一种，否则容易和 identity 混淆：

| 名称 | 定义 | zero-shot 中是否退化 |
|---|---|---|
| target support mean | 目标 context 中 support perturbation 的平均表达。 | 若无 support，则不能计算或退化为 identity。 |
| target control mean | 目标 context PBS/control 平均表达。 | 等价于 identity mean。 |
| all-train perturbed mean | 所有 train perturbed cells 平均表达。 | 不建议作为主 baseline，生物解释弱。 |

当前正式建议：zero-shot 主 baseline 使用 identity 和 additive perturbation delta；few-shot 可额外加入 target support mean。

### 5.4 Baseline 输出要求

- `adata_pred.h5ad` 与 `adata_real.h5ad` 必须只包含 test cells。
- `n_obs` 必须一致。
- `n_vars` 和 `var_names` 必须一致。
- baseline 参数只能来自 train-visible cells 和 allowed target controls。
- cell-eval 使用和模型相同的 minimal profile。

## 6. Model Evaluation Policy

### 6.1 Checkpoint policy

正式比较必须预先声明 checkpoint policy。推荐二选一：

| policy | 说明 | 优点 | 风险 |
|---|---|---|---|
| best validation checkpoint | 用 validation loss 或 composite validation metric 选 best。 | 更接近真实模型选择。 | validation 指标必须固定，不能事后改。 |
| fixed final checkpoint | 所有模型统一固定步数，例如 80k 或 100k。 | 简单公平。 | 若部分模型收敛慢，会低估其能力。 |

当前已有 coverage 结果中存在 `State k1=best`, `State k2=last`, `CellFlow k4=trained_CellFlow.pkl` 的混合情况，因此只能作为 provisional trend，不能作为正式 scaling curve。

### 6.2 调参与 test 使用规则

正式 protocol 固定：

1. 所有 hyperparameters 只能使用 train + validation 决定。
2. test 不用于 checkpoint selection。
3. test 不用于选择 cell-eval profile、clip 阈值、PCA 维度、baseline 类型。
4. 每个任务族固定训练预算和 checkpoint policy。
5. test 在配置冻结后评估一次。
6. 若 debug 期间多次评估 test，该结果标为 provisional 或 diagnostic。

### 6.3 Fair comparison policy

同一个模型比较表中，所有模型必须共享：

- 同一 train/val/test manifest。
- 同一 target controls。
- 同一 source conditions。
- 同一 gene set 和 gene order。
- 同一 cell downsampling 策略。
- 同一 test conditions。
- 同一 cell-eval profile。

模型内部表示可以不同，例如 State 使用 cell sets，CellFlow 使用 PCA latent，但最终必须输出到公共 gene space，并在公共 evaluation latent space 上计算分布指标。

建议报告两类结果：

| 类别 | 含义 |
|---|---|
| official/default | 尽量贴近论文或官方 notebook，不强行匹配 State 每个细节。 |
| budgeted tuned | 在固定调参预算内，为该数据集做合理适配。 |

### 6.4 Compute cost

正式结果表应记录：

- GPU 型号和数量。
- GPU hours。
- CPU workers。
- RAM peak。
- train time。
- predict time。
- cell-eval time。
- parameter count。
- tuning runs 数量。

当前已有 runtime 汇总：

```text
/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723/runtime_summary.csv
/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723/runtime_summary_zh.md
```

## 7. Metrics and Aggregation

### 7.1 当前 cell-eval minimal 指标

| 指标 | 定义 | 方向 |
|---|---|---|
| `overlap_at_N` | 真实 top DE genes 与预测 top DE genes 的重叠比例。 | 越高越好。 |
| `precision_at_N` | 预测 top N DE genes 中真实 DE genes 的比例。 | 越高越好。 |
| `pearson_delta` | 预测 perturbation-control delta 与真实 delta 的 Pearson correlation。 | 越高越好。 |
| `mse` | 预测表达与真实表达的均方误差。 | 越低越好。 |
| `mae` | 预测表达与真实表达的平均绝对误差。 | 越低越好。 |
| `discrimination_score_l1` | 基于 L1 距离区分真实 perturbation identity 的能力。 | 越高越好。 |

### 7.2 DE 指标需要冻结的细节

正式 benchmark 中 `overlap_at_N` 和 `precision_at_N` 必须记录：

- N 是固定 50/100/200，还是 `N_real`。
- DE 方法，例如 Wilcoxon 或 t-test。
- FDR 阈值。
- 最小 logFC 阈值。
- predicted/real/control 每个 condition 使用多少 cells。
- control cells 是否下采样。
- genes 如何排序。

推荐同时报告：

```text
Overlap@50
Overlap@100
Overlap@200
Overlap@N_real
Precision@50
Precision@100
```

### 7.3 Delta 指标扩展

当前 `pearson_delta` 的正式定义：

```text
delta_true = pseudobulk(real perturbed) - pseudobulk(control)
delta_pred = pseudobulk(predicted perturbed) - pseudobulk(control)
pearson_delta = Pearson(delta_pred, delta_true) over fixed gene space
```

需要补充的指标：

| 指标 | 目的 |
|---|---|
| `spearman_delta` | 检查基因效应排序是否一致。 |
| `delta_cosine_similarity` | 检查 perturbation effect 方向。 |
| `delta_norm_ratio` | 检查预测效应幅度是否过强或过弱。 |
| `delta_slope` | 检查预测 delta 是否系统性缩小或放大。 |
| `sign_match_rate` | 检查上调/下调方向是否一致。 |

### 7.4 分布指标 Cell-Eval+

CellFlow 文章启发下，建议在 cell-eval 之外增加 distribution-level metrics：

| 指标 | 方向 | 目的 |
|---|---|---|
| `energy_distance_pca` | 越低越好 | 比较 predicted 与 real single-cell distribution 的整体距离。 |
| `mmd_rbf_pca` | 越低越好 | 用 RBF-kernel MMD 衡量两个分布在核空间中的差异。 |
| `sliced_wasserstein_pca` | 越低越好 | 用随机投影上的 Wasserstein 距离近似最优传输差异。 |
| `covariance_corr_pca` | 越高越好 | 检查细胞间变异和基因/PCA 协方差结构是否恢复。 |
| `nn_mixing_fraction` | 平衡采样时接近 0.5 较好 | 检查 pred/real 是否在邻域中混合，而不是分离成两团。 |
| `cluster_abundance_l1` | 越低越好 | 检查 pred/real 在联合 clustering 后的亚群比例是否一致。 |
| `cluster_abundance_js` | 越低越好 | 用 Jensen-Shannon divergence 衡量 pred/real cluster abundance shift。 |

关键规范：

- evaluation PCA 必须独立固定，不能使用每个模型自己的训练 PCA。
- 推荐在 train-visible controls + target controls 上 fit，然后固定用于所有模型的分布评估。
- 如果只针对某个已完成 eval 目录做诊断，可先用 `real` 中的 target control cells，例如 `PBS`，fit evaluation PCA。
- 分布指标必须和 cell-eval 的 DE 指标分开解释：前者回答 single-cell distribution 是否接近，后者回答 perturbation DE signature 是否恢复。

当前已补充实现脚本：

```text
/data/zyfeng/State/Script/compute_cell_eval_plus_distribution_metrics.py
/data/zyfeng/State/Script/run_cell_eval_plus_donor1_fewshot_state.sh
```

通用脚本输入：

```text
--adata-pred /path/to/adata_pred.h5ad
--adata-real /path/to/adata_real.h5ad
--outdir /path/to/output
--pert-col cytokine
--control-pert PBS
--group-cols cytokine
```

默认实现：

- 在 `real` 的 `PBS` control cells 上 fit 固定 evaluation PCA。
- 默认 `n_pcs=50`。
- 默认按 `cytokine` 分组。
- 每个分组最多采样 `1000` 个 pred/real cells，避免一次性读入完整大矩阵。
- 默认跳过 control perturbation 本身。
- 输出 CSV、summary JSON 和两张诊断图。

Donor1 few-shot State ST+HVG 示例输入来自：

```text
/data/zyfeng/State/results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/eval_best.ckpt/adata_pred.h5ad
/data/zyfeng/State/results/state/parse_pbmc_donorctx/fewshot/Donor1/alpha_0.3/seed_42/donor1_alpha03_hf_like/eval_best.ckpt/adata_real.h5ad
```

正式运行命令：

```bash
nohup bash /data/zyfeng/State/Script/run_cell_eval_plus_donor1_fewshot_state.sh \
  > /data/zyfeng/State/results/summary/cell_eval_plus_distribution/donor1_fewshot_state_st_hvg_eval_best.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

输出目录：

```text
/data/zyfeng/State/results/summary/cell_eval_plus_distribution/donor1_fewshot_state_st_hvg_eval_best
```

主要输出文件：

| 文件 | 内容 |
|---|---|
| `cell_eval_plus_distribution_metrics.csv` | 每个 `cytokine` 的分布指标。 |
| `cell_eval_plus_group_counts.csv` | 每个分组在 pred/real 中的细胞数。 |
| `cell_eval_plus_summary.json` | PCA 设置、采样参数、指标均值和中位数。 |
| `cell_eval_plus_metric_means.png` | 各分布指标 across groups 的均值。 |
| `cell_eval_plus_top_groups.png` | Energy distance 最大的一批 perturbation。 |

如果需要分析 `cytokine x cell_type` 层面的分布恢复，可直接运行通用脚本并改参数：

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python \
  /data/zyfeng/State/Script/compute_cell_eval_plus_distribution_metrics.py \
  --adata-pred /path/to/adata_pred.h5ad \
  --adata-real /path/to/adata_real.h5ad \
  --outdir /path/to/cell_eval_plus_by_cytokine_celltype \
  --pert-col cytokine \
  --control-pert PBS \
  --group-cols cytokine,cell_type \
  --pca-reference real_control \
  --n-pcs 50 \
  --max-cells-per-group 1000 \
  --seed 42
```

解释标准：

- `energy_distance_pca`、`mmd_rbf_pca` 和 `sliced_wasserstein_pca` 同时较低，说明整体分布接近。
- `covariance_corr_pca` 低，说明均值可能接近但细胞间变异结构没有恢复。
- `nn_mixing_fraction` 明显低于 0.5，说明 pred/real 在局部邻域中可分离，模型生成分布仍有系统偏差。
- `cluster_abundance_l1/js` 高，说明预测可能改变了扰动后细胞状态亚群比例。
- 该指标集应和标准 cell-eval 的 `pearson_delta`、DE overlap、discrimination score 联合解释，不能单独作为最终排名。

### 7.5 聚合方式

Parse-PBMC 的细胞数量极不均衡，不能把 cell 当独立重复。原因是一个任务中的 cell 数量差异可能来自 donor size、celltype abundance、cytokine response strength、filtering 和测序深度，而不是独立 biological replicate 数量。如果直接把所有 cell-level 或 condition-level 结果按细胞数加权平均，大 donor、大 celltype 或高丰度 cytokine 会主导总分，稀有但生物学重要的条件会被淹没。

因此正式 benchmark 推荐使用 **hierarchical macro aggregation**。最小评估单元定义为：

```text
condition = target context x cell_type x cytokine
```

其中：

- donor-context 任务中，`target context = donor`。
- celltype-context 任务中，`target context = cell_type`。
- 如果任务本身已经固定单个 target context，例如 Donor1 或 pDC，则仍然保留 condition 层级，方便按 cytokine 或 celltype 展开。

推荐聚合路径：

```text
per donor x celltype x cytokine
-> per cytokine macro average
-> per target context macro average
-> task-level macro average and CI
```

更具体地说，对于一个指标 `m`：

1. **Condition-level metric**

   对每个 `(target_context, cell_type, cytokine)` 先计算一次 cell-eval 或 Cell-Eval+ 指标。这个层级保留最细粒度的失败模式。

2. **Perturbation macro average**

   对同一个 cytokine 下的所有可评估 celltype/context 条件做不加权平均：

   ```text
   m_cytokine = mean(m_condition over available celltype/context conditions)
   ```

   目的：回答“这个 cytokine 整体预测得怎么样”，避免某个细胞数特别多的 celltype 主导 cytokine 结果。

3. **Context macro average**

   对同一个 target context 下的所有 cytokine/celltype 条件做不加权平均：

   ```text
   m_context = mean(m_condition over available cytokine/celltype conditions)
   ```

   目的：回答“这个 donor/celltype 作为 held-out context 时整体有多难”。

4. **Task-level macro average**

   对所有 target context 的 `m_context` 做不加权平均：

   ```text
   m_task = mean(m_context over target contexts)
   ```

   如果任务只有一个 target context，例如 Donor1 zero-shot，则 `m_task = m_context`，但仍建议报告 cytokine-level 和 condition-level 分布。

5. **Bootstrap 95% CI**

   bootstrap 的重采样单位不应是 cell，而应是 condition 或 target context。推荐两种版本同时给出：

   ```text
   condition-bootstrap CI: resample condition rows within a task
   context-bootstrap CI: resample target contexts, then aggregate
   ```

   对多 donor/celltype held-out 任务，context-bootstrap 更严格；对单 target context 任务，只能做 condition-bootstrap。

主表应同时报告以下列：

| 汇总项 | 含义 | 目的 |
|---|---|---|
| `condition_macro_mean` | 所有 condition 不加权平均 | 反映总体 condition 表现。 |
| `context_macro_mean` | 先按 target context 平均，再对 context 平均 | 防止大 donor 或大 celltype 主导。 |
| `cytokine_macro_mean` | 先按 cytokine 平均，再对 cytokine 平均 | 防止高细胞数 cytokine 主导。 |
| `median_condition` | condition-level 中位数 | 对极端失败条件更稳健。 |
| `worst_context` | 表现最差的 target context | 报告泛化短板。 |
| `worst_10pct_condition` | condition-level 最差 10% 平均 | 反映 tail failure。 |
| `bootstrap_ci_low/high` | 95% bootstrap CI | 反映估计不确定性。 |
| `n_conditions` | 有效 condition 数 | 判断结果覆盖度。 |
| `n_contexts` | 有效 target context 数 | 判断是否能做 context-bootstrap。 |

建议同时保存三类表：

```text
per_condition_metrics.csv
per_cytokine_metrics.csv
per_context_metrics.csv
task_summary_metrics.csv
```

其中 `task_summary_metrics.csv` 用于主报告，`per_condition_metrics.csv` 用于 failure analysis。

一个具体例子：

```text
Donor9, CD14 Mono, IFN-beta -> pearson_delta = 0.42
Donor9, CD4 Memory, IFN-beta -> pearson_delta = 0.31
Donor10, CD14 Mono, IFN-beta -> pearson_delta = 0.38
...
```

不能把这些值按每个 condition 的 cell 数加权平均，因为 CD14 Mono 的 cell 数远大于 MAIT 或 pDC。正确做法是先在 condition 层面得到每个组合的指标，再做 macro average。

推荐报告结构：

- 主文报告 `context_macro_mean` 和 `bootstrap 95% CI`。
- 补充表报告 `condition_macro_mean`、`cytokine_macro_mean` 和 `median_condition`。
- failure analysis 报告 `worst_context`、`worst_10pct_condition` 和最差的若干 `(context, celltype, cytokine)`。
- 对 Cell-Eval+ 分布指标也使用同样聚合逻辑，不能因为某个 perturbation 的细胞多就让它主导 Energy/MMD/Wasserstein 总分。

注意事项：

- 如果某个 condition 的 real 或 pred 细胞数低于阈值，例如 `<20` 或 `<50`，应标记为 `low_n` 并从主聚合中排除，但保留在 QC 表。
- 如果 cell-eval 因 DE genes 不足、NaN 或 scale check 失败，应标记为 `failed_eval`，不能静默删除。
- 不同模型比较时，必须使用相同的 condition inclusion rule，否则 macro average 不可比。
- 如果一个模型只在部分 context 上完成评估，主表必须标记为 `partial`，不能和完整模型直接排名。

## 8. Reporting Standard

正式报告每个任务至少包含：

| 内容 | 必需输出 |
|---|---|
| Split card | train/val/test context、support、coverage、hash。 |
| Data summary | 每个 donor/celltype/cytokine 细胞数、control 数、DE 强度。 |
| Training summary | loss 曲线、validation 曲线、训练速度、GPU/RAM、checkpoint policy。 |
| Main cell-eval table | overlap、precision、pearson_delta、mse、mae、discrimination。 |
| Baseline comparison | identity、additive perturbation delta、context mean。 |
| Stratified analysis | 按 donor/celltype/cytokine 分层。 |
| Difficulty analysis | cell count、real DE strength、PCA distance 与 performance 相关性。 |
| Failure analysis | NaN/Inf、过多 predicted DE、scale shift、cell-eval fail。 |
| Result status | Valid / Provisional / Diagnostic only。 |

# Part II. Execution SOP / Reproducibility Runbook

## 9. State SOP

### 9.1 环境

```bash
conda activate state_env
export TMPDIR=/data/zyfeng/State/tmp
export NUMBA_CACHE_DIR=/data/zyfeng/State/tmp/numba_cache
export MPLCONFIGDIR=/data/zyfeng/State/tmp/matplotlib_cache
export WANDB_MODE=disabled
mkdir -p "$TMPDIR" "$NUMBA_CACHE_DIR" "$MPLCONFIGDIR"
```

### 9.2 HVG-only 提取

脚本：

```text
/data/zyfeng/State/Script/extract_hvg_only_h5ad.py
/data/zyfeng/State/Script/run_extract_parse_pbmc_hvg_only.sh
```

运行：

```bash
cd /data/zyfeng/State/Script
bash run_extract_parse_pbmc_hvg_only.sh
```

输出：

```text
/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad
```

说明：`.obs` 保留全部列；`.X` 和 `.obsm['X_hvg']` 应尽量 hardlink 或等价，避免文件膨胀。

### 9.3 高内存排序

脚本：

```text
/data/zyfeng/State/Script/sort_h5ad_by_obs_columns_highmem_dense.py
```

Donor sorted：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/donor8_train1_val3_test_zeroshot
bash sort_h5ad_for_consecutive_highmem.sh
```

Celltype sorted：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/celltype13_train1_val4_test_zeroshot
bash sort_h5ad_for_consecutive_highmem.sh
```

排序完成后检查：

```text
/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/donor8_train1_val3_test_zeroshot/contiguity_validation_donor_cytokine.json
/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns_sorted/seed_42/celltype13_train1_val4_test_zeroshot/contiguity_validation_celltype_cytokine.json
```

### 9.4 State ST+HVG 四任务

脚本目录：

```text
/data/zyfeng/State/Script/env_files/Parse_PBMC_celltype_context
/data/zyfeng/State/Script/env_files/Parse_PBMC_donor_context
```

核心参数：

| 参数 | 设置 |
|---|---|
| `EMBED_KEY` | `X_hvg` |
| `OUTPUT_SPACE` | `gene` |
| `TRAIN_MAX_STEPS` | 80,000 |
| `TRAIN_BATCH_SIZE` | 32 |
| `CELL_SET_LEN` | 512 |
| `MODEL_HIDDEN_DIM` | 768 |
| encoder/decoder | 4/4 |
| attention heads | 12 |
| `CONTROL_PERT` | `PBS` |
| predict profile | `minimal` |

示例命令：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_celltype_context/zeroshot
CUDA_VISIBLE_DEVICES=3 nohup bash run_all.sh > run_all_gpu3.$(date +%Y%m%d_%H%M%S).log 2>&1 &

cd /data/zyfeng/State/Script/env_files/Parse_PBMC_donor_context/zeroshot
CUDA_VISIBLE_DEVICES=6 nohup bash run_all.sh > run_all_gpu6.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

### 9.5 State ST+SE

脚本目录：

```text
/data/zyfeng/State/Script/env_files/Parse_PBMC_ST_SE
```

流程：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_ST_SE
bash prepare_se_processed_data.sh
bash run_filter_se_h5ad_to_protein_genes.sh
bash run_sort_protein_h5ad_by_donor_cytokine.sh
```

Donor1 zero-shot sorted/consecutive：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_ST_SE/donor_context/zeroshot
CUDA_VISIBLE_DEVICES=1 nohup bash run_all_sorted.sh > run_all_st_se_donor_zeroshot.$(date +%Y%m%d_%H%M%S).log 2>&1 &
CUDA_VISIBLE_DEVICES=1 nohup bash run_predict_best_sorted.sh > predict_best_st_se_donor_zeroshot.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

核心参数：

| 参数 | 设置 |
|---|---|
| `EMBED_KEY` | `X_state` |
| `OUTPUT_SPACE` | `all` |
| input embedding dim | 2058 |
| output genes | 18,308 protein-coding genes |
| `TRAIN_BATCH_SIZE` | 16 |
| `CELL_SET_LEN` | 256 |
| `num_workers` | 4 |
| `USE_CONSECUTIVE_LOADING` | true |

### 9.6 新 context zero-shot sorted/consecutive 100k

Donor：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/donor8_train1_val3_test_zeroshot
CUDA_VISIBLE_DEVICES=0 nohup bash run_train_predict_minimal_sorted_consecutive.sh \
  > run_train_predict_minimal_sorted_consecutive_100k_nopseudobulk_gpu0.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Celltype：

```bash
cd /data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42/celltype13_train1_val4_test_zeroshot
CUDA_VISIBLE_DEVICES=2 nohup bash run_train_predict_minimal_sorted_consecutive.sh \
  > run_train_predict_minimal_sorted_consecutive_100k_nopseudobulk_gpu2.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

关键参数：

| 参数 | 设置 | 目的 |
|---|---|---|
| `USE_CONSECUTIVE_LOADING=true` | 开启 | 配合排序 h5ad 加速 I/O。 |
| `DATA_NUM_WORKERS=16` | 多 worker | 增加读取吞吐。 |
| `TRAIN_MAX_STEPS=100000` | 更充分训练 | 40k 附近仍可能未完全收敛。 |
| `TRAIN_BATCH_SIZE=16` | 控制资源 | 大数据任务更稳。 |
| `CELL_SET_LEN=256` | 降低 batch 成本 | 提升吞吐，减少内存压力。 |
| `VAL_SUBSAMPLE_FRACTION=0.02` | 降低 validation 成本 | 避免 val 太大拖慢训练。 |
| `PREDICT_PSEUDOBULK=0` | 关闭 | 让 DE-level cell-eval 正常计算。 |
| `PREDICT_SKIP_ADATAS=1` | 开启 | 只需 CSV 指标时节省空间。 |

## 10. CellFlow SOP

### 10.1 环境

```bash
conda activate cellflow
export TMPDIR=/data/zyfeng/CellFlow/tmp
export MPLCONFIGDIR=/data/zyfeng/CellFlow/tmp/matplotlib_cache
mkdir -p "$TMPDIR" "$MPLCONFIGDIR"
```

### 10.2 State-matched CellFlow

脚本：

```text
/data/zyfeng/CellFlow/Script/state_matched/run_parse_pbmc_cellflow_state_matched.py
/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_state_hvg_official_embeddings
```

数据：

```text
/data/zyfeng/CellFlow/Parse_PBMC/state_hvg_cellflow_embeddings/pbmc_state_hvg_cellflow_embeddings.h5ad
```

典型参数：

| 参数 | 设置 |
|---|---|
| sample representation | `X_pca` |
| PCA | 100 PCs |
| expression space | State HVG 2000 |
| cytokine embedding | `esm2_embeddings` |
| donor embedding | `donor_embeddings` |
| celltype embedding | `cell_type_onehot` |
| batch size | 256 |
| iterations | 50,000 |
| validation profile | `filtered_subsample` |
| cell-eval | minimal |

注意：CellFlow 按原流程通常在低维 latent/PCA 中训练，再反投影回 gene expression 做 cell-eval。这不违背 CellFlow 思路，但会引入 reconstruction 和 scale calibration 问题。因此正式比较必须同时检查 pred/real h5ad 大小、gene order、表达范围和 predicted DE gene count。

### 10.3 CellFlow original-condition

脚本：

```text
/data/zyfeng/CellFlow/Script/pbmc_original_condition/run_pbmc_original_condition.py
/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_original_condition
```

数据：

```text
/data/zyfeng/CellFlow/Parse_PBMC/offical_dataset/pbmc_parse.h5ad
```

用途：对照 CellFlow 文章/官方 PBMC cytokine 任务的处理方式。它不直接等价于 State 四任务，因为 split、target cytokine、seen donor 和 official preprocessing 不同。

### 10.4 CellFlow 临时目录

CellFlow 中间缓存较大：

```text
/data/zyfeng/CellFlow/tmp
```

可删除条件：

- 对应 run 已完成并保存最终 `trained_CellFlow.pkl`、prediction/cell-eval 输出。
- 不需要复用 cache 继续 predict-only。
- 删除前记录 cache 对应任务路径。

不建议在任务运行中删除。

# Part III. Current Provisional Results

## 11. 已完成任务矩阵

### 11.1 核心四任务

结果表：

```text
/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723/integrated_metrics_wide.csv
/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723/integrated_metrics_long.csv
```

图：

![integrated metrics](assets/parse_pbmc_integrated_report_20260723/integrated_selected_metric_grid.png)

不含 CellFlow 图：

![integrated no cellflow](assets/parse_pbmc_integrated_report_20260723/integrated_selected_metric_grid_no_cellflow.png)

关键结果：

| 任务 | 模型 | overlap | precision | pearson_delta | 解读 |
|---|---|---:|---:|---:|---|
| celltype few-shot pDC | State ST+HVG | 0.062 | 0.098 | 0.513 | State 明显优于 CellFlow，但绝对 DE recovery 不高。 |
| celltype few-shot pDC | CellFlow | 0.015 | 0.036 | 0.150 | 当前 state-matched CellFlow 表现弱，状态 provisional。 |
| celltype zero-shot pDC | State ST+HVG | 0.041 | 0.071 | 0.354 | zero-shot celltype 难度高。 |
| celltype zero-shot pDC | CellFlow | 0.017 | 0.038 | 0.158 | 仍低于 State。 |
| donor few-shot Donor1 | State ST+HVG | 0.576 | 0.570 | 0.764 | donor few-shot 最强，说明 donor 内 support 很有帮助。 |
| donor few-shot Donor1 | CellFlow | 0.334 | 0.415 | 0.316 | overlap/precision 有一定恢复，delta correlation 弱。 |
| donor zero-shot Donor1 | State ST+HVG | 0.488 | 0.515 | 0.372 | donor zero-shot 可预测但 delta correlation 中等。 |
| donor zero-shot Donor1 | State ST+SE | 0.550 | 0.552 | 0.487 | Native protein-coding gene-space 结果，显示完整 ST+SE pipeline 有改善信号，但不等同于同 2,000 HVG 空间的严格公平比较。 |
| donor zero-shot Donor1 | CellFlow | 0.417 | 0.419 | 0.205 | DE overlap 可比较，但 delta direction 弱。 |

当前结论应写为：在当前 Parse-PBMC 实现和评估口径下，State ST+HVG 是最稳定的主模型；ST+SE 在 donor zero-shot 的 native protein-coding gene-space evaluation 中有改善信号，说明 SE foundation representation + decoder 的完整配置值得保留和扩展；但该结果不应被表述为“在完全相同 2,000 HVG gene space 下 ST+SE 已严格优于 ST+HVG”。CellFlow 结果目前也不能作为最终负面结论。

### 11.2 新 donor/celltype zero-shot 任务

报告：

```text
/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_sorted_consecutive_100k/parse_pbmc_context_zeroshot_sorted_consecutive_summary_zh.md
```

训练图：

![donor training](assets/parse_pbmc_context_zeroshot_sorted_consecutive_100k/donor8_train1_val3_test/donor8_train1_val3_test_training_loss_speed.png)

![celltype training](assets/parse_pbmc_context_zeroshot_sorted_consecutive_100k/celltype13_train1_val4_test/celltype13_train1_val4_test_training_loss_speed.png)

Cell-eval 图：

![new context combined](assets/parse_pbmc_context_zeroshot_sorted_consecutive_100k/combined_cell_eval_metric_grid.png)

关键训练结果：

| task | final train loss | min train loss | final val loss | min val loss | median batches/s |
|---|---:|---:|---:|---:|---:|
| donor8_train1_val3_test | 0.0658 | 0.0527 | 0.5816 | 0.5497 | 12.44 |
| celltype13_train1_val4_test | 0.0524 | 0.0496 | 1.1442 | 1.0895 | 11.88 |

关键 cell-eval：

| target | task | overlap | precision | pearson_delta | mse | mae | discrimination_l1 |
|---|---|---:|---:|---:|---:|---:|---:|
| Donor10 | donor | 0.295 | 0.357 | 0.488 | 0.000919 | 0.0152 | 0.890 |
| Donor11 | donor | 0.343 | 0.381 | 0.521 | 0.000858 | 0.0150 | 0.836 |
| Donor12 | donor | 0.347 | 0.394 | 0.509 | 0.000724 | 0.0139 | 0.833 |
| MAIT | celltype | 0.184 | 0.220 | 0.584 | 0.00106 | 0.0138 | 0.993 |
| pDC | celltype | 0.043 | 0.078 | 0.249 | 0.00967 | 0.0421 | 0.726 |
| Plasmablast | celltype | 0.023 | 0.027 | 0.124 | 0.01798 | 0.0518 | 0.658 |
| HSPC | celltype | 0.013 | 0.023 | 0.117 | 0.01461 | 0.0515 | 0.764 |

解释：donor 三个 test donors 的表现比较接近；celltype 之间差异大。结合 PCA centroid 距离和 celltype-level perturbation analysis，MAIT 更接近训练分布且响应结构较容易恢复，HSPC/pDC/Plasmablast 更像表达状态 OOD。

### 11.3 Celltype 差异来源分析

目录：

```text
/data/zyfeng/State/results/summary/parse_pbmc_celltype_zeroshot_variation
```

图：

![celltype factors](assets/parse_pbmc_celltype_zeroshot_variation/celltype_level_factors_and_metrics.png)

![de strength vs performance](assets/parse_pbmc_celltype_zeroshot_variation/perturbation_level_de_strength_vs_performance.png)

关键文件：

```text
/data/zyfeng/State/results/summary/parse_pbmc_celltype_zeroshot_variation/celltype_perturbation_metrics_long.csv
/data/zyfeng/State/results/summary/parse_pbmc_celltype_zeroshot_variation/celltype_level_spearman_correlations.csv
/data/zyfeng/State/results/summary/parse_pbmc_celltype_zeroshot_variation/celltype_variation_diagnosis_zh.md
```

当前解释框架：

| 因素 | 对结果的可能影响 |
|---|---|
| celltype basal expression distance | 表达状态越远，zero-shot 越难。PCA 显示 celltype 是主要变异来源。 |
| 真实 DE 强度 | `de_nsig_counts_real` 和 effect size 影响 overlap/precision 上限。 |
| 细胞数 | 细胞数少会增加真实 DE 和 cell-eval 的噪声，但不是唯一原因。 |
| control cell 支持 | State 可以看到 target control，但 target control 只能给 basal state，不能给 cytokine-specific response。 |
| cytokine response heterogeneity | 同一 cytokine 在不同 celltype 中 effect 方向和幅度可能不同。 |

### 11.4 Donor-cytokine coverage

State-only 报告：

```text
/data/zyfeng/State/results/summary/parse_pbmc_donor_cytokine_coverage_state/parse_pbmc_donor_cytokine_coverage_state_summary_zh.md
```

State vs CellFlow 报告：

```text
/data/zyfeng/State/results/summary/parse_pbmc_donor_cytokine_coverage_state_cellflow/parse_pbmc_donor_cytokine_coverage_state_cellflow_comparison_zh.md
```

State k1/k2/k4/k8 midrun 对比：

```text
/data/zyfeng/State/results/summary/parse_pbmc_donor_cytokine_coverage_k1_k2_k4_k8_midrun/parse_pbmc_donor_cytokine_coverage_k1_k2_k4_k8_midrun_summary_zh.md
```

图：

![coverage grid](assets/parse_pbmc_donor_cytokine_coverage_state_cellflow/state_cellflow_metric_comparison_grid.png)

![coverage advantage](assets/parse_pbmc_donor_cytokine_coverage_state_cellflow/state_vs_cellflow_directional_advantage_heatmap.png)

State k1/k2/k4/k8 阶段性图：

![state coverage k grid](assets/parse_pbmc_donor_cytokine_coverage_k1_k2_k4_k8_midrun/k1_k2_k4_k8_selected_metrics_grid.png)

![state coverage k trend](assets/parse_pbmc_donor_cytokine_coverage_k1_k2_k4_k8_midrun/k1_k2_k4_k8_directional_trend_heatmap.png)

当前 State coverage 关键值：

| 模型 | k | checkpoint | loader | 状态 | 平均 pearson_delta | 平均 precision | 平均 overlap | 平均 MAE | 平均 MSE |
|---|---:|---|---|---|---:|---:|---:|---:|---:|
| State ST+HVG | 1 | best | unsorted / non-consecutive | 完成 | 0.418 | 0.346 | 0.318 | 0.0094 | 0.00067 |
| State ST+HVG | 2 | last | unsorted / non-consecutive | 中断后评估 | 0.396 | 0.345 | 0.316 | 0.0131 | 0.00116 |
| State ST+HVG | 4 | midrun best | sorted + consecutive | 阶段性 | 0.414 | 0.359 | 0.306 | 0.0223 | 0.00181 |
| State ST+HVG | 8 | midrun best | sorted + consecutive | 阶段性 | 0.505 | 0.363 | 0.320 | 0.0175 | 0.00114 |

当前 State vs CellFlow 已整理关键值：

| 模型 | k | checkpoint | 状态 | 平均 pearson_delta | 平均 precision | 平均 overlap |
|---|---:|---|---|---:|---:|---:|
| State ST+HVG | 1 | best | 完成 | 0.418 | 0.346 | 0.318 |
| State ST+HVG | 2 | last | 完成 | 0.396 | 0.345 | 0.316 |
| CellFlow PCA | 4 | trained_CellFlow.pkl | 完成 | 0.190 | 0.278 | 0.210 |

当前解释：

- k8 midrun 在 `pearson_delta`、`precision_at_N` 和 `discrimination_score_l1` 上已经优于 k1/k2，说明更多 visible donor coverage 可能有助于 unseen cytokine 在 new donor 上的方向性泛化。
- `overlap_at_N` 在 k1/k2/k4/k8 之间差距很小，不呈严格单调提升。DE top gene overlap 可能更受具体 cytokine、celltype composition 和真实 DE gene 数影响。
- `mae/mse` 在 k4/k8 上高于 k1/k2，和训练曲线里 sorted consecutive run 的较高 `val_loss` 是一致的。也就是说，排序数据虽然显著提高训练速度，但当前阶段 value-level reconstruction 还没有达到未排序 k1/k2 的水平。
- 这不一定说明 sorted consecutive 本身损害最终性能；更可能的解释是 k4/k8 仍是 midrun checkpoint，且连续采样改变了 batch 随机性，可能需要更多 batch 或更长训练步数才能降低 loss。
- 因此当前结论应写成：sorted consecutive 是必要的工程加速路径，但必须固定 loader strategy、checkpoint policy 和 max steps 后，才能正式解释 k scaling。现阶段 k4/k8 的 cell-eval 可以用于判断“是否值得继续训练”，不能作为最终 scaling curve。
- State vs CellFlow 结果提示 State 在 delta correlation 上更强，CellFlow 在部分 DE overlap/precision 上进入可比较范围。但因为 k、checkpoint、loader 和模型流程均不统一，不能解释为正式 State-vs-CellFlow k scaling 曲线。

### 11.5 Perturbation difficulty

目录：

```text
/data/zyfeng/State/results/summary/parse_pbmc_perturbation_difficulty
```

图：

![donor zero-shot difficulty](assets/parse_pbmc_perturbation_difficulty/donor_zeroshot_Donor1_difficulty_vs_state_metrics.png)

![celltype zero-shot difficulty](assets/parse_pbmc_perturbation_difficulty/celltype_zeroshot_pDC_difficulty_vs_state_metrics.png)

关键文件：

```text
/data/zyfeng/State/results/summary/parse_pbmc_perturbation_difficulty/perturbation_difficulty_all_tasks.csv
/data/zyfeng/State/results/summary/parse_pbmc_perturbation_difficulty/top_abs_correlations.csv
/data/zyfeng/State/results/summary/parse_pbmc_perturbation_difficulty/perturbation_difficulty_report_zh.md
```

主要启发：perturbation 自身的真实 DE 强度、显著 DE 数量、delta magnitude 和模型表现相关。细胞数影响估计稳定性，但不能单独解释所有表现差异。

## 12. 讨论与 Benchmark 设计建议

### 12.1 当前可靠结论

1. Parse-PBMC 中 celltype 是远强于 donor 的全局表达结构来源。
2. donor zero-shot 和 celltype zero-shot 难度不能直接类比，celltype held-out 更接近 expression-state OOD。
3. State ST+HVG 在当前四任务和新多 context zero-shot 中表现稳定。
4. ST+SE 在 Donor1 zero-shot 的 native protein-coding gene-space evaluation 上有改善信号；它代表完整 State ST+SE pipeline 的原生性能，而不是同 2,000 HVG 空间的纯公平 ablation。
5. CellFlow 不能只用当前 state-matched 四任务结果定性为失败；需要补齐 official-condition、official embeddings、统一 gene-space 和分布指标。
6. 对大规模 h5ad，排序和 `USE_CONSECUTIVE_LOADING=true` 是训练可用性的关键，不只是工程细节。
7. sorted consecutive 明显提升 wall-clock speed，但当前 k4/k8 midrun 的 `mae/mse` 和 `val_loss` 高于未排序 k1/k2，提示其可能需要更多 training batches 或更长步数才能达到同等 value-level loss；这一点应作为 loader strategy 的实验条件记录。

### 12.2 当前主要风险

| 风险 | 影响 | 处理 |
|---|---|---|
| 只保存 TOML，缺少 cell-level manifest | 其它模型复用 split 时可能不一致。 | 补 manifest、hash 和 role。 |
| checkpoint policy 不统一 | coverage 曲线不可正式解释。 | 固定 best-val 或 final checkpoint。 |
| loader strategy 不统一 | sorted/consecutive 与 unsorted/random 的 loss 和收敛速度不能直接比较。 | 正式 scaling curve 固定同一 loader；若必须混用，报告中单独标记并避免过度解释 val loss。 |
| CellFlow latent-to-gene 反投影未完全校准 | cell-eval 可能惩罚输出 scale，而不是模型 distribution 能力。 | 加分布指标和 scale diagnostics。 |
| test 多次用于 debug | 可能形成隐性调参。 | 标记 provisional，冻结后重新评估一次。 |
| PCA 诊断可能包含 test perturbed cells | 不能用于模型选择。 | 正式 OOD distance 用 visible-only PCA。 |
| celltype cell count 不均衡 | macro 结果可能被大类主导。 | 使用 context-macro 和 bootstrap CI。 |

### 12.3 真实临床数据应用：新靶点和药物组合发现

Parse-PBMC 当前 benchmark 的核心问题是：

```text
Donor PBS cells + cytokine
-> cytokine-treated cells
```

真实临床场景更接近：

```text
患者疾病细胞状态
+ 靶点抑制/激活或药物干预
-> 治疗后、缓解或 responder-like 细胞状态
```

因此，临床版 virtual-cell benchmark 不应只问“模型能否预测表达矩阵”，而应问：

```text
模型能否预测某个靶点、药物或组合
是否把患者疾病细胞状态推向缓解状态，
同时避免损伤健康细胞和非目标细胞。
```

这和 Parse-PBMC 的差别在于，临床任务需要同时整合五类证据：

| 证据类型 | 作用 |
|---|---|
| 疾病单细胞图谱 | 定义 disease state、致病细胞状态和健康/缓解 reference。 |
| 真实治疗前后数据 | 检验模型是否能重建已知治疗的真实响应。 |
| 扰动数据 | 提供药物、CRISPR、细胞因子、组合、剂量和时间的可学习 perturbation effect。 |
| 人类遗传学和靶点证据 | 区分 disease-associated gene 和更可能具有因果/可治疗价值的 target。 |
| 患者级独立验证 | 防止随机按 cell 划分造成患者信息泄漏。 |

一个基因只是 disease DEG 并不等于可治疗靶点。更可靠的靶点优先级应来自：

```text
disease association
+ human genetics / eQTL / GWAS
+ cell-type specificity
+ perturbation reversibility
+ treatment response consistency
+ safety / off-target burden
```

#### 12.3.1 优先疾病方向

从当前 Parse-PBMC 的技术积累出发，最自然的临床拓展顺序是：

```text
IBD
-> psoriasis
-> atopic dermatitis
-> SLE
-> AD / PD
```

自身免疫和炎症类疾病应优先于 CNS 的原因不是临床价值更高，而是 benchmark 闭环更容易建立：

| 疾病方向 | 技术可行性 | 主要原因 |
|---|---|---|
| IBD | 最高 | 有肠道组织、外周免疫、治疗前后纵向样本、responder/non-responder 和明确抗 TNF 等药物干预。 |
| 银屑病 | 高 | 皮肤活检可及，IL-23/IL-17/TNF 轴明确，已有治疗前后单细胞数据和 tissue-resident memory 相关发现。 |
| 特应性皮炎 | 高 | 皮肤和免疫轴明确，IL-4/IL-13/JAK 等治疗机制清晰，适合测试炎症抑制与屏障修复。 |
| SLE | 中等偏高 | 临床价值高，但患者异质性、多器官累及、激素和伴随治疗混杂强，需要 PBMC + 肾/皮肤等组织联合建模。 |
| AD/PD | 中等偏低 | 人脑临床纵向治疗前后样本难得，更多依赖尸检图谱、iPSC、类器官和动物/体外扰动桥接。 |

#### 12.3.2 推荐第一个落地任务：IBD 抗 TNF 治疗重建

最适合作为临床示范项目的是 IBD 抗 TNF 治疗前后重建：

```text
输入：
治疗前患者肠黏膜单细胞状态
+ adalimumab / infliximab / anti-TNF perturbation

输出：
预测治疗后细胞状态

验证：
真实治疗后样本
+ responder / non-responder
+ histology / clinical score
```

这个任务有三个优点：

1. 患者级纵向数据可以直接验证模型是否预测真实治疗响应。
2. 肠道数据同时包含免疫、上皮、基质细胞，可以检查炎症抑制和组织修复是否同时发生。
3. 后续可以自然扩展到新靶点、新药物和组合治疗排序。

临床任务的 split 必须按 patient，而不是按 cell：

| 任务 | train | validation | test | 目的 |
|---|---|---|---|---|
| leave-patient-out response | 其它患者治疗前后 | 独立患者 | 新患者治疗前后 | 测试新患者泛化。 |
| leave-site-out | 部分中心 | 一个中心 | 新中心 | 测试跨中心鲁棒性。 |
| leave-treatment-out | 已见药物 | 一个药物 | 新药物 | 测试药物外推。 |
| leave-target-out | 已见 target | 一个 target | 新 target | 测试靶点外推。 |
| combination holdout | 单药和部分组合 | 部分组合 | 未见组合 | 测试组合预测。 |

#### 12.3.3 自免炎症疾病中的模型问题

自免炎症类疾病中，目标不是把所有细胞简单推向 healthy reference，而是更精细地判断：

```text
致病炎症程序是否被抑制
+ tissue repair 是否恢复
+ 正常免疫功能是否保留
+ 非目标细胞是否受到过强扰动
```

可优先关注的 biological readout：

| 疾病 | 关键细胞/通路 | 模型应检验的问题 |
|---|---|---|
| IBD | T cell、myeloid、上皮、成纤维细胞、TNF/IL-23/IL-1/IFN axis | 是否降低炎症并恢复 epithelial repair，而不是只做广泛免疫抑制。 |
| 银屑病 | Th17/IL-23/IL-17 axis、角质形成细胞、成纤维细胞、resident memory T cells | 是否消退 lesional program，并识别 residual disease memory。 |
| 特应性皮炎 | Th2、IL-4/IL-13、JAK-STAT、屏障功能相关 keratinocyte state | 是否同时恢复皮肤屏障和降低炎症。 |
| SLE | IFN-high PBMC、B cell/plasmablast、T cell、monocyte、肾/皮肤组织 | 是否区分 IFN-high/low 和器官特异响应，避免被激素/伴随治疗混杂主导。 |

组合治疗的候选逻辑不应只是挑两个 reversal score 最高的药物。更合理的组合思路是：

```text
炎症驱动轴抑制
+
组织修复 / 免疫耐受恢复
```

例如 IBD 中可以测试：

```text
anti-TNF / IL-23 / JAK axis
+
epithelial repair / fibrosis modulation / regulatory immune program
```

评价时需要区分 transcriptomic additivity、非加和 pathway rescue、细胞状态协同、毒性叠加和临床 phenotype synergy。

#### 12.3.4 CNS 疾病应采用患者图谱和实验模型桥接

AD/PD 与 IBD、皮肤炎症疾病不同。临床人脑组织多来自尸检，难以获得同一患者活脑组织的治疗前后纵向单细胞数据。因此 CNS 不适合直接照搬 Parse-PBMC 的设计。

更合理的路线是：

```text
人类 AD/PD 单核和空间图谱
-> 定义疾病细胞状态、脑区和疾病阶段
-> 患者来源 iPSC 神经元 / 微胶质 / 星形胶质细胞
-> 类器官或共培养扰动实验
-> virtual-cell 模型训练
-> 映射回人类患者疾病图谱验证
```

CNS 任务应重点关注：

| 维度 | 原因 |
|---|---|
| 微胶质和星形胶质炎症状态 | CNS 炎症和神经退行性疾病密切相关。 |
| 脆弱神经元亚型 | AD/PD 的关键 readout 不是所有细胞平均状态，而是特定神经元保护。 |
| 脑区特异性 | 不同脑区病理阶段和细胞组成差异强。 |
| composition confounding | 神经元死亡会改变细胞比例，不能误判为表达 rescue。 |
| BBB 可达性 | CNS 药物预测必须考虑血脑屏障和暴露。 |
| 人-模型系统差异 | iPSC/类器官和成人人脑状态存在 domain gap。 |

因此 CNS 第一阶段不应承诺“直接预测患者治疗结局”，更合理的目标是：

```text
预测哪些靶点或药物
能在患者相关 iPSC / 类器官系统中
逆转与人脑疾病图谱一致的细胞状态。
```

#### 12.3.5 临床版评价指标

当前 cell-eval 和 Cell-Eval+ 可以作为基础，但临床 drug/target discovery 还需要增加治疗相关指标。

| 层级 | 指标 | 目的 |
|---|---|---|
| 分子逆转 | disease-signature reversal、pathway NES recovery、TF activity recovery | 判断疾病程序是否被纠正。 |
| 细胞特异性 | pathogenic-cell rescue、normal-cell perturbation burden、off-target cell-state score | 判断是否只影响目标致病细胞，而不是广泛扰动正常细胞。 |
| 分布恢复 | Energy distance、MMD、Wasserstein、nearest-neighbor mixing | 判断 predicted treatment 是否进入真实治疗后分布。 |
| 患者稳健性 | patient-macro mean、worst-patient、responder/non-responder stratification、bootstrap CI | 判断是否跨患者稳定，而不是少数患者驱动。 |
| 临床效用 | clinical-score correlation、histology improvement correlation、known-treatment ranking | 判断预测是否和真实临床改善一致。 |
| 安全性 | healthy-cell damage、stress/apoptosis signature、immune over-suppression、CNS BBB/drug exposure | 防止把“强扰动”误判为“有效治疗”。 |

候选靶点/药物最终不建议压缩成单一分数，而应采用多目标排序或 Pareto front：

```text
疗效高
+ 细胞选择性强
+ 跨患者稳健
+ 安全性好
+ 可成药性强
+ 预测不确定性低
```

#### 12.3.6 推荐项目路线

| 阶段 | 任务 | 目的 |
|---|---|---|
| 1 | IBD anti-TNF treatment-response reconstruction | 验证模型能否重建真实纵向治疗响应。 |
| 2 | IBD 新靶点/药物重定位 | 结合 GWAS/eQTL、Open Targets、CMap/ChEMBL 和 virtual-cell 预测排序候选。 |
| 3 | 银屑病和特应性皮炎跨疾病验证 | 测试共享炎症轴和疾病特异细胞状态能否被区分。 |
| 4 | SLE 多器官和患者分层 | 测试 IFN-high/low、器官特异响应和治疗混杂控制。 |
| 5 | AD/PD 患者图谱到 iPSC/类器官桥接 | 建立 CNS 药物预测的可验证实验闭环。 |

这一部分的核心定位应写为：

```text
建立面向患者特异性治疗发现的临床 virtual-cell benchmark，
将疾病单细胞图谱、人类遗传学、实验扰动数据
和真实纵向治疗响应统一起来，
评价模型能否发现具有细胞特异性、跨患者稳健性
和安全选择性的靶点、药物及组合。
```

### 12.4 推荐的下一阶段 benchmark

优先级：

1. 补 `ID sanity check`，确认 State 和 CellFlow 在低难度任务中都能达到合理上限。
2. 为四任务和新多 context 任务补正式 cell-level manifest 和 hash。
3. 固定 checkpoint policy，等待或重跑当前 coverage k4/k8 final checkpoint；目前 k1/k2/k4/k8 仍标记为 provisional。
4. 补 CellFlow coverage k1/k2/k8，并尽量统一 loader、PCA、checkpoint policy 和 cell-eval 口径。
5. 为 CellFlow 加入 distribution-level metrics，不只看 gene-level cell-eval。
6. 将 ST+SE 扩展到 celltype zero-shot 和多 context zero-shot，但需要先评估计算成本。
7. 新增 global cytokine holdout，单独测试 perturbation embedding 的外推能力。

# Appendix A. 核心路径索引

| 内容 | 路径 |
|---|---|
| 本 protocol | `/data/zyfeng/State/results/summary/parse_pbmc_protocol_20260730/parse_pbmc_virtual_cell_protocol_zh.md` |
| PDF | `/data/zyfeng/State/results/summary/parse_pbmc_protocol_20260730/parse_pbmc_virtual_cell_protocol_zh.pdf` |
| State 论文协议整理 | `/data/zyfeng/State/md_files/state_repro_protocol.md` |
| 四任务综合报告 | `/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723/parse_pbmc_integrated_summary_report_zh.md` |
| 四任务 slides 大纲 | `/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723/parse_pbmc_integrated_slides_outline_zh.md` |
| 新 context zero-shot 报告 | `/data/zyfeng/State/results/summary/parse_pbmc_context_zeroshot_sorted_consecutive_100k/parse_pbmc_context_zeroshot_sorted_consecutive_summary_zh.md` |
| donor-cytokine coverage State k1/k2/k4/k8 midrun | `/data/zyfeng/State/results/summary/parse_pbmc_donor_cytokine_coverage_k1_k2_k4_k8_midrun/parse_pbmc_donor_cytokine_coverage_k1_k2_k4_k8_midrun_summary_zh.md` |
| donor-cytokine coverage State vs CellFlow | `/data/zyfeng/State/results/summary/parse_pbmc_donor_cytokine_coverage_state_cellflow/parse_pbmc_donor_cytokine_coverage_state_cellflow_comparison_zh.md` |
| celltype variation 诊断 | `/data/zyfeng/State/results/summary/parse_pbmc_celltype_zeroshot_variation/celltype_variation_diagnosis_zh.md` |
| PCA 诊断 | `/data/zyfeng/State/results/summary/parse_pbmc_pca_donor_celltype/pca_interpretation_zh.md` |
| perturbation difficulty | `/data/zyfeng/State/results/summary/parse_pbmc_perturbation_difficulty/perturbation_difficulty_report_zh.md` |

# Appendix B. 关键脚本索引

| 功能 | 脚本/目录 |
|---|---|
| HVG-only 提取 | `/data/zyfeng/State/Script/extract_hvg_only_h5ad.py` |
| HVG-only 运行脚本 | `/data/zyfeng/State/Script/run_extract_parse_pbmc_hvg_only.sh` |
| 高内存排序 | `/data/zyfeng/State/Script/sort_h5ad_by_obs_columns_highmem_dense.py` |
| State 四任务 | `/data/zyfeng/State/Script/env_files/Parse_PBMC_celltype_context`, `/data/zyfeng/State/Script/env_files/Parse_PBMC_donor_context` |
| State ST+SE | `/data/zyfeng/State/Script/env_files/Parse_PBMC_ST_SE` |
| 新 context zero-shot | `/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns/seed_42` |
| State donor-cytokine coverage | `/data/zyfeng/State/Script/env_files/Parse_PBMC_donor_cytokine_coverage/global/seed_42` |
| CellFlow state-matched | `/data/zyfeng/CellFlow/Script/state_matched/run_parse_pbmc_cellflow_state_matched.py` |
| CellFlow official-condition | `/data/zyfeng/CellFlow/Script/pbmc_original_condition/run_pbmc_original_condition.py` |
| CellFlow donor-cytokine coverage | `/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_donor_cytokine_coverage/global/seed_42` |

# Appendix C. PDF 导出说明

当前 PDF 已存在：

```text
/data/zyfeng/State/results/summary/parse_pbmc_protocol_20260730/parse_pbmc_virtual_cell_protocol_zh.pdf
```

已知限制：

- Markdown 表格较宽时 PDF 可能换行不佳。
- 图片在 PDF 中可能偏小。
- 中文和英文混排可能出现间距不稳定。
- 当前导出不一定有目录、页眉页脚和图表编号。

若后续用于正式汇报，建议采用 Quarto 或 Pandoc 模板导出：

```text
Markdown -> DOCX -> 人工微调 -> PDF
```

或者维护一份 slides/report 专用版本，把宽表格拆成图片或附录表。

# Appendix D. 与 State 论文协议的对应关系

参考文件：

```text
/data/zyfeng/State/md_files/state_repro_protocol.md
```

State 论文复现协议给当前 Parse-PBMC benchmark 的主要借鉴：

| 论文式协议 | 当前 Parse-PBMC 对应 |
|---|---|
| In-distribution sanity check | 尚未补，建议先做 smoke test。 |
| Few-shot context generalization | pDC/Donor1 alpha=0.3 已完成。 |
| Zero-shot context generalization | pDC/Donor1 和多 donor/celltype 已完成。 |
| Held-out donor/tissue/source | donor zero-shot 和 donor8/1/3 任务。 |
| Perturbation holdout | global cytokine holdout 尚未做。 |
| Embedding intrinsic evaluation | 可用于 SE embedding 或 cytokine embedding probe。 |
| Drug/perturbation similarity | 可扩展到 cytokine effect profile similarity。 |

正式 benchmark 应把这些协议拆成独立 task family，而不是混在同一总分里。
