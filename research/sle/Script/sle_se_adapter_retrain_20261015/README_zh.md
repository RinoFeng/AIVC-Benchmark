# 原始SE + 显式diagonal适配 + Healthy辅助State重训

日期：2026-10-15。正式全支持类型实验，不是六类型/低步数pilot。现有scANVI三分支结果完全保留。

## 要回答的问题

在同一个冻结原始SE空间、同一原规模State主干、相同Healthy辅助训练下，显式位置/尺度adapter是否带来超过不适配的改进。不是scANVI mapping；不能把本次结果与scANVI的不同latent绝对loss直接排名。

## 两个配对分支

- `diagonal`：只变换SLE的前2048维biological SE latent，后10维dataset embedding原样保留；Parse不变。
- `unadapted`：同一个SE、同一个State训练合同与Healthy集合，不施加adapter。
- 同一随机种子42、150,000步、8层、隐藏768、12头、集合512、microbatch8×累积4、有效batch32。从头训练State；SE全程冻结。
- 使用原SE2058维输入和输出，原State `output_space=all` 残差结构；关闭gene decoder监督，直接优化latent energy，输出保持有符号。**这是原SE表征的latent-only State重训，不是原版含gene decoder损失的完整ST+SE复刻。** 不使用scANVI检查点，不套用128维adapter，不把latent排名当作表达基因排名。
- 维持原SE数值坐标，不再次逐维标准化；排名仅使用前2048维，排除10维dataset code。两条新分支可以配对比较，不能以其loss大小和scANVI128维直接判优。

## Adapter拟合与数据隔离

沿用diagonal方法和预先固定强度，而非原6类参数：

```
s = clip(sd_Parse / sd_SLE, 0.5, 2)
z' = z + 0.25 * [(mu_Parse - mu_SLE) + (z-mu_SLE)*(s-1)]
```

按细胞类型计算每个donor的均值和二阶矩，再对donor等权。不设置拟合细胞上限。

- Parse目标：只使用State训练8 donors的PBS；Donor1验证、Donor3/4/6测试均不参与adapter拟合。
- 源：沿用三分支reference_eligible身份合同内的C2 Healthy，共22 donors；不是沿用旧C2-only的12 donor子集。所有C4身份全局排除。
- Healthy辅助：同一合同内C1–C3、55 donor身份、255,074个支持类型细胞；不含Managed/Flare。
- 支持标准：两域均至少3 donor且20 cells；本次14类全部支持。Plasmablast只有98个C2拟合细胞，标为低支持，不能将其与大群可靠性等同。
- Parse全部9,697,974行保留原排序；训练仍只用原8 donors。没有将所有9.7M行都当训练细胞。
- 维数检查、小样本前向反向检查只属于工程检查，不是正式生物实验。
- scientific gate尚未证明通过；此轮为明确保留风险的正式规模敏感性训练，而非宣布可用于靶点发现。

## IO与资源

直接顺序读 `/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad` 的 `obsm/X_state`，不读表达X、不复制原大h5ad。每进程主要数组约76GiB，另有metadata/训练开销；两进程各自内存预载。启动前检查可用RAM和80GiB磁盘安全线。原文件不能在本轮完成前清理。

metadata和adapter已生成；脚本会日志记录每262144行预载进度。每5000步验证并保存最佳/最后检查点，支持断点续训。Healthy辅助按实际细胞数自然权重，不重新将每个类型强制均衡。

## 下游安排

1. Parse原test donors的同类型cytokine真实响应：不变化基线、真实训练donor效应搬用基线、State预测。指标为biological2048维的cosine、distance gain、effect norm。
2. C3 Flare仅在adapter冻结后编码，不进入训练或checkpoint选择。C3 Healthy不设细胞数上限，512只表示每次输入集合上限；遍历全部细胞后汇总。
3. 输出90 cytokines×14支持类型的C3 Flare方向排名。对diagonal分支，疾病Flare/Healthy均施加同一个冻结映射后构造疾病delta；unadapted使用原SE。两者的疾病signature因此也受同一固定映射影响，不能把全部排名差异归因于State权重。另输出`*_original_SE`和`rank_original_SE`：diagonal预测delta除以有效逐维缩放D（平移抵消），恢复到原SLE SE坐标，再与同一个原始疾病delta打分，用于同坐标补充比较；这不使用新的Disease拟合。
4. 所有输入都经过同一旧SE归一化和gene mapping：18,308 protein列，观测交集归一化至1万再log1p，缺失列为零。不做正值填充或非负latent截断。
5. 尚未添加新的Kang或真实SLE扰动验证；C4曾查看过，不能称为全新盲测。

## 执行与查询

脚本目录：`/data/zyfeng/State/Script/sle_se_adapter_retrain_20261015`。
结果根目录：`/data/zyfeng/State/results/sle_external_validation_20260831/se_adapter_retrain_20261015`。

```bash
cd /data/zyfeng/State/Script/sle_se_adapter_retrain_20261015
GPU_ADAPTER=5 GPU_CONTROL=6 GPU_ENCODING=7 \
nohup bash run.sh > /data/zyfeng/State/results/sle_external_validation_20260831/se_adapter_retrain_20261015/logs/launcher.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

已经启动时不要重复执行；锁会阻止重复。本次已于2026-10-15启动，具体时刻以日志为准。

```bash
R=/data/zyfeng/State/results/sle_external_validation_20260831/se_adapter_retrain_20261015
tail -n 30 "$R"/diagonal/logs/worker.*.log
tail -n 30 "$R"/unadapted/logs/worker.*.log
tail -n 20 "$R"/logs/flare.*.log
cat "$R"/adapter_fit_counts.csv
```

`prepare.py`→`engineering_check.py`→并行`state_train.py`→`predict_parse.py`→`predict_sle.py`。`encode_flare.py`与训练独立运行。如果Flare编码失败，保留已经训练的检查点和Parse评价，不会把训练结果删除。
