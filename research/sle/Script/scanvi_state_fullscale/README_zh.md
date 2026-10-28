# 原规模 scANVI-State：全覆盖训练与独立评估

## 目的与边界

恢复已训练 ST+SE 的 State 主干规模，不将小规模 pilot 的结果当成模型上限。
使用同一冻结 scANVI-128 encoder/decoder，输入为 balanced6000 原始 counts。
这是更换表征和 decoder 的新训练，不是原 ST+SE 的完全复现或 checkpoint 续训。
冻结编码器之前只用抽样参考训练；本次扩大的是下游 State 的数据覆盖，不重新拟合 scANVI。
现有编码器只支持六类：B Naive、CD14 Mono、CD16 Mono、CD4 Memory、CD4 Naive、NK。
全覆盖指原始 Parse 中这六类的全部约 7,055,555 个细胞（含训练、验证、测试），不是全部18类。
只使用8个训练 donor 更新 State；Donor1选模，Donor3/4/6仅测试。SLE disease和Kang不参与选模。
已有跨域 gate 未通过的事实不改变；SLE依然是探索性分析。

## 原规模配置

配置直接读取原 donor ST+SE 的 config.yaml，并记录 SHA256。
主干8层，hidden768，12 attention heads，FFN3072，输入/输出MLP各4层，set512。
实际新模型105,674,624个参数；输入/输出改成128维，有符号latent输出关闭ReLU。
有效batch32，默认microbatch1、累积32次；原模型训练150000步，lr0.0003，clip10。
调用原生configure_optimizers：本地代码使用Adam，不是旧pilot的AdamW。
原YAML的weight_decay字段并未被这个原生入口使用，不能声称设置该字段就生效。
默认bf16前向、float32 energy loss；梯度累积不是原整batch计算的位级复现。

## 数据覆盖与I/O

encode.py顺序读取原始CSR行块，投影到冻结6000基因顺序，只写128维latent。
不保存新的巨大counts h5ad，不读入完整表达矩阵；默认8192行、编码batch1024。
每块flush并保存进度；中断后同命令续跑。完成时随机4096缓存细胞核对编码最大误差<0.01。
State每epoch遍历全部有同donor/type PBS的训练目标细胞，组内打乱，PBS动态随机抽取。
不足512的组及末尾集合用有放回补抽填充；不将这些补抽作为新增独立样本。
没有PBS的组单独记录excluded_groups.csv，不静默匹配其他donor。
training_history.csv记录累计目标细胞覆盖量；TRAIN_COMPLETE.json记录覆盖比例。
验证遍历Donor1全部可用组，每组固定最多512/arm、组等权，不是全细胞DE分析。
正式Parse测试使用完整测试组均值和全部PBS预测；不以测试结果选择checkpoint。

## 文件与阶段

- common.py：固定路径、原始配置、donor划分。
- encode.py：全细胞分块冻结编码，可恢复。
- train.py：原规模训练、best/last、优化器及随机状态恢复。
- predict_parse.py：Donor3/4/6全PBS预测、全处理组均值比较。
- kang_predict.py / kang_decode.py：Kang真实IFNB响应验证，使用best而非last。
- decoder_matched_baseline.py：用本次全量训练细胞构建同decoder真实效应基线。
- predict_sle.py：可选90因子探索性排名，沿用旧SLE数据与每Healthy donor/type最多256cells合同。
- run.sh：日志、锁、防重复、错误退出；不自动执行SLE排名。

Kang基因空间原始表达效应基线仍来自旧抽样参考，标记为辅助；主要公平对照是新的全量训练latent效应加相同decoder。
新旧训练比较时，同时保留旧基线结果，不能将数据覆盖改变造成的基线变化当成模型增益。
Kang已经反复查看，不再是全新盲测；跨研究泛化需要后续独立数据确认。

## 执行

```bash
cd /data/zyfeng/State/Script/scanvi_state_fullscale
mkdir -p logs
GPU_ID=7 MICRO_BATCH=1 BF16=1 STEPS=150000 \
nohup bash run.sh > logs/fullscale.$(date +%Y%m%d_%H%M%S).nohup.log 2>&1 &
```

GPU_ID改成你选择的空闲GPU。默认全量编码、训练、Parse测试、Kang测试顺序完成。
显存充足时启动前改MICRO_BATCH=2或4，必须整除32。不要在已有run中改配置；改配置用新STATE_RUN。
断点恢复保持所有配置不变，重跑同命令。最大损失为最近检查点后5000步内的训练。
默认每5000步保存best/last，第1步也验证保存；可启动前设VAL_EVERY=1000更频繁保存。
每10步输出训练损失、耗时及峰值显存。看log判断进度，不依赖进程查询。

仅先编码：
```bash
GPU_ID=7 RUN_TRAIN=0 RUN_PARSE_TEST=0 RUN_KANG=0 bash run.sh
```

已有编码后训练/测试：
```bash
GPU_ID=7 RUN_ENCODE=0 MICRO_BATCH=1 BF16=1 STEPS=150000 bash run.sh
```

全部训练结束后仅续评估：
```bash
GPU_ID=7 RUN_ENCODE=0 RUN_TRAIN=0 bash run.sh
```

审阅Parse/Kang结果后，可选SLE排名（不会改checkpoint）：
```bash
export STATE_RUN=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_fullscale_20261008
CUDA_VISIBLE_DEVICES=7 OMP_NUM_THREADS=8 \
nohup /home/ziyao_feng/miniforge3/envs/state_env/bin/python -u predict_sle.py \
 > "$STATE_RUN/logs/sle_rank.$(date +%Y%m%d_%H%M%S).log" 2>&1 &
```

## 资源与检查

128维float32 latent约3.36GiB；元数据、checkpoint和评估输出另计，建议预留15–25GiB。
编码表达块内存有界，完整obs元数据仍需若干GB内存；不再需要200–800GB预加载。
训练主数据在RAM/memmap，预测部分可分配数GB标准化矩阵；实际显存以首步日志为准。
原规模150k比pilot100k昂贵很多；不按旧约20分钟外推。先用前100步实测估时。
已通过CPU模型前反向、采样全覆盖、epoch恢复及Python/Bash语法检查。
正式全量编码、GPU显存峰值、完整训练尚未运行，不宣称已通过科学gate。

冻结编码CPU抽样检查通过：128细胞对旧缓存最大绝对误差9.54e-7。
检查日志保存在checks/model_sampler_cpu.log及checks/frozen_encoding_cpu.log。
该检查不等于完整数据或GPU运行验收；全量编码结束还会重新做4096细胞一致性校验。
