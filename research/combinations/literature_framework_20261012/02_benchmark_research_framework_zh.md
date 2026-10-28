# 多扰动组合评测：研究问题、冻结合同与执行路线

日期：2026-10-12。本文件是**待冻结的研究方案**，不是已完成的新模型实验。沿用既有cell-eval/eval+，另补组合增量与交互层；不覆盖既有结果。

## 1. 研究目标与可检验假设

主问题：**给定control及允许的单干预/部分组合数据，模型能否预测从未测量过的组合，并比只选一个强因子或简单相加更准确？**

| 问题 | 假设／检验 | 允许结论 |
|---|---|---|
| Q1 整体表达可预测吗 | 相对不变化和实验条件均值，delta/DE/分布误差下降 | 恢复联合处理的部分表型 |
| Q2 真的利用了第二因子吗 | 模型AB对模型A/B有增益；第二因子增量方向/强度可恢复 | 学到第二因子的条件作用 |
| Q3 学到非加和了吗 | 优于同信息加和；预测interaction优于零交互 | 在指定尺度/数据内有非加和预测证据 |
| Q4 能跨个体/细胞背景吗 | 组合与donor/cell line双留出 | 背景外推能力，不只是组合插值 |
| Q5 能改善候选筛选吗 | 冻结目标后，留出组合的top-k效用/排序优于基线 | 有限候选库内筛选价值 |

不能由Q1直接推到Q3/Q5；RNA接近健康不等于安全、有效；不能用我们没有的SLE组合真值来计算“真实治疗协同”。

## 2. 数据任务矩阵

规模来自前期本地审计，不采用文献中另一个处理版本的细胞数。详见[旧数据审计](../biological_audit_20261012/biological_audit_report_zh.md)和[本轮新增数据](03_new_data_audit_zh.md)。

| 轨道 | 数据 | 当前可用内容 | 主任务／限制 |
|---|---|---|---|
| A 免疫双因子 | PBMC 103,518×21,819；3 donor、2时间、7类型、3组合 | 已有CellFlow/真实四臂分析 | 组合留出；63个四臂≥20层作稳定性主集，全部126层保留标记 |
| B 遗传组合 | Norman 111,255×19,018；105single、131dual | 有counts、全部全局四臂 | seen2/1/0；8 GEM不是8donor；interaction稳定性弱，不能只看平均表达 |
| C 双药RNA | ComboSciPlex 63,378×27,518；6single、25dual | 可构建表达任务，7组具备完整实测四臂 | 25组预测与7组interaction分表；旧随机test非组合OOD |
| C2 双药×剂量×细胞系 | 新sciPlex4；A172/T98G/U87MG | 官方原始/处理文件本轮取得，demultiplex与QC未完成 | 剂量对应四臂、组合留出、cell line留出；不预先合并剂量 |
| B2 外部遗传 | Wessels THP1 30,707注释细胞、158双靶标 | 原始包/元数据；需整理训练对象 | Cas13 KD，不与Norman CRISPRa直接迁移权重；guide重复敏感性 |
| D 成像辅助 | 4i | 官方下载受限，尚未取得 | Squidiff辅助；不使用DEG/PCA gene指标 |
| E 功能辅助 | DrugComb/DB、O’Neil、NCI、MARSY | 功能标签，跨库重复多 | 独立synergy榜；分药对/新药/细胞系/来源留出 |
| 机制辅助 | GSE171170、GSE24767 | bulk cytokine组合 | 通路方向，不训练单细胞分布生成 |
| 探索暂缓 | GSE221321、三药表 | 压缩混合/多guide；三药无完整八臂 | 不作为标准双组合或三阶交互主证据 |

**PBMC的≥20不是生物显著性门槛**，只是本次稳定性标签；所有低覆盖可计算层仍输出。完整四臂是interaction的必要条件，不是组合表达评测的必要条件。要统一time、dose、cell type、donor、批次及测序尺度。

## 3. 输入信息与划分必须成为实验名称的一部分

### 3.1 五类划分

| ID | 训练信息 | 测试对象 | 说明 |
|---|---|---|---|
| T1 singles-only | C与所有允许的single；不含任何AB | 未见AB，组分已见 | 纯组合泛化；不能用测试AB选超参数或encoder |
| T2 combo-holdout | C/single及部分AB | 其他AB整组留出 | 比T1信息更多，独立表；组合覆盖曲线建议0/25/50/75% |
| T3 component-holdout | 某成分及所有含该成分条件都不训练 | seen1/seen0组合 | 完全新成分必须有先验或声明不可预测；不能只删single但保留含它的AB |
| T4 combo×context-holdout | 同时留出组合和一个donor/细胞系的treated | 留出背景中的留出组合 | 区分测试control仅推理可用，还是也参加训练/适配 |
| T5 few-shot | T4基础上仅给指定support数量/重复 | disjoint query细胞与实验重复 | 单列few-shot，不与zero-shot混排 |

PBMC只有三个组合，不适合强行制造大量“独立fold”。T1可共同训练所有single后预测三组合；T2沿用三次leave-one-combination-out。T4可设3组合×3donor=9折，成本较高，等T2有可信收益再做。

Norman先冻结一个组合留出工程折，再至少3个固定split×3训练seed；split变化和训练seed变化分开记录。原论文split作复现附表，不与统一split主表混淆。

### 3.2 防泄漏要求

- 无序组合规范化为排序后的成分集合；AB/BA、同组合不同剂量/技术重复不能随机漏到不同组。若研究dose interpolation，须另设任务。
- 同一原始细胞不能同时进入train/val/test；相同生物实验被多数据库收录时按来源去重。
- HVG、scaler、encoder、PCA、MMD gamma、co-expression graph只由允许的训练/reference集拟合；公共先验与预训练可能暴露测试数据需登记。
- 目标domain control若参与拟合，标注transductive-control，不称完全inductive。允许control不代表允许真实test-treated。
- 调参不看测试AB的DEG、通路、交互或疾病相似度。测试真实DE用于评价是允许的，但不能反过来选模型/adapter。
- 原数据的train/test标签要审核；ComboSciPlex同条件随机test只能测新细胞，不测新组合。
- 从处理数据学习的FR-Perturb/denoised响应不能跨全数据先拟合再做“未见组合验证”。

## 4. 四臂与组合指标的数学合同

在一个固定背景s＝donor/cell line×cell type×time×dose/batch层内，令`μ_C, μ_A, μ_B, μ_AB`为真实均值。统一转换`x=log1p(counts/library×10000)`之后求均值是默认描述性尺度；不把它称logFC。计数模型训练仍读counts，评价转换必须一致。

### 4.1 三种不同目标

```text
整体效应： delta_AB = μ_AB - μ_C
第二因子增量： increment_B|A = μ_AB - μ_A
非加和交互： I_AB = μ_AB - μ_A - μ_B + μ_C
```

加和基线`μ_add = μ_A + μ_B - μ_C`。以上是在预先选定表达尺度上的非加和，不是Bliss/Loewe/ZIP药效协同。在线性归一化表达上另报敏感性结果；不要选择最有利尺度作为主结果。

预测同模型A、B、C、AB，定义：

```text
Ihat_model = μhat_AB - μhat_A - μhat_B + μhat_C
increment_hat = μhat_AB - μhat_A
G_interaction = 1 - mean((Ihat_model-I_AB)^2) / mean(I_AB^2)
G_vs_baseline = 1 - MSE(μhat_AB, μ_AB) / MSE(μ_baseline, μ_AB)
```

分母太小输出NA和weak_signal标记，不用epsilon制造巨大优势。`G_interaction>0`才表示优于零交互；cosine高但强度错误也可能负gain。另报`μhat_AB-μ_A-μ_B+μ_C`是**给定真实single后的剩余预测**，不是模型内部学到的交互，必须用不同列名。

### 4.2 防止共享估计量造成虚假交互一致

真实和预测残差共用同一C/A/B均值会共享噪声；不能仅凭相关性称交互恢复。评测同时采用同模型四臂残差和实测残差，并将真实C/A/B/AB按独立重复优先、细胞分半次之交叉估计；报告bootstrap误差。分半仅是技术稳定性，不是增加donor数。

支持组不足时保留总体delta与覆盖率，interaction标记不可评。观察测试真值后的稳定性子集只作描述性分层；正式主榜不根据模型好坏筛组合。

## 5. 不能缺少的基线

| 基线 | 定义／允许信息 | 目的 |
|---|---|---|
| B0 不变化 | `μhat_AB=μ_C`，分布直接control | 是否超过原始细胞状态 |
| B1 实验条件/平均干预效应 | 仅训练数据估计，不能含测试AB | 是否只是回归总体平均 |
| B2 单因子A、单因子B | 预先指定，两个都展示 | 避免IFNβ主导被当作组合成功 |
| B3 真实single加和 | `μ_A+μ_B-μ_C`，仅当这些single属于允许训练信息 | 传统组合基线；新donor无single时不能偷用其真实single |
| B4 模型single加和 | `μhat_A+μhat_B-μhat_C` | 检验组合模块比自己的单因子有无增益 |
| B5 训练选择强单因子 | 在训练/内部验证按规则选择A或B | 可部署的强单因子策略 |
| B6 regularized/low-rank linear | 输入同样成分和背景，训练折调参 | 防止只和过弱的裸加和比较 |

“真实AB上误差更小的A/B”是oracle参照，不是可部署基线，单列且不用于模型选择。对于缺single的seen0任务，B3不可用；给全信息B3只能标oracle，不进入同信息公平排名。

均值基线不能复制许多相同细胞后获得虚假的分布/DE优势。若需分布版本，可明确构建“control细胞＋固定shift”的移位基线，并另报边界截断比例；它不是与均值基线完全同一个假设。禁止按生成细胞数量扩大统计显著性。

## 6. 五层评价与主表选择

| 层次 | 主指标 | 辅助／相关指标 | 解释和限制 |
|---|---|---|---|
| 1 干预身份 | PDS cosine | PDS L1/L2、top-k检索 | 同背景、同候选响应库；候选数不足NA；Pearson/cosine相关时不堆满主表 |
| 2 整体效应 | delta cosine＋relative MSE gain | Pearson/Spearman delta、slope、norm ratio | 方向与强度都要看，不能只报全表达R² |
| 3 关键基因 | signed recovery@100；@500补充 | overlap、precision/recall、DE-Spearman、PR-AUC | 固定基因空间/排序/FDR；真实DE数量分布并报；500不是普适最优 |
| 4 分布 | energy distance gain | frozen PCA MMD、sliced Wasserstein、covariance | 所有模型共用同一fold evaluation PCA；高维距离样本数平衡 |
| 5 组合特异性 | second-factor increment gain＋interaction gain | interaction cosine/norm、通路交互、AB/BA差异 | 本研究核心；必须超过零增量/零交互和强single |

PDS采用冻结候选库的rank分数，例如`1-(rank-1)/(N-1)`，平局中秩并记录实现版本。N=1不可算；只有少数组合时保留离散排名，不过度解读0.1差异。

零预测效应的cosine/Pearson未定义应NA，不为让雷达图好看强设0；雷达缺项标注，不按缺项补0算总分。不同fold PCA若单独训练，只在同fold比较模型；不要把坐标直接拼接。

DE保留cell-eval原生结果作可追溯兼容表。严格比较用同背景C/P平衡抽样和重复seed作为敏感性，优先效应排序；缺独立实验重复时不能把生成细胞或训练seed当生物重复计算强结论。交互基因检验优先在有生物重复的pseudobulk factorial设计中估计`A×B`项；只有单批/极少donor时以描述性效应和稳定性为主。

主结果必须同时有common-space和native-space：主榜按同dataset同fold训练定义的共同基因列表；native补充体现完整配置，不跨gene空间强排名。这里不是复用Parse的2000HVG去限制所有数据集，**每个数据任务独立定义评价基因合同**。

## 7. 统计、汇总和图形

先每背景×组合评分，再donor/实验重复等权、组合等权。原始细胞、celltype层和训练seed不是独立生物重复。PBMC仅3donor，显示全部点、差值和区间，不做夸张的普遍性显著结论。

主图建议：

1. 数据/任务图：哪种组合、哪些背景、哪些single可见。
2. 四臂真值图：delta、增量和interaction的强度与可重复性。
3. 五层能力图：每指标标刻度的雷达＋原始donor点柱状图；基线阴影。
4. 组合特异gain热图：行组合、列类型/时间，低覆盖打斜线；不将缺失画0。
5. 误差vs效应强度/训练支持细胞数：解释可预测性，而非宣称因果。
6. dose×cell line和外部guide验证；相同模型AB/BA顺序敏感性。

模型比较采用同支持集配对差值；同时保留全覆盖表，避免模型漏掉困难条件后均值变好。多组合探索性检验注明多重比较，不用排名差异冒充治疗价值。

## 8. 服务器上的执行阶段

### 阶段0：冻结合同，先做工程和真值检查

已有raw保持只读，metadata与结果新建版本。统一obs：`dataset_id, source_experiment, donor, cell_type, cell_line, time, component_set, dose_map, replicate, batch, split, obs_id`。缺失字段明确NA，不伪造donor。

每份manifest保存原始文件SHA256、gene order hash、source commit、预处理与环境版本。按组合/实验单位划分，再做训练预处理。先跑本目录合同检查器，之后生成每模型adapter。

### 阶段1：最小但正式的免疫问题

复用现有PBMC三组合与旧CellFlow作为历史探索结果；CPA先一折工程检查，再三折×3seed；CellFlow补seed并对齐训练预算。T1与T2分开。代码稳定后才跑T4。第一判断不是谁雷达更大，而是是否有稳定强single与B4加和之外的收益。

### 阶段2：遗传方法学

Norman先GEARS、SAMS-VAE、scDFM，另有B0–B6；biolord作为学习型加和参考。冻结至少3组split和3seed，预算不足时先报告单split工程结果，不能称充分正式基准。之后加入PerturbedVAE和scBIG；许可未清楚的AttentionPert/TxPert暂不进入运行队列。

### 阶段3：药物、剂量和外部验证

ComboSciPlex四臂子集先跑CPA/scDFM，再新sciPlex4整理与三细胞系验证。Wessels完成guide/QC后作为第二遗传实验，而不是拿Norman模型直接把CRISPRa改名成KD。4i只做成像辅助。发现大量剂量/单臂缺失时降级成联合状态预测，不声称交互真值。

### 阶段4：候选搜索

只有正向组合验证支持时才接PHAROS/自有搜索层。先在盲留出真实AB上测组合检索与增量，再考虑SLE；SLE结果仅候选假设，并同时给支持域、模型一致性和单因子替代解释。不能把新模型加入自动当作修复跨域可靠性。

## 9. 资源策略与停止条件

本轮检查`/data`空闲约251GiB，新sciPlex4约1.4GiB。后续以实际`df`为准。保留至少150GiB空闲，避免复制整套full-space pred/real。数据一次性规范化成CSR counts＋metadata，log表示按需缓存，不重复存每模型real。

优先每模型独立环境、一次一个正式训练job，GPU与内存额度在启动前核实；不能沿用旧聊天的“GPU都空闲”。CPU矩阵按行块，训练batch按GPU显存选择；不默认几十万细胞全dense。评价energy/MMD每组500平衡抽样、64投影可作固定快速合同，后续1000/128敏感性，所有模型同参数。

以PBMC21,819基因为例，单预测矩阵float32理论裸大小是`N_pred×21819×4/2^30 GiB`：若生成10万细胞约8.13GiB，含metadata/层/压缩后大小依实际而变。先写一折真实体积与墙钟，再估算全任务；不凭论文硬件承诺小时数。保留group mean、必要500细胞分布样本和manifest；DE需要的预测文件按任务策略保留或可再生，不擅自删原件。

停止／降级条件：缺四臂则停interaction而非全任务；不可重复interaction不做强协同排名；显著基因全满先查细胞数/尺度/零插补；模型无组合接口先工程改造；许可不明暂停部署；主模型不超过强基线如实报告，不反复调测试集。

## 10. 本轮交付与下一步入口

本次完成的是文献审查、官方新数据下载记录、研究方案、模型任务矩阵和通用合同检查器；**没有新启动GPU训练，也没有把框架当成已经实现的所有模型训练wrapper。**

```bash
ROOT=/data/zyfeng/CellFlow/combination_resources_20261012/literature_framework_20261012
cd "$ROOT"
mkdir -p logs
python scripts/check_condition_manifest.py --self-test \
  2>&1 | tee "logs/contract_selftest.$(date +%Y%m%d_%H%M%S).log"
# 正式输入需从对应数据的obs生成，见configs/README_zh.md；此命令只检查，不训练。
python scripts/check_condition_manifest.py --input configs/example_condition_manifest.csv \
  --output logs/example_contract_check.json \
  2>&1 | tee "logs/contract_example.$(date +%Y%m%d_%H%M%S).log"
```

下一步最优先的是**PBMC：CPA与现有CellFlow同合同复现＋Norman：scDFM/GEARS/SAMS同信息强基线**，而不是一次跑完19个工具。研究配置草案见`configs/benchmark_protocol.json`；任务状态矩阵见`tables/model_task_matrix.csv`。

### 补充轨道：iNeuron命运组合

精读CellFlow后新增官方iNeuron资源，详见数据补充第6节。适合作为非肿瘤、非免疫的组合泛化支线。由于组合可能生成新cell state，应加入Union（两single群体混合）和Wasserstein barycenter基线；它们与表达加和回答不同问题。优先用同一个冻结PCA、分布距离和冻结reference label transfer测群体组成，不能每个模型单独聚类后比较编号。数据完成审计后进入阶段3，不能用其神经分化成功外推SLE治疗效应。
