# Deck Outline

- File: /data/zyfeng/State/results/summary/internship_final_presentation_20260821/zyfeng_internship_final_presentation_20260824_v2.pptx
- Slides: 8

## Slide 1: (No title)

Body:
- THREE-MONTH LEDGER
- 03
- 个月
- 从跑通到统一评测
- 07
- 模型配置 / baseline
- 异构输出统一接入
- 02
- zero-shot 任务
- unseen donor / cell type
- 05
- 证据层级
- 从干预识别到稳健性
- INTERNSHIP FINAL REVIEW
- AI 虚拟细胞 Benchmark
- 从模型跑通，到可信评估
- 近三个月工作复盘 · 2026.06–08
- 一条主线
- 把零散实验整理成可复现、可比较、能说明边界的评测系统
- Ziyao Feng
- 实习生项目结项汇报 · 2026.08.25

## Slide 2: (No title)

Body:
- ROLE & OBJECTIVE
- 我的任务：回答三个比“分数高不高”更重要的问题
- 02
- 01  能不能稳定跑通？
- 把数据、训练、预测、评估和日志连成可续跑流程。
- 02  能不能公平比较？
- 固定切分、gene space、control 和采样，让分数回答同一问题。
- 03  结果到底能信到哪？
- 按能力分层：识别干预、恢复效应、找回 DEG、模拟分布。
- 角色变化
- 1
- 实验执行
- 把模型跑起来
- 2
- 问题诊断
- 解释为什么失败
- 3
- 规范设计
- 固定公平口径
- 4
- 结果转译
- 说明可用边界
- 最终目标：不是只给模型排榜，而是建立一条可复核的证据链。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）
- Ziyao Feng | 2026.08

## Slide 3: (No title)

Body:
- THREE-MONTH JOURNEY
- 三个月时间线：从单任务调参，到多模型统一评测
- 03
- 06
- 2026.06
- 跑通与摸底
- Replogle few-shot
- Parse 10M 参数 sweep
- 训练/预测流水线
- 07
- 2026.07
- 扩展与诊断
- Parse-PBMC 四任务
- State / CellFlow / baseline
- PCA、coverage、失败诊断
- 08
- 2026.08
- 统一与沉淀
- unseen donor / cell type
- common 2000HVG + native
- Cell-Eval+、协议、最终报告
- 变化
- 工作重心从“完成一次实验”转向“让任何结果都能被复现、比较和解释”。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）
- Ziyao Feng | 2026.08

## Slide 4: (No title)

Body:
- WHAT I BUILT
- 我搭建的核心资产：端到端 Benchmark 工作流
- 04
- 1
- 数据与切分
- held-out donor / cell typezero-shot / few-shot
- →
- 2
- 模型运行
- State · CellFlowPerturbDiff · Stack · baseline
- →
- 3
- 预测产物
- 统一 AnnData 接口metadata / gene mapping
- →
- 4
- 分层评估
- Cell-Eval + Cell-Eval+identity → distribution
- →
- 5
- 报告与交接
- protocol · manifest图表 · 阶段报告
- 形成的可复用规则
- Common vs native
- 公平横向比较与原生能力分开
- Frozen templates
- 固定 gene list、PCA 与 MMD 参数
- Matched controls
- 按实验条件匹配 control 与预测细胞
- Evidence layers
- 不同指标回答不同能力问题
- 这套流程后来可直接接入新的模型、任务和数据，而不必从头重写评估逻辑。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）
- Ziyao Feng | 2026.08

## Slide 5: (No title)

Body:
- PROBLEMS SOLVED
- 最费时间的不是“跑模型”，而是把问题定位清楚
- 05
- 问题
- 口径不一致
- 2,000 HVG 和全 protein space 直接排榜，会把基因空间差异误当成模型差异。
- 解决：common 2000HVG 主比较；native 单列
- 问题
- 资源瓶颈
- 数百 GB H5AD 的随机 I/O 与 dense 转换，曾触发 800G+ 内存并拖慢整机。
- 解决：先判 I/O / 内存 / 算法，再选流式或高内存策略
- 问题
- 统计功效偏差
- pred/real 细胞数不一致会改变 DE 显著性；control 混杂也会制造偏差。
- 解决：按 context × cytokine，必要时再按 cell type 匹配
- 问题
- 长任务不可观测
- 跨小时到数天的任务，若日志不分阶段，就无法判断正常变慢、卡住或失败。
- 解决：阶段日志 + manifest + 可续跑 wrapper
- 工程判断力的提升：先区分 I/O、内存、算法复杂度和统计口径，再决定是否“加资源”。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）
- Ziyao Feng | 2026.08

## Slide 6: (No title)

Body:
- RESULTS & RELIABILITY
- 代表性结果：总体响应可用，但机制恢复仍未过关
- 06
- 研发可用边界
- 可用于缩小搜索空间
- 干预识别、候选排序、整体响应方向
- 可作优先级参考
- 跨 donor 的高效应 DEG，必须配合实验验证
- 尚不能下机制结论
- cell type 特异 DEG 仍弱；强 baseline 甚至更高
- 关键认识
- “能识别干预”不等于“能精确还原机制”。
- 个人贡献不只是找出 ST+SE 最优，更重要的是把模型能力拆成可解释的证据层级。
- 数据来源：Parse-PBMC common 2000HVG 最终阶段报告；柱为 task-level macro mean
- Ziyao Feng | 2026.08

## Slide 7: (No title)

Body:
- DELIVERABLES & COLLABORATION
- 交付成果：代码、规范、结果和协作接口一起沉淀
- 07
- 5+2
- 模型配置 + baseline
- State 两种配置、CellFlow、PerturbDiff、Stack，以及两类均值基线
- 2×2
- 核心任务与评估空间
- unseen donor / cell type；common 2000HVG / native space
- 5 层
- 能力评估框架
- 干预识别、全局效应、DEG、分布、稳健性
- 40+
- 阶段报告与说明文档
- 包含 protocol、运行状态、诊断记录、最终汇总与交接说明
- 协作方式
- 接入异构模型
- 对齐 Stack / PerturbDiff / CellFlow / State 的结果目录和元数据
- 降低交接成本
- 用 manifest、固定模板和 wrapper 让他人可以续跑与复核
- 把技术结果讲清楚
- 从日志与 CSV 汇总到报告、PPT 和研发可用性边界
- 沉淀价值
- 后续补 Tahoe、剂量/时间任务或新模型时，可复用同一套评测骨架。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）
- Ziyao Feng | 2026.08

## Slide 8: (No title)

Body:
- REFLECTION & NEXT STEP
- 我的收获：从“完成任务”走向“建立可信证据”
- 08
- 工
- 工程
- 规模化实验的瓶颈常在数据、I/O、内存和可恢复性，而不只在模型本身。
- 科
- 科研
- 公平比较要从数据切分和 gene space 开始；指标越多不代表结论越可靠。
- 沟
- 沟通
- 好的汇报不仅说谁更强，还要说明结果能用于什么、不能替代什么。
- 如果继续做，我会优先补齐
- 01
- 外部验证
- Tahoe 与独立数据集
- 02
- 更贴近早研
- 剂量、时间、few-shot
- 03
- 可验证门槛
- 从相对排名走向实验阈值
- 04
- 效率与自动化
- 批量调度、资源估算、失败恢复
- 这段实习最大的变化：我不再只问“结果出来了吗”，而会继续追问“它为什么可信、边界在哪里”。
- 谢谢
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）
- Ziyao Feng | 2026.08
