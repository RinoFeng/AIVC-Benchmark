# Deck Outline

- File: /data/zyfeng/State/results/summary/internship_final_presentation_20260821/zyfeng_internship_final_presentation_Henlius_20260824.pptx
- Slides: 8

## Slide 1: AI 虚拟细胞 Benchmark

Body:
- 从模型跑通，到可信评估
- 实习生项目结项汇报 · 2026.06–08
- 03
- 个月
- 07
- 模型配置 / baseline
- 02
- zero-shot 任务
- 05
- 证据层级
- Ziyao Feng
- Internship Final Presentation · 2026.08.25

## Slide 2: 我的任务：回答三个比“分数高不高”更重要的问题

Body:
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

## Slide 3: 三个月时间线：从单任务调参，到多模型统一评测

Body:
- 2026.06
- 跑通与摸底
- 06
- Replogle few-shot
- Parse 10M 参数 sweep
- 训练 / 预测流水线
- 2026.07
- 扩展与诊断
- 07
- Parse-PBMC 四任务
- State / CellFlow / baseline
- PCA、coverage、失败诊断
- 2026.08
- 统一与沉淀
- 08
- unseen donor / cell type
- common 2000HVG + native
- Cell-Eval+、协议、最终报告
- 工作重心：从“完成一次实验”转向“让任何结果都能被复现、比较和解释”。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）

## Slide 4: 我搭建的核心资产：端到端 Benchmark 工作流

Body:
- 1
- 数据与切分
- held-out donor / cell type
- →
- 2
- 模型运行
- State · CellFlow · Stack
- →
- 3
- 预测产物
- AnnData + metadata
- →
- 4
- 分层评估
- identity → distribution
- →
- 5
- 报告交接
- protocol · manifest
- 形成的可复用规则
- Common vs native
- 公平横向比较与原生能力分开
- Frozen templates
- 固定 gene list、PCA 与 MMD
- Matched controls
- 按实验条件匹配 control 与预测细胞
- Evidence layers
- 不同指标回答不同能力问题
- 新模型、新数据可以直接接入，不必从头重写评估逻辑。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）

## Slide 5: 最费时间的不是“跑模型”，而是把问题定位清楚

Body:
- 口径不一致
- 2,000 HVG 与全 protein space 直接排榜，会把 gene space 差异误当成模型差异。
- 解决：common 主比较，native 单列
- 资源瓶颈
- 数百 GB H5AD 的随机 I/O 与 dense 转换，曾触发 800G+ 内存并拖慢整机。
- 解决：先判 I/O、内存或复杂度
- 统计功效偏差
- pred / real 细胞数不一致会改变 DE 显著性；control 混杂也会制造偏差。
- 解决：按 context × cytokine 匹配
- 长任务不可观测
- 跨小时到数天的任务若日志不分阶段，就无法判断变慢、卡住或失败。
- 解决：阶段日志 + manifest + 续跑
- 工程判断：先区分 I/O、内存、算法复杂度与统计口径，再决定是否“加资源”。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）

## Slide 6: 代表性结果：总体响应可用，但机制恢复仍未过关

Body:
- 研发可用边界
- 可用于缩小搜索空间
- 干预识别、候选排序、整体响应方向
- 可作优先级参考
- 跨 donor 高效应 DEG，仍需实验验证
- 尚不能下机制结论
- cell type 特异 DEG 弱；强 baseline 甚至更高
- 关键认识
- “能识别干预”不等于“能精确还原机制”。
- 数据来源：Parse-PBMC common 2000HVG；柱为 task-level macro mean

## Slide 7: 交付成果：代码、规范、结果和协作接口一起沉淀

Body:
- 5+2
- 模型配置 + baseline
- State 两种配置、CellFlow、PerturbDiff、Stack 与两类基线
- 2×2
- 任务与评估空间
- unseen donor / cell type；common / native
- 5 层
- 能力评估框架
- 干预识别、全局效应、DEG、分布、稳健性
- 40+
- 报告与说明文档
- protocol、运行状态、诊断记录、最终汇总
- 协作与沉淀
- 接入异构模型
- 对齐 Stack / PerturbDiff / CellFlow / State 的目录和元数据
- 降低交接成本
- 用 manifest、固定模板和 wrapper 支持续跑与复核
- 把结果讲清楚
- 从日志与 CSV 汇总到报告、PPT 和研发可用边界
- 后续补 Tahoe、剂量 / 时间任务或新模型时，可复用同一套评测骨架。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）

## Slide 8: 我的收获：从“完成任务”走向“建立可信证据”

Body:
- 工程
- 规模化实验的瓶颈常在数据、I/O、内存和可恢复性，而不只在模型本身。
- 科研
- 公平比较从数据切分和 gene space 开始；指标越多不代表结论越可靠。
- 沟通
- 好的汇报不仅说谁更强，还要说明能用于什么、不能替代什么。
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
- 最大的变化：不再只问“结果出来了吗”，而会继续追问“为什么可信、边界在哪里”。
- 资料来源：实习期间脚本、日志与阶段报告（2026.06–08）
