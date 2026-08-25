# Deck Outline

- File: /data/zyfeng/State/results/summary/parse_pbmc_all_completed_metrics_report_20260819/slides_ziyao_reuse_report_figures/aivc_ziyao_parse_pbmc_results_plan_reuse_figures_20260825.pptx
- Slides: 9

## Slide 1: (No title)

Body:
- RESULTS READING GUIDE
- 先看比较对象：两类均值基线与两个 State 配置
- R1
- BASELINE
- 没有训练模型，只用可见数据构造预测
- Context mean
- 同一 context可见非对照细胞
- →
- 求均值μcontext
- →
- 该 context 下所有干预共用
- 检验是否只记住实验条件的平均状态
- Perturbation mean
- 各可见 context计算 Δ(c,p)
- →
- 跨 context等权平均 Δp
- →
- 目标 contextcontrol + Δp
- 检验模型是否超过跨条件共享的 cytokine 响应
- Δ(c,p)=μ(c,p)−μcontrol(c)
- STATE
- 相同任务框架，不同输入表示与输出空间
- ST+HVG
- 2,000 HVG表达
- →
- State模型
- →
- 预测 2,000 HVG
- 数据集特异、计算成本较低、native space 就是 HVG2000
- ST+SE
- protein-coding表达
- →
- SE-600M预训练编码
- →
- State + decoderprotein-space 输出
- 利用预训练表示、输出更广但成本更高；主比较再对齐到 common 2000HVG
- 比较结论必须区分：common-space 公平排名 vs native-space 原生能力
- 结论
- Baseline 是必须超过的简单规则；ST+HVG 与 ST+SE 是两套完整配置，不是只替换一个输入特征。
- Baseline 公式来自 State official mean baselines；ST+SE 主表使用 common 2000HVG 对齐结果
- Ziyao section | 2026-08-25

## Slide 2: (No title)

Body:
- PARSE-PBMC RESULTS
- 公平主比较：模型已经能识别干预，但不同能力层并不同步
- R2
- Context mean
- Perturbation mean
- CellFlow
- PerturbDiff
- ST+HVG
- ST+SE
- Stack matched
- 新 donor
- 新 cell type
- 结论
- 当前最可信的是干预身份和总体响应方向；精确 DEG 与条件特异机制仍是主要短板。
- 分层颜色：青=扰动识别｜蓝=效应恢复｜橙=关键基因识别｜红=分布预测；Stack 的 4 个 PCA 分布指标为 N/A
- Ziyao section | 2026-08-25

## Slide 3: (No title)

Body:
- PARSE-PBMC RESULTS
- 新 donor：State 系列总体领先，可用于跨个体候选优先级筛选
- R3
- 识别干预
- PDS：ST+SE 0.79
- 总体方向
- Pearson Δ：0.35
- 核心 DEG
- Signed@100：15.5%
- 单细胞分布
- Energy：0.27，越低越好
- 结论
- 可辅助判断哪些干预更可能跨个体保持整体反应；不能直接输出精确 biomarker 清单。
- 分层颜色：青=扰动识别｜蓝=效应恢复｜橙=关键基因识别｜红=分布预测；柱=均值，点=Donor3/4/6，线=波动
- Ziyao section | 2026-08-25

## Slide 4: (No title)

Body:
- PARSE-PBMC RESULTS
- 新 cell type：整体响应可识别，但细胞类型特异机制尚未稳定恢复
- R4
- 识别干预
- PDS：ST+SE 0.95
- 总体方向
- Pearson Δ：0.41
- 核心 DEG
- Signed@100：仅 5.3%
- Native full-protein
- PDS 0.96；Pearson Δ 0.36；Top100 0.6%
- 结论
- 适合做总体 response triage；full-protein 仍显示 identity/global 较强，但精确 DEG 不足以单独支持 MoA 或 off-target 结论。
- 分层颜色：青=扰动识别｜蓝=效应恢复｜橙=关键基因识别｜红=分布预测；主图=common 2000HVG
- Ziyao section | 2026-08-25

## Slide 5: (No title)

Body:
- PARSE-PBMC RESULTS
- DEG 证据要分“强效应核心”和“广义响应集合”
- R5
- 真实 DE 数分布
- Top-K 敏感性：donor
- Top-K 敏感性：cell type
- 结论
- Top100 看强效应核心；Top500 / N_real 看广义恢复。显著 DE 数本身不能当性能，需防止“几乎全判 DE”。
- 原图复用 | N_real 中位数：donor 658，celltype 497；DE 主表需联合方向与 PR-AUC
- Ziyao section | 2026-08-25

## Slide 6: (No title)

Body:
- PARSE-PBMC RESULTS
- 真实难点来自实验条件：弱响应和新细胞类型更容易失真
- R6
- 新 donor
- 新 cell type
- 结论
- 强响应通常更容易恢复，但模型和条件差异仍很大；早研报告必须同时给均值、误差条和 worst-context。
- 原图复用 | 横轴=真实响应强度；每个点=模型 × held-out context × cytokine
- Ziyao section | 2026-08-25

## Slide 7: (No title)

Body:
- PARSE-PBMC RESULTS
- 不同 cytokine 的可预测性：总体方向与关键基因是两件事
- R7
- 新 donor | 总体方向
- 73% cytokine 超过较强 baseline
- 新 donor | Signed@100
- 98% 超过 baseline
- 新 cell type | 总体方向
- 97% 超过 baseline
- 新 cell type | Signed@100
- 仅 1% 超过 baseline
- 影响因素
- 训练/测试量相关性弱；donor 的真实 DEG 数更有解释力
- 结论
- 新 cell type 下可用于总体 response 排序，但关键 DEG/方向仍应视为实验假设；单纯增加同分布细胞数不是充分解法。
- common 2000HVG | 箱线图按 ST+SE 是否超过较强 baseline 分组；点=cytokine；检验=Mann-Whitney + BH-FDR
- Ziyao section | 2026-08-25

## Slide 8: (No title)

Body:
- SUMMARY & ROADMAP
- 阶段总结与下一步：当前结论、主要不足、未来计划
- R8
- 01
- 当前结论
- 1
- ST+SE 当前整体领先
- donor 多层指标最稳；celltype 的身份识别和总体方向较强。
- 2
- 机制恢复仍是短板
- celltype Signed@100 很低，简单 perturbation mean 仍有竞争力。
- 3
- 难度不只由样本量决定
- donor 更受真实效应强度影响；celltype 主要受条件异质性限制。
- 4
- 目前适合早研粗筛
- 可做候选排序和 response triage，不能替代 biomarker、MoA 或安全性实验。
- 02
- 主要不足
- 1
- 任务与数据仍窄
- 当前以 Parse-PBMC cytokine 为主；小分子、剂量、时间和疾病数据不足。
- 2
- 比较口径未完全闭合
- 并非所有模型都覆盖 full-protein、native Eval+ 和 frozen-PCA。
- 3
- 训练资源有限
- 随机种子、超参搜索和训练预算不足，不能代表模型理论上限。
- 4
- 外部验证未闭环
- equal-cell repeated DE、机制通路、毒性终点和独立实验仍待补齐。
- 03
- 未来计划
- 1
- 补早研任务
- 加入剂量-效应、时间-效应、few-shot、未见及组合干预。
- 2
- 补关键数据
- 纳入 Tahoe100M、多剂量多时间点、疾病与安全性数据。
- 3
- 补模型与统计
- 统一 full-space、随机种子、uncertainty 和外部性能门槛。
- 4
- 建立研发闭环
- 以患者级 IBD anti-TNF 为起点，输出候选、证据等级与验证建议。
- 结论
- 决策建议：以 ST+SE 作为优先验证对象，但把小分子、剂量/时间和独立数据验证作为进入研发决策前的必要门槛。
- common 2000HVG 用于公平主排名；native-space、Stack matched 和缺失模块单独标注
- Ziyao section | 2026-08-25

## Slide 9: (No title)

Body:
- R&D APPLICATION
- 研发应用起点：IBD 抗 TNF 治疗响应重建
- P1
- 01
- 患者输入
- 治疗前肠黏膜单细胞状态
- →
- 02
- 虚拟干预
- anti-TNFadalimumab / infliximab
- →
- 03
- 预测输出
- 炎症下降 + 组织修复正常免疫保留
- →
- 04
- 患者级验证
- 真实治疗后样本responder / clinical score
- 药效
- 疾病程序是否逆转、组织是否修复
- 选择性
- 是否只影响致病细胞而非广泛抑制
- 稳健与安全
- 跨患者一致、正常细胞损伤可控
- 结论
- 最终交付应是“候选 + 证据等级 + 风险边界 + 推荐实验”，而不是一个孤立模型分数。
- 首个闭环：leave-patient-out；后续扩展新靶点、药物重定位和组合治疗
- Ziyao section | 2026-08-25
