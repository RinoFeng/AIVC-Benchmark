from analyze import *
E=R/'evaluation'
summary=pd.read_csv(E/'summary.csv');cell=pd.read_csv(E/'celltype_summary.csv');donor=pd.read_csv(E/'donor_macro_metrics.csv',dtype={'donor':str});pair=pd.read_csv(E/'paired_donor_comparisons.csv');sensitivity=pd.read_csv(E/'sensitivity_summary.csv');absolute=pd.read_csv(E/'including_absolute_summary.csv');personal=pd.read_csv(E/'donor_specific_centered_metrics.csv');contract=json.load(open(R/'contract.json'))
metrics=['cosine','spearman','relative_l2_gain','norm_ratio','signed_top100_recovery'];methods=['No_change','Parse_real_transfer','ST_HVG','ST_SE']
def table(d):
    def fmt(x):
        if pd.isna(x): return 'NA'
        if isinstance(x,(float,np.floating)): return f'{x:.4f}'
        return str(x).replace('|','/')
    lines=['| '+' | '.join(map(str,d.columns))+' |','|'+'|'.join(['---']*len(d.columns))+'|']
    lines += ['| '+' | '.join(fmt(x) for x in row)+' |' for row in d.itertuples(index=False,name=None)]
    return '\n'.join(lines)
personal_summary=personal.groupby(['method','donor'])[['cosine','relative_l2_gain']].mean().groupby('method').mean().reset_index()
pd.DataFrame(personal_summary).to_csv(E/'donor_specific_centered_summary.csv',index=False)
positive=pd.read_csv(R/'inference_positive_control.csv');masked=pd.read_csv(R/'inference_missing_feature_stress.csv');sepos=pd.read_csv(R/'se_inference_positive_control.csv')
clipped=pd.read_csv(E/'parse_shift_nonnegative_summary.csv',index_col=0).reset_index(names='method')
body=f'''# Kang 狼疮患者 IFN-beta：冻结 State 跨数据集预测实验

日期：2026-10-08。已实际下载数据、完成 ST+HVG 和 ST+SE 推理、基线比较、分层诊断及绘图。未训练/微调 State，未拟合 adapter，未用刺激组调参。

## 1. 结论先行

- **Parse 真实同类细胞效应可以部分迁移。** 主口径 cosine=0.371，relative L2 gain=6.82%，23/23 个主分析组合优于不变化。
- **ST+HVG 未展示整体迁移增益。** cosine=0.180，gain=-8.50%；23/23 个主组合的效应误差均高于不变化。Top-100 有向恢复略高于未截断 Parse baseline，但不能抵消整体幅度/方向误差。
- **ST+SE 有有限且类型依赖的迁移信号。** cosine=0.436，gain=5.11%；16/23 个组合改善。主要优势在 CD14 Mono；总体误差改善没有超过 Parse baseline。
- **患者特异响应未被可靠恢复。** 去除每类细胞跨患者共同均值后，两模型对剩余患者差异的 cosine 很低，误差 gain 为负。这是小样本、受测量噪声影响的诊断，不是个体化预测能力的最终定论。
- **绝对细胞状态仍不可靠。** 不减 predicted PBS、直接比较预测 IFNB 与真实 stimulated 的误差，HVG/SE 相对不变化分别恶化约 88%/78%。成对预测差分可取消部分基线偏移，不代表原始输出表达已经校准。
- 不把本次单 IFN-beta、三个类型的结果推广到全部 90 因子或药物靶点有效性。

## 2. 数据来源、准备和覆盖

[原论文作者稿](https://stacks.cdc.gov/view/cdc/79371/cdc_79371_DS1.pdf)；[GEO GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583)。使用 batch2 的 GSM2560248 control 与 GSM2560249 IFN-beta，刺激 6 小时。其对照也是狼疮患者未刺激细胞，不是健康人。

- 原始注释：29,065 cells；singlet：**24,679**（包括少量未标注类型细胞，不用其参与主分析）。
- 本轮三个类型：**8,977 cells = 4,440 control + 4,537 stimulated**，8 donors。
- 24 个 donor×类型全部计算；主分析 23 个。donor 1039 的 NK 只有 19 control/24 stimulated，因此标记低细胞数，仅在完整敏感性汇总中纳入。
- 对照全部进入推理；每个患者×类型内固定 seed 42 洗牌，拆成不超过 256 个细胞的集合；PBS 和 IFNB 使用相同细胞/分组。
- 归一化：重复 gene symbol 先在 raw counts 求和；在模型 18,308 protein-gene universe 的可观测部分 normalize_total(10,000)+log1p，再取 HVG。没有对只有 2,000 HVG 的子矩阵重新 normalize。
- Kang 观测到 **16,749/18,308 protein genes**、**1,779/2,000 HVG**。输入缺失基因补零，所有横向主指标只在 1,779 个实际观测 HVG 上计算；并非原封不动的 common 2,000 HVG 结果。
- ST+SE 编码全部 4,440 control 得到 2,058 维（2048+10）输入；原生解码 18,308 genes，主比较再截取同一 1,779 基因。未静默用 SE full-space 对比 HVG。

类型对应：CD14+ Monocytes→CD14 Mono；FCGR3A+ Monocytes→CD16 Mono；NK cells→NK。NK 注释比 Parse NK/NK CD56bright 更粗，因此额外提供仅两类单核细胞的严格映射敏感性。B/CD4/CD8/DC 粗标签不强行映射到某个细分类型，巨核细胞没有对应模型类别，本轮不纳入。选择依据是标签兼容性，不是预测分数。

## 3. 比较方法和指标

设同一 donor×类型的平均 log-normalized 表达为 x_control、x_stim，真实效应 d=x_stim-x_control。

| 方法 | 效应向量定义 | 使用目标刺激真值拟合？ |
|---|---|---|
| No change | d_hat=0 | 否 |
| Parse real transfer | Donor3/4/6 同类型 real(IFNB)-real(PBS) 的等权平均 | 否；来源固定的既有真实效应缓存 |
| ST+HVG | f_HVG(control, IFNB)-f_HVG(control, PBS) | 否；冻结已有 donor checkpoint |
| ST+SE | decoder(f_SE(encoder(control), IFNB))-decoder(f_SE(encoder(control), PBS)) | 否；encoder/State/decoder 全冻结 |

输出使用之前 pseudobulk 的先取均值、再 clip[0,14] 合同。HVG 必须读取原生 `preds`，SE 读取 `pert_cell_counts_preds`。

- cosine：方向一致性；不变化是零向量，其 cosine/Spearman **未定义**，不能填 100% 或当作可解释的相关系数 0。
- Spearman：全观测基因效应排序。
- relative L2 gain = 1 - ||d-d_hat|| / ||d||。0 为不变化，正值改善，负值恶化。这里不是平方误差改善比例。
- norm ratio = ||d_hat|| / ||d||，理想约 1，但接近 1 不保证方向正确。
- signed top100 recovery：真实和预测 abs(delta) top100 的交集内方向一致数 /100。**这是效应排名指标，不是 FDR 显著 DEG precision，也不是重新运行 cell-eval 的 DE。**

先在每位 donor 内对类型等权平均，再对 8 donors 等权平均。散点是 donor，误差条是 donor SD，不是置信区间。配对比较的 bootstrap 区间以 donor 重采样；sign-flip p 为探索性、未多重校正。

## 4. 总体结果

{table(summary)}

![各方法 donor 宏平均](evaluation/donor_macro_comparison.png)

ST+SE 相比 Parse baseline 的 cosine 差为 +0.0650，donor-bootstrap 95% 区间约 [0.0501,0.0814]；但 gain 差为 -0.0170，区间约 [-0.0330,0.0024]。不能把 cosine 提升写成全面超过真实效应迁移。

### 更严格的实际表达平移基线

未约束的 Parse delta 平移到 Kang control 后，每组约 39%–54% 的观测基因会得到负均值；因此主表中的 Parse baseline 是**效应向量比较**，不能把它当作有效的预测细胞表达矩阵。

补充不调参的非负约束：d_hat=max(x_control+d_Parse,0)-x_control。该敏感性在发现负表达风险后补充，不替换预先定义的主表。

{table(clipped)}

非负 baseline gain=8.31%，signed top100≈32.10%，进一步说明 State 目前没有全面优于简单迁移。非负操作本身会改变效应方向，必须单独标记，不能与未截断 baseline 混用。

## 5. 每种细胞类型与每位患者

{table(cell[cell.method.isin(methods[1:])][['method','cell_type','cosine','relative_l2_gain','signed_top100_recovery']])}

- CD14 Mono：ST+SE cosine 0.526 vs Parse 0.268；gain 13.65% vs 2.95%，是最明确的有利类型。
- CD16 Mono：Parse cosine/gain 优于两个 State 分支。
- NK：ST+SE 方向相关约 0.434，但 gain=-2.46%；Parse gain≈10.0%。不是“能识别方向就能恢复强度”。
- HVG 三种类型的平均 gain 都为负；CD14 top100 恢复的优势不等价于全向量准确。

![逐患者、逐类型 gain](evaluation/context_gain_heatmap.png)

逐患者 gain（患者内等权类型平均，1039 仅两个合格类型）：

{table(donor.pivot(index='donor',columns='method',values='relative_l2_gain').reset_index())}

![逐类型基因效应散点](evaluation/gene_effect_scatter.png)

散点图是各类型的 donor 均值；不能从该图读出患者个体化能力，也没有把基因点作为独立患者做统计检验。

## 6. 患者特异效应和敏感性

在每类细胞内去掉跨患者平均 delta 后比较剩余向量；固定 Parse baseline 的剩余向量为零。这检验模型是否恢复了患者相对共同响应的差异，避免只由共享 IFN 程序驱动高分。

{table(personal_summary)}

ST+SE centered cosine≈0.025、gain≈-23.5%；HVG centered cosine≈-0.007、gain≈-6.7%。这不足以支持个体化响应恢复。每个患者的细胞采样噪声也进入该残差；后续若深入需分半重采样评估实测差异的可靠上限，不能把本表视为无噪声真值。

{table(sensitivity[sensitivity.method!='No_change'][['analysis','method','cosine','relative_l2_gain','signed_top100_recovery']])}

- 纳入低细胞数 NK 后主要结论不变。
- 仅单核细胞时 ST+SE gain≈8.46%，高于未截断 Parse baseline≈5.52%；这是预先按标签粒度考虑的敏感性，不能替代三类整体结果。
- donor ID 1015、1039、1256 与 Science 数据字符串相同，身份尚需来源 crosswalk 确认；排除后结论相近。不能声称这一定是独立 Science 患者验证。

### 绝对表达状态

另算 d_hat_abs=predicted IFNB-x_control；此时误差 ||d_hat_abs-d|| 等于 ||predicted IFNB-x_stim||。

{table(absolute[absolute.method.isin(['ST_HVG_absolute','ST_SE_absolute'])])}

两模型直接输出状态相对“不变化”仍明显恶化。成对 predicted PBS 差分取消了部分基线重建偏差，因此“效应迁移”结论不能被写成“整套患者表达被准确重建”。

## 7. 技术验证、异常处理和限制

1. 下载后保存 SHA256、GEO 样本记录和原始文件。313 个刺激注释条码为合并去重后的 `-11`，原矩阵为 `-1`；严格验证原条码存在于 control、转换后一对一覆盖完整刺激矩阵，保存 crosswalk。没有按行号盲拼接。
2. 初版辅助推理错误读取 HVG 的附带 decoder。Parse 阳性检查捕获该错误，结果已隔离到 `invalid_decoder_output_debug/INVALID.txt`，全部 HVG 推理及图表重做。该目录不能用于结论。
3. 修正后的 HVG Parse 阳性测试：与历史 State delta cosine 范围 {positive.cos_to_archived_state.min():.4f}–{positive.cos_to_archived_state.max():.4f}；与 Parse 真值平均 cosine={positive.cosine.mean():.4f}。同输入分组/非分组输出最大差 <0.01。
4. 在 Parse control 中模拟 Kang 的 221 个缺失 HVG 后，平均真值 cosine={masked.cosine.mean():.4f}，未出现类似 Kang 的大幅下降。这只说明该特定缺失模式在 Parse 中不能单独解释落差，不排除它与外部数据分布交互。
5. SE 使用既有 Parse 编码做同接口检查：平均真值 cosine={sepos.cosine.mean():.4f}，本身存在显著类型差异，不能声称域内近乎完美。批处理/单组最大逐值差={sepos.batch_max_error.max():.5f}。
6. SE 输出的 dataset embedding 原样保留，没有利用刺激数据映射。Kang 是否进入 SE 基础预训练未知，不能声称 encoder 从未见过这批数据。
7. 只有一个 IFNB、8 donors、三个类型；Parse 对照/刺激条件与 Kang 的培养、剂量、时长未完全匹配。本轮衡量当前整个迁移流程，而非单独估计某种批次效应。
8. 直接迁移使用已有三个 Parse donors，不是全部 12 donor 最强 baseline，也不是仅训练 donor baseline；来源在合同中明确，未使用 Kang 刺激真值调尺度。
9. 没有重新 fit PCA、没有分布级 MMD、没有 formal DE p-value 主检验。本轮是指定的三类方法的 mean-effect 迁移实验，不能标注为已完成全部 cell-eval。

## 8. 对 SLE 研究的意义

可支持的有限结论：现有 ST+SE 在 Kang CD14 单核细胞上预测的 IFNB 效应有迁移价值；跨细胞类型并不稳定，且患者特异变化和绝对表达校准仍不足。现有 ST+HVG 的该 checkpoint/unanchored 合同未通过本轮整体效应检验。

不能据此证明 Science 队列的 90 cytokine 排名准确、IFNB 是疾病病因或阻断后有效。当前不建议据此挑“最佳 adapter”再把同一批 Kang 当独立测试；若进一步优化，需要预留患者或另找外部干预数据。

## 9. 执行过程、复现与文件

实际执行顺序：官方 processed 数据下载 → 数据与条码检查 → HVG 推理 → Parse 阳性检查捕获并修复输出分支 → HVG 重跑 → SE control-only 编码 → SE 推理 → 同空间打分 → 缺失基因 stress → 类型/患者/非负 baseline 敏感性 → 图表与报告。

脚本目录：`/data/zyfeng/State/Script/kang_ifnb_transfer/`。

```bash
# 从已下载的原始数据复现准备、两模型推理和评价；约数百 MB 输出。
GPU_ID=7 bash /data/zyfeng/State/Script/kang_ifnb_transfer/run.sh
# 仅重新汇总已有预测，不加载 State/SE 模型。
STAGES=evaluate bash /data/zyfeng/State/Script/kang_ifnb_transfer/run.sh
```

- `contract.json`：数据、特征、基线来源、阈值及 raw checksum。
- `raw/`：原始矩阵、注释、GEO 样本记录和 checksum。
- `prepared/*barcode_crosswalk.csv`：条码映射；`primary_context_counts.csv`：所有 24 组细胞数。
- `ST_HVG/`、`ST_SE/`：预测均值、基因顺序、输入细胞/集合清单、checkpoint hash、裁剪审计。
- `evaluation/all_context_metrics.csv`：全部类型/患者、低 n 和绝对输出口径。
- `evaluation/paired_donor_comparisons.csv`：donor-level 配对差值、bootstrap 区间和探索性 p。
- `evaluation/delta_vectors.npz`、`delta_manifest.csv`：真实/预测基因效应，可用于后续核查。
- `evaluation/sensitivity_summary.csv`：低 n、严格单核细胞、排除共享 ID。
- `inference_positive_control.csv`、`inference_missing_feature_stress.csv`、`se_inference_positive_control.csv`：技术验证。
- `logs/`：下载、每步执行、修正及验证日志。历史 invalid 输出保留审计，不纳入报告。
'''
(R/'Kang_IFNB_transfer_report_zh.md').write_text(body)
(R/'ANALYSIS_COMPLETE.json').write_text(json.dumps({'complete':True,'models':['ST_HVG','ST_SE'],'n_donors':8,'n_contexts':24,'n_primary_contexts':23,'n_eval_genes':1779,'report':'Kang_IFNB_transfer_report_zh.md'},indent=2))
print('REPORT COMPLETE',R/'Kang_IFNB_transfer_report_zh.md')
