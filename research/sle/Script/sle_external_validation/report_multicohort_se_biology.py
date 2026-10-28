"""Write frozen-adapter validation figures and Chinese report from completed CSVs."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def table(frame):
    frame = frame.fillna('NA').astype(str)
    return '\n'.join(['| ' + ' | '.join(frame.columns) + ' |', '| ' + ' | '.join(['---']*len(frame.columns)) + ' |'] + ['| ' + ' | '.join(row) + ' |' for row in frame.to_numpy()])
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907/biology_stress_validation_20260909')
O=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/multicohort_full_se_review_20260909');O.mkdir(exist_ok=True)
assert (R/'DONE').exists()
m=pd.read_csv(R/'biology_metrics.csv');d=pd.read_csv(R/'donor_geometry.csv');s=pd.read_csv(R/'parse_real_latent_stress.csv');a=pd.read_csv(R/'parse_internal_domain_reference.csv')
summary=s.groupby('branch').agg(conditions=('delta_cosine','size'),cosine_median=('delta_cosine','median'),cosine_min=('delta_cosine','min'),norm_ratio_median=('delta_norm_ratio','median'),norm_ratio_min=('delta_norm_ratio','min'),norm_ratio_max=('delta_norm_ratio','max')).reset_index()
summary.to_csv(R/'stress_summary.csv',index=False)
g=d.groupby(['cohort','branch']).agg(donor_distance_spearman_median=('distance_spearman','median'),donor_distance_ratio_median=('median_distance_ratio','median')).reset_index()
branches=['Unanchored','C2_only','Multi_cohort'];colors=['#6b7280','#d97706','#167d9a']
fig,axs=plt.subplots(1,3,figsize=(18,5.5),layout='constrained')
for b,c in zip(branches,colors):
 mm=m[m.branch.eq(b)&m.cohort.astype(str).isin(['2','4'])]
 axs[0].plot(mm.cohort.astype(str),mm.label_macro_f1,'o-',label=b,color=c)
 gg=g[g.branch.eq(b)];axs[1].plot(gg.cohort.astype(str),gg.donor_distance_spearman_median,'o-',label=b,color=c)
 ss=s[s.branch.eq(b)];axs[2].scatter(ss.delta_norm_ratio,ss.delta_cosine,s=10,alpha=.3,label=b,color=c)
axs[0].axhline(m.loc[m.cohort.eq('Parse_internal'),'label_macro_f1'].iloc[0],ls='--',color='black',label='Parse internal')
axs[0].set(title='Cell-type transfer',xlabel='Independent SLE cohort',ylabel='Macro F1',ylim=(0,1))
axs[1].set(title='Within-type donor geometry',xlabel='Independent SLE cohort',ylabel='Median distance Spearman',ylim=(.9,1.005))
axs[2].set(title='Parse real latent-response stress',xlabel='Effect norm ratio (after / before)',ylabel='Effect cosine (after vs before)')
for ax in axs:ax.tick_params(labelsize=12);ax.title.set_fontsize(15);ax.xaxis.label.set_fontsize(12);ax.yaxis.label.set_fontsize(12)
axs[0].legend(fontsize=10,loc='lower right');fig.savefig(O/'adapter_biology_stress.png',dpi=180);fig.savefig(O/'adapter_biology_stress.pdf');plt.close(fig)
text=f'''# 新 SE adapter 生物信号保留与 Parse latent stress 验证

日期：2026-09-09。范围：冻结 C2-only / Multi-cohort adapter 的 biological latent 验证；没有使用 SLE Disease，没有重拟合 adapter，没有 State 推理。

## 结论

扩大拟合细胞数后，adapter 改善了跨数据集的细胞类型迁移，但仍明显低于 Parse 内部基准；SLE/Parse 仍完全可分。**目前不支持把新 adapter 当作已经验证的 State 输入桥接方案。** 同时，donor 几何和真实 Parse latent 扰动方向基本保留，说明它没有大幅破坏这些低阶结构；这两点并不矛盾，也不构成疾病预测可靠性的证明。

![验证概览](adapter_biology_stress.png)

## 1. 独立验证设计

- Adapter 参数、alpha=0.25、donor 划分全部冻结，并记录参数 SHA256。
- Parse 校准 8 donors，验证 Donor2/Donor6/Donor8/Donor10；SLE C2 validation 5 donors，C4 external 44 donors。校准和 SLE 验证身份全局不重叠。
- 只用 Healthy/PBS；六类已核对类型。评估抽样每 donor×类型最多 200，无放回，同一清单用于全部分支。C2 实际 5,344 cells，C4 43,805 cells，Parse 验证 4,800 cells。
- 本次抽样是评估计算量控制，不改变先前使用全部校准细胞拟合的参数。不把 cells 当独立 donor，不对成对 donor 距离给伪独立显著性检验。
- 全部计算在前 2,048 维 biological latent 上，不使用 UMAP 坐标，不混入末尾 10 维 dataset embedding。

## 2. 细胞类型和来源可分性

细胞类型：Parse 校准样本训练最近类中心分类器，预测独立 Parse/SLE 样本，报告 macro F1。它衡量跨域类型结构一致性，不等价于所有细胞功能保留。

来源 AUROC：各细胞类型单独训练 Parse/SLE 二分类器，StandardScaler 和 LogisticRegression 在每个训练折内拟合；两折 StratifiedGroupKFold 按 donor 隔离，固定随机种子；按类型平均 AUROC。验证 donor 可参与交叉验证分类器训练，但从未参与 adapter 拟合。不同分支重训诊断分类器，不是调整 adapter。

{table(m.round(4))}

同一分类器另做三次 Parse 内部 8/4 donor 来源划分，类型平均原始 AUROC：

{table(a.groupby('seed').auc.mean().round(4).to_frame('mean_AUROC').reset_index())}

这是描述性内部参照而非根据 3 次实验估出的正式 gate 阈值。AUROC 低于 0.5 的内部划分应理解为缺乏稳定的跨 donor 来源方向，而非“优于随机的整合”。SLE 全部分支达到 1.0，且类型迁移仍弱，因此问题不能归结为单一 AUROC 阈值过严。线性可分也不能单独证明模型必然预测错误。

## 3. Donor 差异保留

同一类型内，分别对每位 donor 计算 latent 中心；比较所有 donor-pair 距离在变换前后的 Spearman 和距离比。以下按六类型取中位数。

{table(g.round(4))}

这仅是 donor 中心几何保留。原有 donor 差异可能同时含真实生物差异和技术差异，保留不代表它们已被正确区分。也不覆盖稀有状态、通路、疾病亚型或全部单细胞邻域。

## 4. Parse 真实扰动 latent stress

选定上述 4 个独立 Parse donors、6 类细胞、PBS 加 12 个既有 pilot cytokines：IFN-alpha1、IFN-beta、IFN-omega、IFN-gamma、BAFF、APRIL、IL-6、IL-10、IL-21、TNF-alpha、GM-CSF、EGF。每 donor×类型×条件最多 100 cells，保存 source row，真实 perturbed/PBS 均来自 Parse 实测细胞的 SE 编码。

计算原始 delta = mean(perturbed latent) - mean(PBS latent)，再把冻结 SLE-to-Parse adapter **直接**施加在两者上，比较变换后的 delta。

{table(summary.round(5))}

**该测试的解释边界：** 这是把本应作用于 SLE 的映射施加于 Parse 的目标域压力探针，检验真实扰动向量是否被严重扭曲；不是重现未知的 SLE 批次机制，也不是 State 输出的 stress test。

该 diagonal 变换的 delta 有解析关系：

```text
D = 1 + 0.25 * (clip(sd_Parse / sd_SLE, 0.5, 2) - 1)
delta_after = D * delta_before
D 的每维范围为 [0.875, 1.25]
```

平移项对同类型 perturbed/PBS 抵消，且缩放受约束，因此高 cosine 部分来自变换设计本身，不能作为强有力的独立预测证据。此处没有进行旧脚本的 inverse→forward 恢复测试；接近可逆映射的那种测试近乎恒等，不能证明迁移有效。

## 5. 未完成的模型级验证和后续决策

本轮完成生物结构 QC 与真实 Parse latent-response stress，**没有运行冻结 State 模型的输出扰动测试**，因此不声称“State stress-test 通过”。本轮也未拟合新的正式 gate。

建议暂不进入新 adapter 的完整 SLE 90-cytokine 推理主分析。如果仍需模型级 sensitivity test，应单独固定 dataset embedding、同一批 Parse PBS 输入、同一模型权重与随机种子，对 original 与直接变换输入运行 State，并比较预测 delta。即使输出稳定也不能证明 SLE 域有效；结果只能作风险补充，不能抵消当前跨域结构不一致。不要把 inverse→forward 的恒等恢复当作此项验证。

## 6. 回溯文件

结果和日志：`{R}`。

- `validation.log`、`console.log`：主验证记录。
- `parse_internal_reference.log`：内部参照执行记录。
- `biology_metrics.csv`、`donor_geometry.csv`、`parse_internal_domain_reference.csv`：结构验证结果。
- `parse_real_latent_stress.csv`、`stress_summary.csv`：真实扰动压力测试。
- `sle_evaluation_manifest.csv`、`parse_validation_manifest.csv`、`parse_calibration_manifest.csv`、`parse_stress_manifest.csv`：抽样清单。
- `contract.json`：固定参数、donor、条件与 adapter hash。
- `DONE`：仅本轮 QC/latent stress 的完成标记。

脚本位于 `/data/zyfeng/State/Script/sle_external_validation/`：依次为 `validate_multicohort_se_biology.py`、`validate_multicohort_parse_auc_reference.py`、`report_multicohort_se_biology.py`。前两步生成结果及日志，第三步生成本报告与图片。
'''
(O/'multicohort_se_biology_stress_report_zh.md').write_text(text)
print(summary.to_string(index=False));print(g.to_string(index=False));print(O/'multicohort_se_biology_stress_report_zh.md')
