from adapter_pilot import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def markdown(df):
    t=df.reset_index().astype(str); cols=list(t.columns)
    return "| "+" | ".join(cols)+" |\n| "+" | ".join(["---"]*len(cols))+" |\n"+"\n".join("| "+" | ".join(row)+" |" for row in t.to_numpy())
s=pd.read_csv(OUT/'summary.csv').set_index('method');d=pd.read_csv(OUT/'donor_macro.csv');f=pd.read_csv(OUT/'all_metrics.csv')
aud=pd.concat([pd.read_csv(OUT/f'{b}_audit.csv') for b in ['ST_HVG','ST_SE']]);au=aud.groupby('method').negative_fraction.agg(['mean','max'])
for b in ['ST_HVG','ST_SE']:
    fit=pd.read_csv(OUT/f'{b}_fit_cells.csv',dtype={'test_donor':str,'fit_donor':str});assert not fit.test_donor.eq(fit.fit_donor).any()
    m=pd.read_csv(OUT/f'{b}_manifest.csv');assert len(m)==(96 if b=='ST_HVG' else 144);assert not m.duplicated(['donor','cell_type','method']).any()
assert f[f.eligible].groupby('method').size().eq(23).all()
fig,axes=plt.subplots(1,2,figsize=(16,9),layout='constrained')
for ax,col,title in zip(axes,['cosine','relative_l2_gain'],['Effect direction (cosine)','Error reduction vs no change']):
    for i,method in enumerate(s.index):
        y=d.loc[d.method.eq(method),col].to_numpy();color='#007c83' if method.startswith('ST_SE') else '#b36b32' if method.startswith('ST_HVG') else '#777777'
        ax.scatter(y,np.full(len(y),i)+np.linspace(-.12,.12,len(y)),s=18,color=color,alpha=.65);ax.scatter(s.loc[method,col],i,marker='D',s=45,color=color)
    ax.set_yticks(range(len(s)),s.index if ax==axes[0] else ['']*len(s));ax.invert_yaxis();ax.axvline(0,color='gray',lw=.7);ax.set_title(title,fontsize=15);ax.grid(axis='x',alpha=.2)
fig.suptitle('Kang IFN-beta: control-only leave-one-donor-out adapters\nDots: eight donors; diamonds: donor macro mean',fontsize=16)
fig.savefig(OUT/'adapter_comparison.png',dpi=180);plt.close(fig)
ct=f[f.eligible].groupby(['method','cell_type'])[METRICS].mean();ct.to_csv(OUT/'celltype_summary.csv')
text='''# Kang IFN-beta：既有域适配方法的外部响应测试

## 目的与设计

检验之前 SLE 的输入域适配思路是否改善真实外部 IFN-beta 响应预测，而不是只看校正后是否更像 Parse。没有更新 State 或 SE encoder 权重，也没有直接复用 SLE 拟合参数。

8 位患者留一验证：每轮只用另外7人的未刺激细胞拟合 adapter，待预测患者不参与拟合。按细胞类型拟合，各拟合患者等量抽样（每类上限256，受最少细胞患者限制）；预测细胞与原测试完全一致。参考是 Parse Donor3/4/6 各256个 PBS细胞/类型。参考并非仅训练集。

所有分支都不使用 Kang IFNB 细胞拟合或选择超参数。两种强度0.25和1全部报告；这是看到原始结果后的探索性扩展，不是预注册独立确认。评价为1779个共同观测HVG、23个主要患者×类型单元，先患者内平均再8患者等权平均。

## 方法

- PCA shift：在 Parse PBS 拟合32维PCA，将输入主成分向 Parse均值平移；保留正交残差。
- PCA CORAL：在上述空间增加协方差白化/着色，协方差收缩0.5。公式为 z'=z+α[μP−μK+(z−μK)(A−I)]，A=CK^(-1/2)CP^(1/2)。
- SE diagonal：前2048生物维逐维平移缩放，z'=z+α[μP−μK+(z−μK)(s−1)]，s=clip(σP/σK,0.5,2)。
- SE最后10个dataset坐标保持原值，隔离生物latent变换的影响。HVG仅变换1779个观测基因，缺失基因仍为0；HVG输入截到[0,14]，latent允许负值。
- 输出比较预测IFNB−预测PBS，与原始Kang真实表达差比较；没有用刺激数据拟合输出逆映射。

## 全部结果

误差改善率=1−||真实delta−预测delta||/||真实delta||，负值表示不如不变化。signed_top100是效应排序方向恢复，不是显著DEG precision。

'''
text+=markdown(s.round(4))+'\n\n![不同adapter的患者级结果](adapter_comparison.png)\n\n## HVG输入负值截断\n\n'+markdown(au.round(4))
text+='\n\n## 分细胞类型\n\n'+markdown(ct[['cosine','relative_l2_gain']].round(4))
text+='''

## 解释边界

- adapter校正均值/方差不等于验证了生物学信号保留；本轮未重新执行完整Parse多扰动stress-test，因此不得称为已通过全部gate。未通过旧SLE gate的同类方法在这里也只是敏感性分析。
- 留一患者避免把该患者用于adapter拟合，但各折共享拟合患者，bootstrap区间仅作描述。不能从多个分支中挑最高者后宣称独立验证成功。
- HVG截断可能改变零值和表达结构；SE潜空间缩放可能改变decoder可解释的生物方向。输出未做逆变换，评价的是完整原样输出效应的外部恢复。
- 仅一个干预、三个细胞类型；NK标签较粗。患者特异性与90 cytokine推广仍需另外验证。
- 既有Parse真实效应基线截断负表达后的误差改善率约8.3%，也应作为更强的辅助参照。

## 可复现文件

- `CONTRACT.md`：合同与局限。
- `run.*.log`：完整执行日志。
- `ST_*_fit_cells.csv`：每折拟合细胞和患者，验证测试患者被排除。
- `ST_*_reference_rows.csv`：参考PBS行号。
- `ST_*_means.npz` / `ST_*_manifest.csv`：预测表达均值及对应方法、患者、类型。
- `all_metrics.csv` / `donor_macro.csv` / `summary.csv` / `paired_vs_unanchored.csv`：全部评分和配对差值。

执行：`bash /data/zyfeng/State/Script/kang_ifnb_transfer/run_adapters.sh`；图表：`/home/ziyao_feng/miniforge3/envs/state_env/bin/python /data/zyfeng/State/Script/kang_ifnb_transfer/report_adapters.py`。
'''
text += "\n\n## 本轮结论与下一步\n\nST+HVG的PCA-CORAL(α=1)将cosine从0.180提高到0.523，误差改善率从−8.5%提高到+6.0%，signed top100从0.288提高到0.352；提示输入域差异确实影响HVG表现。但改善率仍未超过Parse真实效应基线6.8%（非负版本8.3%）。\n\nHVG各分支约33%–34%的观测基因×细胞输入条目被负值截断，单个患者类型最高约37.4%。这是条目比例，不是细胞比例；当前尚未量化负值幅度与生物扰动保留，不能把分数改善当作安全适配已成功。\n\nST+SE强校正总体退化：diagonal(α=1)cosine仅0.195、改善率−0.9%；弱PCA-CORAL(α=0.25)改善率5.5%相较未校正5.1%仅小幅变化，cosine没有提升。因此旧SLE中较可解释的diagonal不保证在Kang中更有效。\n\n建议先验证HVG-CORAL的截断幅度、Parse真实多扰动stress test及输入/输出映射一致性，再用新的独立供体或外部数据确认；不以本轮最高分直接决定生产adapter。SE保留unanchored和弱CORAL为敏感性分支，不推荐强制全量对齐。\n"
(OUT/'Kang_adapter_report_zh.md').write_text(text)
(OUT/'VALIDATION.json').write_text(json.dumps({'no_test_donor_in_fit':True,'predicted_contexts_per_method':24,'primary_contexts_per_method':23,'state_weights_frozen':True},indent=2))
print(s.to_string());print(au.to_string())
