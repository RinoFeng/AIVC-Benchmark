"""Append audited formal-model SLE90 evidence to the synthesis report."""
from pathlib import Path
import json, shutil, hashlib, csv, datetime, os
import pandas as pd
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008')
A=R/'state/sle/analysis'; S=R/'state/sle'; O=Path('/data/zyfeng/State/results/summary/sle_external_validation_20260831/SLE_mapping_review_20261009')
J=json.loads((A/'analysis_summary.json').read_text());summary=pd.read_csv(A/'cohort_summary.csv');corr=pd.read_csv(A/'ranking_correlations.csv');rank=pd.read_csv(A/'rankings_with_consistency.csv');identity=pd.read_csv(A/'identity_sensitivity_summary.csv');scope=pd.read_csv(A/'prediction_scope.csv');parse=pd.read_csv(R/'state/parse_test_summary.csv')
def table(df):
 def f(x):
  if pd.isna(x):return 'NA'
  if isinstance(x,float):return f'{x:.4f}'
  return str(x).replace('|','/')
 return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(f(v) for v in row)+' |' for row in df.itertuples(index=False,name=None))+'\n'
parts=['# 全类型原规模scANVI-State：SLE90因子预测结果更新','\n生成时间：'+J['generated_at'], '''
## 1. 范围与验证边界

正式150k训练已完成；本轮为该正式模型的全合格Healthy细胞推理，科学解释仍是探索性，不是通过外部干预验证的应用。Reference固定17,517基因/128维，State使用Parse validation选定的step135000；没有按疾病分数选择checkpoint或重拟合adapter。State是8层hidden768，推理集合≤512，每一干预与PBS使用相同Healthy细胞及seed42分组。

- 输入共395,601 cells、99个Healthy donor标签（含ICC_control，不能称99位独立受试者）、14种已匹配类型、1801个cohort×donor×类型；不设细胞数cap。
- SLE全Healthy共486,418 cells，90,817个未兼容/不确定类型Healthy细胞不送入State，未强行标注；未知类型计入排除表。
- Reference曾使用合格C1–C3 Healthy，因此其来源域并非全部未见数据；C4被历史研究多次查看，不能称新的盲测。
- Disease从未用于adapter/模型选择，但用于形成排名评价目标，这是观察性病例对照方向比较，不是刺激真值。

### 实际预测覆盖
''',table(scope),f'\n有{J["contexts_below20_controls"]}个预测context少于20个control cells；保留全量主结果，并提供低支持标记和敏感性表。各cohort donor数不可直接相加为唯一donor。', '''
## 2. 先看Parse内部真实干预评估

以下在新模型自己的标准化128维latent评分，不能直接与旧6k/128维表示的分数比较。先在donor×类型内平均cytokine，再类型平均、donor平均。
''',table(parse),'''
正式State平均cosine及distance gain低于Parse训练donor真实效应搬用。State平均gain为负，说明在该评价口径下平均未优于不变化。这个结论约束SLE排名的可信度，不能因为模型训练更大就升级为已验证预测。旧六类型Kang实验并不是此新模型的Kang测试，新合同外部响应验证仍未完成。

## 3. 疾病目标与90因子主结果

对每个cohort×类型，先计算各患者的平均latent，再对患者等权平均，得到Managed/Flare−Healthy；预测是cytokine−预测PBS。每因子先Healthy donor等权，再类型等权。C1只有Healthy，不构造跨cohort疾病delta；其预测供跨cohort效应稳定性分析。C3 Managed人数很少，单独标记为低功效。Treated不纳入本轮排名。

下面positive_gain是90个汇总因子中gain>0的数目；positive_reversal_gain仅是将预测向量取反的几何敏感性，不是疾病细胞真实给药预测。effect_norm是预测向量绝对范数，effect_norm_ratio才是相对疾病向量的幅度比。
''',table(summary), '\n### 各目标前十名\n']
for (co,target),g in rank.groupby(['cohort','target']):
 parts += [f'\n#### C{co} {target}\n', table(g.nsmallest(10,'rank_cosine')[['cytokine','rank_cosine','cosine','distance_gain','effect_norm_ratio','top10_fraction','positive_cosine_fraction']])]
parts += ['''
## 4. 稳定性与敏感性

- C2/C4共同类型比较避免类型组成差异；另按旧六类重新聚合，与旧3k/100k分支比较秩相关。新旧reference不同，绝对分数和latent向量不可直接横比。
- C4排除与C2 Managed精确匹配donor ID后重新构建疾病signature，不重训或重新预测。该分析仍不能排除未解析身份别名，也不是完全独立Healthy来源。
- 每位Healthy donor的可用类型等权得到其排名，报告Top10比例；它反映输入donor稳定性，不是Managed患者级疗效，也不是独立病人真值验证。
- 同一cohort的所有预测donor共享群体疾病signature，相关性并非独立重复；Healthy也参与定义基线，需要避免把自相关当准确率。
''',table(corr),'''
### 特殊身份敏感性

99个donor标签中包含ICC_control，涉及1276 cells、14 contexts。将其从Healthy疾病基线及预测聚合两端同时排除后，为98个donor标签、394325 cells、1787 contexts；身份别名仍需交叉表才能完全排除。C4总排名相关0.9981，但第二、第三名改变，故IL-35第二名不应被视为稳健独立患者结论。IFN-alpha1第一名保持，所有汇总gain仍负。
''',table(identity),'''
### 主要解释

1. C2 Managed与C3 Flare均以IFN-alpha1/omega/beta居前，提供可解释的疾病方向参照，但不是致病因果证明。
2. 四组目标共360个因子汇总均无正distance gain，反向几何gain也无正值；注意这是聚合结论，不能说每位donor每个类型均为负。
3. C2 IFN-alpha1 cosine约0.229、效应norm比约1.50；C4约0.196/1.92。方向相似度有限且幅度偏大，共同导致gain为负。
4. 与旧六类3k/100k排名相关仅约0.18–0.35，表示/模型/覆盖同时改变，不能归因成某一个因素。
5. 去除小control contexts后C4前三为IFN-alpha1、IL-12、IFN-lambda3；少细胞敏感性未改变全无正gain的判断，但改变局部名次。
6. C1/C4同类型同因子平均预测向量cosine中位约0.757，C2/C4约0.899，显示来源敏感性仍存在；这些不是外部真值准确率。

## 5. 文件与质量检查

- `prediction_contract.json`记录checkpoint、reference、scaler、元数据SHA-256及固定推理合同。
- `prediction_manifest.csv`逐context细胞数已与原始metadata核对；没有静默减少细胞或类型。
- `predicted_deltas.npz`包含1801×91×128向量；全部有限值，PBS差分为0。
- `rankings.csv`主表已由逐donor×类型分数独立重算一致。
- `analysis/rankings_with_consistency.csv`完整90排名、幅度和donor一致性。
- `analysis/rankings_min3_donor_support.csv`及`rankings_min3_donors_min20_controls.csv`为低支持敏感性，不替换主分析。
- `analysis/C4_nonoverlap_target_scores.csv`保存C4去重目标结果。
- `analysis/predicted_delta_cross_cohort_stability.csv`比较同类型同因子的C1/C2/C3/C4平均预测向量方向，不依赖疾病signature。

## 6. 解释边界

当前结果适合检验表示与模型如何影响候选排序，不支持宣称已找到因果靶点或有效阻断策略。正cosine是同疾病方向；低gain意味着方向之外的幅度或正交误差仍有问题。完整模型是否优于旧pilot，必须在相同数据、评价空间和强基线下另做对照；不能只比较两张排名表的第一名。

未重新拟合UMAP，未把旧六类joint-reference图片当作新全类型mapping图。本轮没有新Kang验证。
''']
text='\n'.join(parts)
text+='\n## 7. 图表\n\n![训练与Parse内部评估](formal_training_parse.png)\n\n![SLE90因子分布和排名稳定性](formal_sle90_summary.png)\n'
report=A/'SLE90_formal_model_results_20261009_zh.md';report.write_text(text)
for src,dest in [('formal_training_parse.png','24_formal_training_parse.png'),('formal_sle90_summary.png','25_formal_sle90_summary.png')]:shutil.copy2(A/src,O/'figures'/dest)
# Back up the synthesis once; leave history in section 15.2 explicitly dated.
p=O/'SLE_mapping_and_State_testing_comprehensive_report_20261009_zh.md'
backup=p.with_suffix('.before_sle90.md')
if not backup.exists():shutil.copy2(p,backup)
s=p.read_text();s=s.split('\n<!-- SOURCE_INDEX -->')[0]
s=s.split('\n<!-- FORMAL_SLE90_UPDATE -->')[0]
s=s.replace('**资料截止：2026-10-09。**','**资料截止：2026-10-09；本轮新增正式模型SLE90结果，见第18节。**')
s=s.replace('7. **最新全类型、全量可用细胞、原规模State实验尚未完成。** scVI已完成；scANVI修复NaN后续跑。旧六类/小模型结果不能替代本次结果，也不能代表原规模模型性能上限。','7. **最新全类型reference、原规模150k State、Parse评估及SLE90预测均已完成。** 新模型Parse cosine=0.4456、gain=−0.0256，低于真实训练效应搬用基线；SLE结果仍为探索性，具体见第18节。旧六类Kang结果不可代替该新模型的外部验证。')
s=s.replace('| 全类型原规模训练 | 正在运行 | 等待结果，不能提前判断成功/失败 |','| 全类型原规模训练与SLE90预测 | 已完成，Parse未超强基线 | SLE候选探索；新模型外部干预验证未完成 |')
s=s.replace('独立新reference与原规模State，仍在运行','独立新reference与原规模State，已完成；最新结果见第18节')
s=s.replace('## 15. 最新全类型、原规模正式实验进度','## 15. 最新全类型、原规模正式实验合同与历史进度\n\n**更新：以下15.2保留上午历史快照；正式训练及SLE预测现已完成，请以第18节为准。**')
s=s.replace('| 正式扩展 | 全类型、全量可用细胞、原规模State | 15 | reference运行中，未有正式预测结论 |','| 正式扩展 | 全类型、全量可用细胞、原规模State | 15、18 | 已完成；Parse不及强基线，SLE排名为探索性 |')
s=s.replace('尚未完成的正式原规模实验支持已有排名','仅凭正式原规模实验完成就证明已有排名可靠')
s=s.replace('1. 完成正式reference并检查有限性、标签合同、抽样覆盖，保留全部失败和恢复记录；工程通过后再进入State。','1. 正式reference、编码及训练已完成；保留数值恢复和覆盖审计，先解释新模型在Parse不及强基线的原因。')
s=s.replace('4. 才开展正式SLE90因子排名，保留多数负gain、跨空间不稳定及低覆盖类型；将其作为候选形成而非药效验证。','4. SLE90已作为明确标注的探索分支执行；在外部功能验证完成前，不升级为可靠药效或靶点结论。')
s=s.replace('23张图中，1–22为原有结果，23为已有数值的重新展示。','现共25张图：1–22为原有结果，23为旧评分重绘，24–25为本轮正式模型训练/Parse及SLE90结果。')
link=os.path.relpath(report,O)
update='\n<!-- FORMAL_SLE90_UPDATE -->\n## 18. 正式全类型模型完成后的SLE90更新\n\n详见[本轮完整结果报告]('+link+')。[R29]\n\n'
update+='### 18.1 执行与范围\n\nReference、全量编码、150k State和Parse评估已完成；冻结step135000后完成395,601个Healthy细胞、99个donor标签（含ICC_control）、14类、1801个context的90因子预测。未知类型不强配。SLE输入编码覆盖全体不等于全部细胞类型可安全预测；本轮属于正式模型上的探索性推理，不因规模增大而自动通过迁移gate。\n\n'
update+='### 18.2 Parse内部结果\n\n'+table(parse)+'\n![正式训练与Parse评估](figures/24_formal_training_parse.png)\n\nState在Donor3/4/6的cosine与gain均低于真实效应搬用；平均gain为负，限制后续临床解读。未对新模型完成Kang验证，不能沿用旧模型的外部验证分数。\n\n'
update+='### 18.3 SLE分数与排名\n\n'+table(summary)+'\n![正式SLE90分数与稳定性](figures/25_formal_sle90_summary.png)\n\n'
update+='### 18.4 共同类型、旧模型与C4目标去重敏感性\n\n'+table(corr)+'\n**特殊身份敏感性：** ICC_control涉及1276细胞、14个context，不应视作独立健康受试者。两端排除后保留98个donor标签、394325细胞；C4排名相关0.9981，但前三变为IFN-alpha1、IFN-lambda3、IL-12。\n\n'+table(identity)+'\n共同六类型只控制部分覆盖差异，旧新reference仍不同，秩相关不是预测准确率。C4 target去重按精确ID，不能保证别名全部解析。\n\n'
update+=f'### 18.5 可靠性结论\n\n**方向参照与准确预测必须分开：** C2 Managed和C3 Flare均以IFN-alpha1/omega/beta居前；C4也以IFN-alpha1第一，但其他前列名次对ICC和低细胞数处理敏感。四组目标合计360个因子汇总均无正distance gain或反向gain，不能称已模拟或逆转疾病。C2/C4 IFN-alpha1的cosine约0.229/0.196，norm比约1.50/1.92，方向及幅度误差并存。新旧六类型排名相关仅约0.18–0.35，显示结果仍强依赖表示与训练合同。\n\n全部预测缓存为有限值，逐context细胞覆盖及主排名重算核对通过。{J["contexts_below20_controls"]}个context不足20 control cells，另有低支持敏感性表；未删除或偷偷改变全量主结果。正/反向gain均是几何指标，不是治疗效应。本轮结果应用于候选假设和模型诊断，不能据第一名推断因果或阻断疗效。\n'
p.write_text(s.rstrip()+'\n'+update)
sources=json.loads((O/'sources.json').read_text());sources['R29']=str(report);(O/'sources.json').write_text(json.dumps(sources,ensure_ascii=False,indent=2))
with (O/'evidence_manifest.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'));fields=list(rows[0])
rows=[r for r in rows if r['id'] not in ['R29','F24','F25']]
for key,src,local in [('R29',report,''),('F24',A/'formal_training_parse.png','figures/24_formal_training_parse.png'),('F25',A/'formal_sle90_summary.png','figures/25_formal_sle90_summary.png')]:rows.append(dict(id=key,kind='report' if key=='R29' else 'figure',source=str(src),sha256=hashlib.sha256(src.read_bytes()).hexdigest(),mtime=datetime.datetime.fromtimestamp(src.stat().st_mtime).isoformat(),local_copy=local))
with (O/'evidence_manifest.tsv').open('w') as f:w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
print(report);print(p)
