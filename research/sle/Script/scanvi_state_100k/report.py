import json
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_100k_20261008');OLD=R.parent/'scanvi_state_pilot_20261008'
def md(d):
    d=d.round(4).astype(str);return '| '+' | '.join(d.columns)+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(row)+' |' for row in d.to_numpy())
assert all((R/q).is_file() for q in ['TRAIN_COMPLETE.json','PREDICTION_COMPLETE.json','kang/DECODE_COMPLETE.json','kang/MATCHED_BASELINE_COMPLETE.json','SENSITIVITY.json'])
p=pd.read_csv(R/'parse_test_metrics.csv');p=p.groupby(['method','donor','cell_type'])[['cosine','distance_gain']].mean().groupby(['method','donor']).mean().groupby('method').mean().reset_index();p.to_csv(R/'parse_test_summary.csv',index=False)
a=pd.read_csv(R/'rankings.csv');b=pd.read_csv(OLD/'rankings.csv');comp=[]
for co in [2,4]:
    q=a[a.cohort.eq(co)&a.method.eq('State_scANVI')].set_index('cytokine');old=b[b.cohort.eq(co)&b.method.eq('State_scANVI')].set_index('cytokine');assert q.index.nunique()==90;comp.append(dict(cohort=co,rank_correlation_to_3k=float(spearmanr(q.cosine,old.loc[q.index,'cosine']).statistic)))
c=pd.DataFrame(comp);c.to_csv(R/'rank_comparison_3k.csv',index=False)
h=pd.read_csv(R/'training_history.csv');fig,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained');axes[0].plot(h.step,h.train_loss,label='train');axes[0].plot(h.step,h.validation_energy,label='all Donor1 validation');axes[0].legend();axes[0].set_xlabel('Training step');axes[0].set_ylabel('Energy loss');pivot=a[a.method.eq('State_scANVI')].pivot(index='cytokine',columns='cohort',values='cosine');axes[1].scatter(pivot[2],pivot[4],s=15);axes[1].set_xlabel('C2 disease-direction cosine');axes[1].set_ylabel('C4 disease-direction cosine');fig.savefig(R/'training_and_rankings.png',dpi=180);plt.close(fig)
text='''# State-scANVI 100k训练与预测报告

## 合同

冻结balanced6000/scANVI128联合reference，独立seed42从头训练100000步；仍为4层256hidden、32细胞集合的小规模架构，不是原ST+SE大模型。全部合格Donor1组用于固定验证，验证最优checkpoint执行预测；没有使用Kang或SLE挑选checkpoint。训练集合和reference与3000步试验一致，但验证覆盖范围由128组扩大为全部组，因此不是仅步数改变的严格消融。

原跨域mapping gate未通过，本次仍是用户授权的探索性测试，不修改旧gate记录。State输入latent有负值，无decoder路径ReLU已替换为Identity。

## Parse未见供体

'''+md(p)+'\n\n## Kang实际响应：latent\n\n'+md(pd.read_csv(R/'kang/latent_summary.csv'))+'\n\n## Kang实际响应：解码表达\n\n'+md(pd.read_csv(R/'kang/gene_summary.csv'))
text+='''

Kang为8供体3类型、23主分析单元。输入使用原始counts、缺失特征补0；评分使用5631个观测基因，在6000基因总量归一化下计算log1p差值。不同于之前1779HVG，不能直接混表。原始真实效应搬用和经同一decoder的latent效应搬用均保留，用于区分decoder平滑与State收益。主域标签SLE；Parse标签仅敏感性，不按结果选择。

## SLE90因子

排名是标准化latent内的Managed−Healthy疾病方向匹配，非基因空间、非临床药效。C4已被查看且存在可能重复患者，不是全新独立确认集。
'''
for co in [2,4]:text+=f'\n### C{co} 前10\n\n'+md(a[a.cohort.eq(co)&a.method.eq('State_scANVI')].sort_values('disease_mimic_rank').head(10))+'\n'
text+='\n## 排序稳定性\n\n'+md(pd.read_csv(R/'rank_stability.csv'))+'\n\n'+md(c)+'\n\n![训练与排名](training_and_rankings.png)\n\n## 限制\n\n单seed、抽样训练，不能依据训练步数宣称性能提高。需比较Kang两种搬用基线、绝对表达误差和不同供体表现。SLE没有90因子真实刺激测量，稳定排名可能反映几何偏好或共同偏差，不能把前几名直接解释为可靠治疗靶点。技术标签及重复ID敏感性见SENSITIVITY.json，未完成跨研究临床身份核验。\n\n## 追溯\n\ncontract.json、training_groups.csv、validation_groups.csv记录合同；best.pt为验证最优、last.pt含优化器与随机状态可续训。logs/pipeline.*.log记录各阶段；kang目录保存真实响应对比。\n'
(R/'State_scANVI_100k_report_zh.md').write_text(text);(R/'PIPELINE_COMPLETE.json').write_text(json.dumps({'status':'completed','training_steps':100000,'scientific_status':'exploratory','all_rankings_have_90':True},indent=2));print('REPORT COMPLETE')
