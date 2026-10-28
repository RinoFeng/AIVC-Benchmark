from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
B=Path('/data/zyfeng/State/results/sle_external_validation_20260831');K=B/'scanvi_state_kang_20261008';R=B/'scanvi_state_pilot_20261008/kang'
g=pd.read_csv(R/'gene_summary.csv');l=pd.read_csv(R/'latent_summary.csv');f=pd.read_csv(R/'gene_metrics.csv',dtype={'donor':str});d=f[f.eligible].groupby(['method','donor'])[['cosine','distance_gain','signed_top100']].mean();rows=[]
for metric in ['cosine','distance_gain','signed_top100']:
    delta=(d.loc['State_scANVI',metric]-d.loc['Parse_latent_transfer_decoded',metric]).to_numpy();rng=np.random.default_rng(42);ci=np.quantile(rng.choice(delta,(10000,len(delta)),replace=True).mean(1),[.025,.975]);rows.append(dict(metric=metric,state_minus_matched_baseline=delta.mean(),ci_low=ci[0],ci_high=ci[1],positive_donors=int((delta>0).sum())))
c=pd.DataFrame(rows);c.to_csv(K/'paired_state_vs_matched_baseline.csv',index=False)
fig,axes=plt.subplots(1,2,figsize=(13,5),layout='constrained');methods=['Parse_train_transfer','Parse_latent_transfer_decoded','State_scANVI'];labels=['Parse real effect','Parse latent + decoder','State + decoder']
for ax,col in zip(axes,['cosine','distance_gain']):
    for i,m in enumerate(methods):
        v=d.loc[m,col];ax.bar(i,v.mean(),color=['#999999','#c7a165','#15808b'][i],alpha=.6);ax.scatter(i+np.linspace(-.1,.1,len(v)),v,color='black',s=15)
    ax.set_xticks(range(3),labels,rotation=12);ax.set_title(col);ax.axhline(0,color='gray',lw=.7)
fig.suptitle('Kang measured IFN-beta response: frozen scANVI-State pilot\nObserved5631 genes; dots are eight donor means',fontsize=13);fig.savefig(K/'kang_gene_comparison.png',dpi=180);plt.close(fig)
def md(df):
    t=df.round(4).astype(str);return '| '+' | '.join(t.columns)+' |\n| '+' | '.join(['---']*len(t.columns))+' |\n'+'\n'.join('| '+' | '.join(r)+' |' for r in t.to_numpy())
lf=pd.read_csv(R/'latent_metrics.csv');n=lf[['cell_type','n_parse_reference_donors']].drop_duplicates();fit=pd.read_csv(B/'scanvi_joint_reference_allpert_20260928/models/latent_128/sle_fit_selected_cells.tsv.gz',sep='\t');meta=pd.read_csv(K/'metadata.tsv.gz',sep='\t');shared=sorted(set(fit.donor.astype(str))&set(meta.donor.astype(str)))
text='''# Kang IFN-beta实际响应验证与100k训练启动审查

## 已完成内容

冻结此前scANVI balanced6000/128维联合reference和3000步State pilot的最佳checkpoint（2750步），重新从GEO原始counts读取Kang8供体3细胞类型数据。全部8977个细胞编码，4440 control用于预测，23个主分析供体×类型单元（每arm至少20）；低细胞数的1个单元保留但不进入主汇总。所有对照细胞均使用、集合最大32，PBS和IFNB完全相同细胞/分组。

没有用Kang刺激组训练encoder、State或选择checkpoint。标签SLE为预先约定主域，Parse为敏感性。本checkpoint两种encoder标签产生相同结果，不表示两个真实实验域已经等价。

## 基因空间与公平基线

输入6000基因中5631在Kang被观测，369缺失输入置0；scANVI读入原始counts而非log表达。逐细胞解码State latent，设decoder的SLE batch和library10000，再log1p；真实counts也在同6000基因总量归一化后log1p，评分只使用5631观测基因。

所以这里不是旧1779HVG口径，不能直接与旧Kang表格比高低。所有delta均为均值表达差，不是正式DEG显著性检验。

必须同时比较三种参照：不变化；Parse训练供体真实表达效应直接搬用；Parse训练供体真实latent效应加到Kang control后使用同一scANVI decoder。后者隔离decoder平滑的贡献，是评估State附加价值的重要基线。

## 解码后真实响应表现

'''+md(g)+'\n\n![Kang响应对比](kang_gene_comparison.png)\n\n## Latent响应表现\n\n'+md(l)+'\n\n## State相对decoder匹配基线的配对差值\n\n'+md(c)+'''

先供体内类型平均，再8供体等权。区间为供体bootstrap10000次，只作小样本探索性描述，未多重比较校正。

## 结论

State解码后的cosine0.618、误差改善率19.9%，高于原始表达效应搬用；但同样解码的latent搬用已达到cosine0.616、改善率18.9%。因此主要改善不能全部归功于State，额外收益很小。latent中State的方向和误差恢复反而略弱于真实效应搬用。

State绝对表达预测（预测IFNB−实际control）误差改善率约−106.8%，说明配对预测PBS相减能消掉较大的基底重建偏差，绝不能据此说预测表达状态整体准确。

## 工程审查

原始barcode crosswalk、整数counts、基因顺序、无重复细胞、23主分析单元、训练专用scaler、Parse供体划分、reference只用C1-C3 Healthy、同PBS重复预测误差、signed latent不截断及输出有限性均检查。AUDIT.json记录实际断言结果。

首次试运行发现：3类query直接初始化6类scANVI checkpoint造成标签维度冲突；改为用完整参考标签加载，再转移query registry。Parse抽样集中并非每类IFNB都覆盖8供体，因此基线按实际可配对训练供体等权，不伪造缺失组。两项已修复后完整重跑。参考每类供体数如下：

'''+md(n)+f'\n\nKang供体ID与scANVI reference Healthy拟合ID的字符串交集：{shared}。ID核对不是跨研究临床身份验证。\n'+'''
## 100k方案

独立输出scanvi_state_100k_20261008，从seed42重新训练100000步，不覆盖3000步结果。保持4层256hidden、32细胞集合、batch8、energy loss与AdamW lr3e-4；不是原ST+SE大模型。全体合格Donor1组用于固定验证，取验证energy最优checkpoint；不用Kang/SLE挑checkpoint。每1000步保存best和带优化器/随机状态的last用于续训，checkpoint原子落盘并有进程锁。

顺序自动运行：训练→Parse未见供体测试和SLE90因子排名→Kang latent/解码表达/decoder匹配基线→元数据敏感性→图表与报告。复用冻结SLE编码，不重复占用大量空间。

启动审查通过仅代表工程正确，不代表旧mapping gate或临床可靠性已通过。100k用于检验是否存在训练不足，可能改善、无改善或过拟合；必须依据后续实际响应结果判断。

脚本：`/data/zyfeng/State/Script/scanvi_state_100k/run.sh`。运行日志、进度和启动记录位于`/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_100k_20261008/`。
'''
(K/'Kang_scANVI_State_validation_zh.md').write_text(text);print(c.to_string(index=False));print('REPORT COMPLETE')
