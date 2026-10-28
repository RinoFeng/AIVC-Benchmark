from pathlib import Path
import sys,json
import numpy as np,pandas as pd
O=Path(__file__).resolve().parents[1]/sys.argv[1];model='SAMS_VAE' if sys.argv[1]=='Norman' else 'CODEX';contract=json.loads((O/'shared/READY.json').read_text());parts=[]
for f in contract['folds']:
 p=O/'runs'/model/f;assert (p/'EVAL_COMPLETE.json').exists();t=pd.read_csv(p/'metrics.csv');t['fold']=f;t['task']='single_to_combination' if f=='singles' else 'unseen_pair';t['model']=model;parts.append(t)
a=pd.concat(parts,ignore_index=True);dest=O/'report';dest.mkdir(exist_ok=True);a.to_csv(dest/'all_groups.csv',index=False)
metrics=['delta_cosine','delta_rmse','identity_rmse','A_only_rmse','B_only_rmse','additive_rmse','gain_absolute_vs_additive','interaction_model_intrinsic_rmse','zero_interaction_rmse','deg_precision','deg_recall','real_deg','pred_deg','energy_pca_biased','sliced_wasserstein_pca']
main=a[a.coverage.eq('four_arms_ge20')];pair=main.groupby(['task','pair'])[metrics].mean();pair.to_csv(dest/'pair_macro.csv');macro=pair.groupby('task').mean();macro.to_csv(dest/'macro.csv')
# Each pairing occurs once in each task; compare only common supported pairs.
s=pair.reset_index();pivot=s.pivot(index='pair',columns='task',values='delta_rmse').dropna();pivot['rmse_improvement_from_combo_training']=pivot.single_to_combination-pivot.unseen_pair;pivot.to_csv(dest/'paired_task_difference.csv')
def table(df):
 return '| '+' | '.join(map(str,df.columns))+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(f'{v:.4f}' if isinstance(v,float) else str(v) for v in row)+' |' for row in df.itertuples(index=False,name=None))
report=f'''# {sys.argv[1]} 组合预测首轮执行结果

模型：{model}，seed42。该首轮不是全部模型比较。完整任务合同与划分见../shared/READY.json和frozen_splits.json。

## 任务与评估

单因子任务排除所有组合训练；未见组合任务对无序组合整体留出，并另留验证组合。训练预算提前固定，验证保留但本轮没有用其选择超参数或checkpoint。共同2000基因及PCA100仅在训练对照/单因子中拟合，排除验证细胞和所有组合。预测只读取同context训练control，最多128细胞，逐组合固定seed；训练使用全部划分内细胞。

宏平均先在每组合内平均context，再组合等权。Norman的GEM是技术批次而非患者；ComboSciPlex只有A549，剂量时间未确认，不能解释为严格药理协同。

## 四臂至少20细胞的主表

{table(macro.reset_index())}

全部低覆盖与缺臂组保留在all_groups.csv，不补零。主要对照是不变化、实测A、实测B、单因子加和；baseline仅使用训练行的对照和单因子。基线不是看测试AB后挑选最好A/B。

## 两档任务的配对变化

共同可评组合数：{len(pivot)}。加入其他组合训练后的RMSE差值见paired_task_difference.csv，正数代表比仅单因子训练改善。不能用该差值反过来调整本轮超参数。

## 边界

DE为每臂等量、最多128预测细胞约束下的3次Mann-Whitney/BH检验，并非原生cell-eval。生成数量不等于生物重复数量。交互定义依赖log1p归一化尺度，恢复表达不等于恢复功能协同。尚需多seed、更多模型及生成control校准，不能宣布模型具有一般组合预测能力。
'''
(dest/'report_zh.md').write_text(report);print('REPORT',dest,flush=True)
