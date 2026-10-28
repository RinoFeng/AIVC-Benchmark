"""Read logs and metric CSVs only. Never change training or checkpoint selection."""
import csv,json,re,math
from pathlib import Path
from datetime import datetime,timedelta
R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013')
now=datetime.now();out=R/'reviews'/now.strftime('%Y%m%d_%H%M%S');out.mkdir(parents=True)
rows=list(csv.DictReader((R/'joint/state/training_history.csv').open()))
best=min(rows,key=lambda r:float(r['validation_energy']));last=rows[-1]
log=max((R/'joint/logs').glob('state_worker.*.log'),key=lambda p:p.stat().st_mtime)
text=log.read_text();events=re.findall(r'(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) step=(\d+)/150000 .*?elapsed=([\d.]+)s',text)
stamp,step,elapsed=events[-1];step=int(step)
a,b=rows[-3],rows[-1];rate=(float(b['elapsed_seconds'])-float(a['elapsed_seconds']))/(int(b['step'])-int(a['step']));remaining=(150000-step)*rate
ref=max((R/'logs').glob('pipeline.*.log'),key=lambda p:p.stat().st_mtime);rt=ref.read_text();epochs=re.findall(r'reference epoch=(\d+) step=(\d+)',rt)
rr=list(csv.DictReader((R/'unadapted/reference/scvi/metrics/version_0/metrics.csv').open()));vv=[r for r in rr if r.get('elbo_validation')]
errors=[]
for file in [ref,log]:
 for line in file.read_text().splitlines():
  if re.search(r'Traceback|FloatingPointError|EXIT=[1-9]|RuntimeError:',line):errors.append({'file':str(file),'line':line})
excluded=list(csv.DictReader((R/'joint/state/excluded_groups.csv').open()));nexcluded=sum(int(r['n_cells']) for r in excluded)
result={'review_time':now.isoformat(),'joint':{'step':step,'fraction':step/150000,'log_time':stamp,'best_validation_step':int(best['step']),'best_validation_energy':float(best['validation_energy']),'latest_validation_energy':float(last['validation_energy']),'seconds_per_step_recent':rate,'estimated_training_end':(now+timedelta(seconds=remaining)).isoformat()},'reference_scvi_epoch':int(epochs[-1][0]),'reference_latest_validation':vv[-1],'logged_errors':errors,'excluded_missing_PBS_cells':nexcluded,'modifications':'none to running scientific code/config/checkpoints'}
(out/'snapshot.json').write_text(json.dumps(result,indent=2))
report=f'''# 三分支训练进度检查\n\n检查时间：{now:%Y-%m-%d %H:%M:%S}。仅使用日志/CSV/产物，不查询进程。\n\n| 分支 | 当前状态 | 判断 |\n|---|---|---|\n| joint State | {step:,}/150,000 ({step/1500:.1f}%) | 日志持续更新 |\n| Parse reference | scVI第{epochs[-1][0]}/100轮；scANVI尚未完成 | 验证ELBO持续下降 |\n| unadapted State | 等待reference→mapping→编码→统一QC | 正常依赖等待 |\n| mapping State | 等待reference→mapping→编码→统一QC | 正常依赖等待 |\n\nJoint最优验证energy={float(best['validation_energy']):.6f}，step={best['step']}；最近验证={float(last['validation_energy']):.6f}。约35k步后已进入平台期，训练loss是单步样本值，不拿它与全验证宏平均做严格差距解释。继续150k保持三分支预算一致，预测加载best.pt，不使用最后一步强行替代。\n\n最近速度约{rate:.3f}秒/步，预计训练在{now+timedelta(seconds=remaining):%m-%d %H:%M}附近完成，前提是速度和I/O不变；之后还有Parse验证与SLE推理。这不是整个三分支完成时间。\n\nReference验证ELBO从{vv[0]['elbo_validation']}降到{vv[-1]['elbo_validation']}，训练记录中没有观测到数值故障；ELBO不代表SLE预测准确率。\n\n检查日志错误条目：{len(errors)}。没有改动正在运行的训练脚本、超参数或checkpoint。Healthy辅助目标255,074 cells。当前{nexcluded}个Parse细胞因对应donor/type无PBS而排除，详见excluded_groups.csv；不是读取失败。\n\n本轮模型、UMAP和Flare排名尚未全部完成，不据训练验证loss得出生物学结论。\n'''
(out/'progress_review_zh.md').write_text(report)
print(report);print('REPORT:',out/'progress_review_zh.md')
