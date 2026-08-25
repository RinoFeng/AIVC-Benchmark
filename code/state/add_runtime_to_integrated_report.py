#!/usr/bin/env python3
from __future__ import annotations

import csv
from datetime import datetime
from pathlib import Path

OUT_DIR = Path('/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723')
REPORT = OUT_DIR / 'parse_pbmc_integrated_summary_report_zh.md'
SLIDES = OUT_DIR / 'parse_pbmc_integrated_slides_outline_zh.md'
RUNTIME_CSV = OUT_DIR / 'runtime_summary.csv'
RUNTIME_MD = OUT_DIR / 'runtime_summary_zh.md'


def dt(s: str) -> datetime:
    return datetime.strptime(s, '%Y-%m-%d %H:%M:%S')


def fmt_delta(start: str | None, end: str | None) -> str:
    if not start or not end:
        return 'NA'
    delta = dt(end) - dt(start)
    total = int(delta.total_seconds())
    if total < 0:
        return 'NA'
    d, r = divmod(total, 86400)
    h, r = divmod(r, 3600)
    m, s = divmod(r, 60)
    if d:
        return f'{d}d {h:02d}:{m:02d}:{s:02d}'
    return f'{h:02d}:{m:02d}:{s:02d}'


def row(task, model, train_start=None, train_end=None, predict_start=None, pred_done=None, eval_start=None, eval_done=None, note=''):
    return {
        'task': task,
        'model': model,
        'train_start': train_start or '',
        'train_end': train_end or '',
        'train_wall_time': fmt_delta(train_start, train_end),
        'predict_start': predict_start or '',
        'pred_h5ad_done': pred_done or '',
        'predict_wall_time': fmt_delta(predict_start, pred_done),
        'cell_eval_start': eval_start or '',
        'cell_eval_done': eval_done or '',
        'cell_eval_wall_time': fmt_delta(eval_start, eval_done),
        'end_to_end_time': fmt_delta(train_start, eval_done),
        'time_source_note': note,
    }

rows = [
    row('celltype few-shot pDC', 'State ST+HVG',
        '2026-07-02 10:44:25', '2026-07-02 17:20:42',
        '', '2026-07-03 09:21:30', '2026-07-03 09:21:30', '2026-07-03 09:23:15',
        'training ended by no-space error; train_end uses metrics.csv mtime; predict was a repair run, predict_start not recoverable'),
    row('celltype zero-shot pDC', 'State ST+HVG',
        '2026-07-02 10:44:24', '2026-07-03 00:41:17',
        '2026-07-03 00:41:31', '2026-07-03 00:42:10', '2026-07-03 00:42:10', '2026-07-03 00:43:17',
        'training completed max_steps=80000; predict/eval from run_all log and output mtimes'),
    row('donor few-shot Donor1', 'State ST+HVG',
        '2026-07-02 10:44:24', '2026-07-03 00:40:32',
        '', '2026-07-03 09:23:58', '2026-07-03 09:23:58', '2026-07-03 10:38:36',
        'training ended by no-space error; train_end uses metrics.csv mtime; predict was a repair run, predict_start not recoverable'),
    row('donor zero-shot Donor1', 'State ST+HVG',
        '2026-07-02 10:44:22', '2026-07-03 03:52:58',
        '2026-07-03 03:53:12', '2026-07-03 03:54:29', '2026-07-03 03:54:29', '2026-07-03 04:12:33',
        'training completed max_steps=80000; predict/eval from run_all log and output mtimes'),
    row('donor zero-shot Donor1', 'State ST+SE',
        '2026-07-15 13:27:32', '2026-07-15 17:21:21',
        '2026-07-16 10:35:17', '2026-07-16 10:44:55', '2026-07-16 10:44:55', '2026-07-19 05:17:33',
        'training interrupted at ~34.8k steps and evaluated best.ckpt; cell-eval wall time is long and includes full protein-space DE/I/O'),
    row('celltype few-shot pDC', 'CellFlow state-matched',
        '2026-07-08 13:18:10', '2026-07-08 14:14:38',
        '2026-07-08 14:14:38', '2026-07-08 14:17:34', '2026-07-08 14:17:41', '2026-07-08 14:17:58',
        'training start from parallel launcher; train_end uses training_logs.json mtime; predict/eval from h5ad/agg mtimes'),
    row('celltype zero-shot pDC', 'CellFlow state-matched',
        '2026-07-08 13:18:10', '2026-07-08 14:13:16',
        '2026-07-08 14:13:16', '2026-07-08 14:17:38', '2026-07-08 14:17:46', '2026-07-08 14:18:12',
        'training start from parallel launcher; train_end uses training_logs.json mtime; predict/eval from h5ad/agg mtimes'),
    row('donor few-shot Donor1', 'CellFlow state-matched',
        '2026-07-08 14:17:58', '2026-07-08 15:52:06',
        '2026-07-08 15:52:06', '2026-07-08 17:58:16', '2026-07-09 10:45:31', '2026-07-09 10:52:21',
        'initial cell-eval failed due reconstructed value >15; final eval uses clipped adata_pred_cell_eval.h5ad'),
    row('donor zero-shot Donor1', 'CellFlow state-matched',
        '2026-07-08 14:18:13', '2026-07-08 15:25:25',
        '2026-07-08 15:25:25', '2026-07-08 18:21:44', '2026-07-09 10:53:08', '2026-07-09 11:08:10',
        'initial cell-eval failed due reconstructed value >15; final eval uses clipped adata_pred_cell_eval.h5ad'),
]

with RUNTIME_CSV.open('w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)

# Compact table for report.
cols = ['task', 'model', 'train_wall_time', 'predict_wall_time', 'cell_eval_wall_time', 'end_to_end_time', 'time_source_note']
headers = ['任务', '模型/流程', '训练时间', '预测时间', 'cell-eval 时间', '端到端时间', '时间来源/备注']
lines = [
    '## 3.1 训练、预测与评估耗时\n',
    '下面时间来自运行日志中的 timestamp 与输出文件 `mtime`，用于比较量级；其中后补跑、失败后裁剪重评估的任务已在备注中标注。\n',
    '| ' + ' | '.join(headers) + ' |',
    '| ' + ' | '.join(['---'] * len(headers)) + ' |',
]
for r in rows:
    lines.append('| ' + ' | '.join(r[c] for c in cols) + ' |')
lines.extend([
    '\n主要观察：\n',
    '- State ST+HVG 的完整 zero-shot 训练约 14-17 小时；few-shot 两个任务因当时根分区空间不足中断，后续使用已有 `best.ckpt` 补预测和 cell-eval。\n',
    '- CellFlow state-matched 的 100k stabilized 训练约 55-94 分钟；但 donor 任务预测样本量大，预测阶段可到 2-3 小时，且第一次 cell-eval 因预测值超过 `log1p` 上限失败，后续裁剪后重评估。\n',
    '- ST+SE donor zero-shot 训练本身约 4 小时内写出当前 metrics，但 protein gene space 的 predict + cell-eval 明显更重，cell-eval wall-clock 远高于 2000 HVG 版本。\n',
])
RUNTIME_MD.write_text('\n'.join(lines), encoding='utf-8')

section = RUNTIME_MD.read_text(encoding='utf-8')
report_text = REPORT.read_text(encoding='utf-8')
start = report_text.find('## 3.1 训练、预测与评估耗时')
if start != -1:
    next_start = report_text.find('\n## 4.', start)
    if next_start == -1:
        next_start = report_text.find('\n## 3.2', start)
    if next_start == -1:
        raise SystemExit('Could not find end of existing runtime section')
    report_text = report_text[:start] + section + '\n' + report_text[next_start:]
else:
    marker = '\n## 4. 综合指标对比\n'
    if marker not in report_text:
        raise SystemExit('Report insertion marker not found')
    report_text = report_text.replace(marker, '\n' + section + '\n' + marker, 1)
REPORT.write_text(report_text, encoding='utf-8')

slide_insert = '''\n## Slide 4.5 训练、预测与评估耗时\n\n内容：\n\n- State ST+HVG zero-shot 完整训练约 14-17 小时；few-shot 因磁盘空间不足中断后用 best checkpoint 补预测。\n- CellFlow 100k stabilized 训练约 1 小时量级，但 donor 任务预测更慢，且 donor cell-eval 需要裁剪后重评估。\n- ST+SE donor zero-shot 的训练可运行，但 protein gene space 下 predict + cell-eval wall-clock 明显更重。\n\n建议图片/表：\n\n- 使用 `runtime_summary.csv` 整理成一张横向条形图或表格。\n- 汇报时重点放 `训练时间 / 预测时间 / cell-eval 时间` 三列，备注说明哪些任务是补跑或裁剪重评估。\n'''
slides_text = SLIDES.read_text(encoding='utf-8')
if '## Slide 4.5 训练、预测与评估耗时' not in slides_text:
    marker = '\n## Slide 5. 四任务主结果总览\n'
    if marker not in slides_text:
        raise SystemExit('Slides insertion marker not found')
    slides_text = slides_text.replace(marker, slide_insert + marker, 1)
SLIDES.write_text(slides_text, encoding='utf-8')

print(f'Wrote {RUNTIME_CSV}')
print(f'Wrote {RUNTIME_MD}')
print(f'Updated {REPORT}')
print(f'Updated {SLIDES}')
