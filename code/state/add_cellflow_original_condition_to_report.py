#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
from pathlib import Path

REPORT_DIR = Path('/data/zyfeng/State/results/summary/parse_pbmc_integrated_report_20260723')
REPORT = REPORT_DIR / 'parse_pbmc_integrated_summary_report_zh.md'
SLIDES = REPORT_DIR / 'parse_pbmc_integrated_slides_outline_zh.md'
RUNTIME_CSV = REPORT_DIR / 'runtime_summary.csv'
SUMMARY_CSV = REPORT_DIR / 'cellflow_original_condition_summary.csv'

RUN_DIR = Path('/data/zyfeng/State/results/cellflow/parse_pbmc_original_condition/official_pbmc/IL15_Donor8/seed_42')
METRICS_CSV = RUN_DIR / 'paper_style_condition_metrics.csv'
DESCRIBE_CSV = RUN_DIR / 'paper_style_condition_metrics_describe.csv'
TRAIN_LOGS = RUN_DIR / 'training_logs.json'
RUN_META = RUN_DIR / 'run_metadata.json'
PREP_META = RUN_DIR / 'prepare_metadata.json'

REL_BASE = '../../cellflow/parse_pbmc_original_condition/official_pbmc/IL15_Donor8/seed_42'


def read_csv_dict(path: Path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def fnum(x):
    try:
        return float(x)
    except Exception:
        return float('nan')

rows = read_csv_dict(METRICS_CSV)
meta = json.load(open(RUN_META))
prep = json.load(open(PREP_META))
logs = json.load(open(TRAIN_LOGS))

energy = [fnum(r['energy_distance_pca']) for r in rows]
r2 = [fnum(r['r_squared_gene_mean']) for r in rows]
n_real = [int(float(r['n_real'])) for r in rows]

summary = {
    'experiment': 'CellFlow official-condition IL-15',
    'mode': meta.get('mode'),
    'split_strategy': meta.get('split_strategy'),
    'target_cytokine': meta.get('target_cytokine'),
    'seen_donor': meta.get('seen_donor'),
    'n_test_donors': len(rows),
    'n_train': prep.get('n_train'),
    'n_test': prep.get('n_test'),
    'n_vars': prep.get('n_vars'),
    'n_pcs': prep.get('n_pcs'),
    'cytokine_rep': prep.get('cytokine_rep'),
    'donor_rep': prep.get('donor_rep'),
    'num_iterations': meta.get('num_iterations'),
    'train_batch_size': meta.get('train_batch_size'),
    'learning_rate': meta.get('learning_rate'),
    'gradient_accumulation_steps': meta.get('gradient_accumulation_steps'),
    'valid_freq': meta.get('valid_freq'),
    'loss_first': logs['loss'][0],
    'loss_last': logs['loss'][-1],
    'loss_min': min(logs['loss']),
    'test_r2_last': logs['test_r_squared_mean'][-1],
    'pca_decoded_test_r2_last': logs['pca_decoded_test_r_squared_mean'][-1],
    'test_mmd_last': logs['test_mmd_mean'][-1],
    'test_energy_last': logs['test_e_distance_mean'][-1],
    'paper_energy_mean': sum(energy)/len(energy),
    'paper_energy_min': min(energy),
    'paper_energy_max': max(energy),
    'paper_r2_mean': sum(r2)/len(r2),
    'paper_r2_min': min(r2),
    'paper_r2_max': max(r2),
    'n_real_mean': sum(n_real)/len(n_real),
}
with SUMMARY_CSV.open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(summary.keys()))
    w.writeheader()
    w.writerow(summary)

condition_lines = [
    '| donor | n_real | energy_distance_pca | r_squared_gene_mean |',
    '|---|---:|---:|---:|',
]
for r in sorted(rows, key=lambda x: x['donor']):
    condition_lines.append(
        f"| {r['donor']} | {int(float(r['n_real']))} | {float(r['energy_distance_pca']):.3f} | {float(r['r_squared_gene_mean']):.4f} |"
    )

section = f'''
### 6.2 CellFlow original-condition 官方流程对照

为排查 state-matched CellFlow 表现差是否来自 condition 定义/embedding 处理不一致，额外加入了一条 CellFlow 原文风格的 `official_pbmc` 对照实验。该实验不使用 State 四任务 manifest，而是使用 CellFlow 官方处理后的 PBMC 数据：

```text
/data/zyfeng/CellFlow/Parse_PBMC/offical_dataset/pbmc_parse.h5ad
```

任务设置：

| 项目 | 设置 |
|---|---|
| split strategy | `official_il15` |
| target cytokine | `IL-15` |
| seen donor | `Donor8` |
| train cells | {prep.get('n_train'):,} |
| test cells | {prep.get('n_test'):,} |
| genes | {prep.get('n_vars'):,} |
| PCA dim | {prep.get('n_pcs')} |
| condition | `donor_cytokine` |
| sample covariate | `donor` |
| cytokine representation | `{prep.get('cytokine_rep')}` |
| donor representation | `{prep.get('donor_rep')}` |
| iterations | {meta.get('num_iterations'):,} |
| batch size | {meta.get('train_batch_size')} |
| lr | {meta.get('learning_rate')} |
| gradient accumulation | {meta.get('gradient_accumulation_steps')} |

训练曲线：

![CellFlow original condition training loss]({REL_BASE}/training_loss.png)

训练 validation / paper-style metric 曲线：

![CellFlow original condition training metrics]({REL_BASE}/training_metrics.png)

最终训练日志摘要：

| 指标 | 数值 |
|---|---:|
| loss first | {summary['loss_first']:.4f} |
| loss last | {summary['loss_last']:.4f} |
| loss min | {summary['loss_min']:.4f} |
| test R² last | {summary['test_r2_last']:.4f} |
| PCA-decoded test R² last | {summary['pca_decoded_test_r2_last']:.4f} |
| test MMD last | {summary['test_mmd_last']:.4f} |
| test energy distance last | {summary['test_energy_last']:.3f} |

paper-style 指标按 donor 的结果：

![CellFlow original condition donor metrics]({REL_BASE}/paper_style_metrics_by_donor.png)

{chr(10).join(condition_lines)}

汇总：`energy_distance_pca` mean = {summary['paper_energy_mean']:.3f}，range = {summary['paper_energy_min']:.3f}-{summary['paper_energy_max']:.3f}；`r_squared_gene_mean` mean = {summary['paper_r2_mean']:.4f}，range = {summary['paper_r2_min']:.4f}-{summary['paper_r2_max']:.4f}。

解释：

- 这条流程更接近 CellFlow 原文/官方 notebook：使用官方 PBMC h5ad 中的 `esm2_embeddings` 与 `donor_embeddings`，condition 也从 State-style `donor__cell_type__cytokine` 改为 paper-style `donor_cytokine`。
- 该实验只评估 `IL-15` 在多个 donor 上的泛化，不等同于当前 State 四任务的 pDC/Donor1 few-shot/zero-shot 设定，因此不能直接并入四任务 cell-eval 总表。
- 该流程的 `r_squared_gene_mean` 平均约 {summary['paper_r2_mean']:.3f}，说明在官方 IL-15 setting 下，CellFlow 的 paper-style 表达均值拟合并不差；这支持一个判断：此前 state-matched CellFlow 差，主要可能来自 State-style split/condition 粒度、PCA reconstruction 到 DE-based cell-eval 的 mismatch，而不能简单归因于 CellFlow 模型完全无法训练。
- 但是该结果仍只是 50k smoke run；README 中记录的官方完整训练为 500k iterations，因此它更适合作为流程 sanity check，而不是最终论文级复现结果。
'''

report_text = REPORT.read_text(encoding='utf-8')
start = report_text.find('### 6.2 CellFlow original-condition 官方流程对照')
if start != -1:
    next_marker = report_text.find('\n## 7.', start)
    if next_marker == -1:
        raise SystemExit('Could not find section end')
    report_text = report_text[:start] + section.strip() + '\n' + report_text[next_marker:]
else:
    marker = '\n## 7. Perturbation 难度对结果的影响\n'
    if marker not in report_text:
        raise SystemExit('Report marker not found')
    report_text = report_text.replace(marker, '\n' + section.strip() + '\n' + marker, 1)

# Add a short mention to data section if absent.
mention = '''\n### 2.3.1 CellFlow original-condition 官方流程对照\n\n此外补充了一条 CellFlow 原文风格对照：\n\n```text\n/data/zyfeng/State/results/cellflow/parse_pbmc_original_condition/official_pbmc/IL15_Donor8/seed_42\n```\n\n该流程使用官方 `pbmc_parse.h5ad`、`donor_cytokine` condition、`esm2_embeddings` 和 `donor_embeddings`，用于判断 CellFlow 在官方条件定义下是否可以正常训练。它不是 State 四任务同一 split，因此报告中单独列为诊断实验。\n'''
if '### 2.3.1 CellFlow original-condition 官方流程对照' not in report_text:
    marker = '\n\n## 2.4 PCA 数据结构检查'
    report_text = report_text.replace(marker, mention + marker, 1)
REPORT.write_text(report_text, encoding='utf-8')

slide_section = f'''
## Slide 8.6 CellFlow 官方 condition 对照实验

内容：

- 使用官方处理版 `pbmc_parse.h5ad`，不是 State manifest split。
- 任务为 `official_il15`：`train = all non-IL-15 + Donor8 IL-15`，`test = other donors IL-15`。
- condition 从 State-style `donor__cell_type__cytokine` 改成 paper-style `donor_cytokine`。
- 使用官方 `esm2_embeddings` 和 `donor_embeddings`。
- 50k smoke run：paper-style `r_squared_gene_mean` mean = {summary['paper_r2_mean']:.3f}，`energy_distance_pca` mean = {summary['paper_energy_mean']:.1f}。
- 结论：CellFlow 在官方条件设定下 paper-style 表现明显合理，但该任务难度和 State 四任务不同，不能直接当作同表比较。

建议图片：

- `../../cellflow/parse_pbmc_original_condition/official_pbmc/IL15_Donor8/seed_42/training_loss.png`
- `../../cellflow/parse_pbmc_original_condition/official_pbmc/IL15_Donor8/seed_42/training_metrics.png`
- `../../cellflow/parse_pbmc_original_condition/official_pbmc/IL15_Donor8/seed_42/paper_style_metrics_by_donor.png`
'''
slides_text = SLIDES.read_text(encoding='utf-8')
if '## Slide 8.6 CellFlow 官方 condition 对照实验' not in slides_text:
    marker = '\n## Slide 9. Perturbation 难度影响\n'
    if marker not in slides_text:
        raise SystemExit('Slides marker not found')
    slides_text = slides_text.replace(marker, slide_section + marker, 1)
SLIDES.write_text(slides_text, encoding='utf-8')

# Append runtime row if not present.
if RUNTIME_CSV.exists():
    with RUNTIME_CSV.open(newline='') as f:
        existing = list(csv.DictReader(f))
        fields = f.readline() if False else None
    if not any(r.get('task') == 'official IL-15 donor generalization' and r.get('model') == 'CellFlow original-condition' for r in existing):
        fields = list(existing[0].keys()) if existing else [
            'task','model','train_start','train_end','train_wall_time','predict_start','pred_h5ad_done','predict_wall_time','cell_eval_start','cell_eval_done','cell_eval_wall_time','end_to_end_time','time_source_note'
        ]
        existing.append({
            'task': 'official IL-15 donor generalization',
            'model': 'CellFlow original-condition',
            'train_start': '2026-07-15 13:28:52',
            'train_end': '2026-07-15 15:45:17',
            'train_wall_time': '02:16:25',
            'predict_start': '2026-07-15 15:45:17',
            'pred_h5ad_done': '2026-07-15 16:46:00',
            'predict_wall_time': '01:00:43',
            'cell_eval_start': '',
            'cell_eval_done': '',
            'cell_eval_wall_time': 'NA',
            'end_to_end_time': '03:17:08',
            'time_source_note': 'paper-style metrics only; no DE cell-eval in this official-condition smoke run',
        })
        with RUNTIME_CSV.open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(existing)

print(f'Wrote {SUMMARY_CSV}')
print(f'Updated {REPORT}')
print(f'Updated {SLIDES}')
