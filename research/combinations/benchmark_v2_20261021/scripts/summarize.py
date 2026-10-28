"""Regenerate evidence-based status and paired baseline summary; never fill unfinished runs."""
import fcntl
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import ROOT

out = ROOT / 'report'
out.mkdir(exist_ok=True)
lock = (out / 'summary.lock').open('a')
fcntl.flock(lock, fcntl.LOCK_EX)
statuses, collected = [], []
for dataset in ['PBMC', 'ComboSciPlex']:
    c = json.loads((ROOT / dataset / 'shared/READY.json').read_text())
    for model in (['CODEX', 'CellFlow'] if dataset == 'PBMC' else ['CODEX']):
        for fold in c['folds']:
            run = ROOT / dataset / 'runs' / model / fold
            labels = ['budget100k', 'selected500k'] if model == 'CellFlow' else ['selected']
            for label in labels:
                r = run / label if model == 'CellFlow' else run
                done = (r / 'EVAL_COMPLETE.json').exists()
                phase = 'evaluated' if done else 'predicted' if (r / 'PREDICT_COMPLETE.json').exists() else 'trained' if (run / 'TRAIN_COMPLETE.json').exists() else 'started' if (run / 'contract.json').exists() else 'not_started'
                statuses.append(dict(dataset=dataset, model=model, fold=fold, budget=label, status=phase, directory=str(r)))
                if done:
                    df = pd.read_csv(r / 'metrics.csv')
                    df['dataset'], df['model'], df['fold'], df['budget'] = dataset, model, fold, label
                    df['task'] = 'singles' if fold == 'singles' else 'LOCO'
                    collected.append(df)
status = pd.DataFrame(statuses)
status.to_csv(out / 'status.csv', index=False)
lines = ['# v2 Execution Status', '', 'Only EVAL_COMPLETE outputs enter comparisons. Old v1 CODEX results are superseded, not deleted.', '', status.drop(columns='directory').to_markdown(index=False), '']
if collected:
    frame = pd.concat(collected, ignore_index=True)
    frame.to_csv(out / 'all_groups.csv', index=False)
    keys = ['dataset', 'model', 'task', 'budget']
    metrics = [m for m in ['delta_rmse', 'delta_cosine', 'additive_rmse', 'IFNb_only_rmse', 'A_only_rmse', 'B_only_rmse', 'identity_rmse',
            'gain_vs_additive', 'gain_vs_IFNb_only', 'interaction_model_intrinsic_rmse', 'zero_interaction_rmse', 'gain_vs_zero_interaction'] if m in frame]
    main = frame[frame.coverage == 'four_arms_ge20'].copy()
    # Equal cell-type -> day -> donor -> combination weights, not cell-number weights.
    macro = main.groupby(keys + ['pair', 'donor', 'day'], dropna=False)[metrics].mean()
    macro = macro.groupby(keys + ['pair', 'donor'], dropna=False).mean()
    per_pair = macro.groupby(keys + ['pair'], dropna=False).mean().reset_index()
    per_pair.to_csv(out / 'pair_macro.csv', index=False)
    macro = per_pair.groupby(keys, dropna=False)[metrics].mean().reset_index()
    macro.to_csv(out / 'macro.csv', index=False)
    wins = []
    for key, d in main.groupby(keys):
        r = dict(zip(keys, key))
        r['n_groups'] = len(d)
        for col in ['gain_vs_additive', 'gain_vs_IFNb_only', 'gain_vs_zero_interaction']:
            if col in d:
                valid = d[col].dropna()
                r[col + '_wins'] = int((valid > 0).sum())
                r[col + '_eligible'] = len(valid)
        wins.append(r)
    pd.DataFrame(wins).to_csv(out / 'wins.csv', index=False)
    # Partial LOCO must not be presented as a complete task result.
    completed = frame.groupby(keys).pair.nunique().rename('completed_pairs').reset_index()
    completed['expected_pairs'] = completed.dataset.map(lambda ds: len(json.loads((ROOT / ds / 'shared/READY.json').read_text())['pairs']))
    completed.to_csv(out / 'comparison_coverage.csv', index=False)
    lines += ['## Interim Macro Results', '', 'LOCO may be partial: consult comparison_coverage.csv. No final significance claim from seed42.', '', macro.to_markdown(index=False), '', '## Paired Baseline Wins', '', pd.DataFrame(wins).to_markdown(index=False), '']
    # Paired 100k vs selected checkpoint differences on identical contexts only.
    cf = main[main.model == 'CellFlow']
    if set(cf.budget) >= {'budget100k', 'selected500k'}:
        left = cf[cf.budget == 'budget100k']
        right = cf[cf.budget == 'selected500k']
        matched = left.merge(right, on=['dataset', 'fold', 'pair', 'context'], suffixes=('_100k', '_selected'), validate='one_to_one')
        matched['rmse_gain_longer_selection'] = matched.delta_rmse_100k - matched.delta_rmse_selected
        matched.to_csv(out / 'cellflow_paired_budget_comparison.csv', index=False)
    plotting = macro.merge(completed, on=keys, validate='one_to_one')
    for ds, d in plotting.groupby('dataset'):
        n = len(d)
        fig, ax = plt.subplots(figsize=(max(8, n * 1.8), 5), layout='constrained')
        cols = [v for v in ['delta_rmse', 'additive_rmse', 'IFNb_only_rmse', 'identity_rmse'] if v in d and d[v].notna().any()]
        width = .8 / len(cols)
        for i, col in enumerate(cols):
            ax.bar(np.arange(n) + i * width, d[col], width, label=col)
        ax.set_xticks(np.arange(n) + width * (len(cols) - 1) / 2,
            d.apply(lambda r: f'{r.model}\n{r.task} ({r.completed_pairs}/{r.expected_pairs} pairs)\n{r.budget}', axis=1), fontsize=10)
        ax.set_ylabel('Delta RMSE (lower is better)', fontsize=12)
        ax.set_title(f'{ds} v2: completed outputs only', fontsize=15)
        ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1), frameon=False)
        fig.savefig(out / f'{ds}_baseline_comparison.png', dpi=180)
        fig.savefig(out / f'{ds}_baseline_comparison.pdf')
        plt.close(fig)
else:
    lines += ['No v2 test evaluation is complete yet. Training/engineering losses are not scientific performance results.', '']
(out / 'execution_status.md').write_text('\n'.join(lines))
zh = ['# v2 修正后结果汇总（自动更新）', '',
      '只汇总已生成 EVAL_COMPLETE 的结果。请先查看完成覆盖，不把部分 LOCO 当成全部结果。', '',
      '## 完成情况', '', status.drop(columns='directory').to_markdown(index=False), '',
      '## 比较规则', '',
      '- PBMC 采用训练细胞重新选出的 2000 基因/PCA，不能与旧版结果直接归因比较；旧版 CODEX 实现有输入错误，已留档。',
      '- 四臂各至少 20 个细胞为主分析；其余保留在 all_groups.csv。宏平均按类型、时间、donor、组合逐层等权。',
      '- 必须同时比较加和、IFN-beta-only（仅适用 PBMC）、零交互；单独超过加和不说明掌握组合机制。',
      '- CellFlow 的 DE precision/recall 仅为诊断，不用于本轮主要生物学排名。',
      '- selected500k 是最多 500k 预算内按验证集选出的 checkpoint，不一定是最后一步。',
      '- 这些是 seed42 的探索性后续实验，不是全新独立确认性试验。', '']
if collected:
    zh += ['## 已完成结果', '', completed.to_markdown(index=False), '',
           'RMSE 越低越好；gain 为“基线误差减模型误差”，正值才表示模型优于对应基线。', '',
           macro.to_markdown(index=False), '', '## 逐条件胜过基线的数量', '',
           pd.DataFrame(wins).to_markdown(index=False), '']
    for ds in macro.dataset.unique():
        zh += [f'![{ds} baseline comparison]({ds}_baseline_comparison.png)', '']
    if not cf.empty and set(cf.budget) >= {'budget100k', 'selected500k'}:
        zh += ['CellFlow 相同条件的逐项预算比较见 `cellflow_paired_budget_comparison.csv`。正 gain 表示验证选出的延长预算模型误差更低。', '']
else:
    zh += ['尚无完成评估的新模型结果，不根据训练 loss 推断模型排名。', '']
zh += ['## PCA/DE 校准', '',
       '独立 PBS 的 raw/raw 检出 DE 平均约 0.016 个，而 decoded/raw 约 1510 个；真实组合两臂都解码也明显改变 DE 数量。', '',
       '![PCA DE calibration](../audit/pca_de_calibration/pca_de_calibration.png)', '',
       '完整配置、校准结果和限制见 [执行记录](../修正训练与PCA_DE校准执行记录_zh.md)。']
(out / 'v2_results_zh.md').write_text('\n'.join(zh))
print(status.drop(columns='directory').to_string(index=False))
