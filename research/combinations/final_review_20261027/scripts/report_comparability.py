"""Add source-derived comparability notes without changing historical metrics."""
from pathlib import Path

import pandas as pd

O = Path(__file__).resolve().parents[1]


def insert_before(text, key, anchor, content):
    start = f'<!-- comparability:{key}:start -->'
    end = f'<!-- comparability:{key}:end -->'
    block = f'{start}\n{content.strip()}\n{end}\n\n'
    if start in text:
        left, rest = text.split(start, 1)
        _, right = rest.split(end, 1)
        return left + block.rstrip() + right
    if text.count(anchor) != 1:
        raise ValueError(f'Expected one report anchor: {anchor}')
    return text.replace(anchor, block + anchor, 1)


def revise_report(text):
    coverage, matched, codex = [], [], []
    for dataset in ['Norman', 'ComboSciPlex']:
        source = O.parent/'new_models_benchmark_20261023/reports'/dataset/'all_models_conditions.csv'
        data = pd.read_csv(source)
        data = data[data.coverage == 'four_arms_ge20'].copy()
        assert not data.duplicated(['model', 'task', 'pair', 'context']).any()
        for (model, task), group in data.groupby(['model', 'task']):
            coverage.append({'数据集': dataset, '模型': model, '任务': task,
                             '主分析组数': len(group),
                             'precision有效组数': int(group.deg_precision.notna().sum()),
                             'recall有效组数': int(group.deg_recall.notna().sum()),
                             '三次均无预测DEG组数': int(group.pred_deg.eq(0).sum())})
            if model == 'CODEX':
                means = group.groupby('pair')[['delta_rmse', 'conditional_mean_delta_rmse']].mean().mean()
                codex.append({'任务': task, '组合数': group.pair.nunique(),
                              '抽样RMSE': means.delta_rmse,
                              '条件均值RMSE': means.conditional_mean_delta_rmse})
        for task, group in data.groupby('task'):
            wide = group.pivot(index=['pair', 'context'], columns='model', values='deg_precision')
            common = wide.dropna()
            for model in wide.columns:
                # Preserve pair-macro aggregation after restricting to matched valid contexts.
                value = common[model].groupby(level='pair').mean().mean()
                matched.append({'数据集': dataset, '任务': task, '模型': model,
                                '共同有效组数': len(common),
                                '共同有效组合数': common.index.get_level_values('pair').nunique(),
                                '共同支持precision': value})
    coverage = pd.DataFrame(coverage)
    matched = pd.DataFrame(matched)
    codex = pd.DataFrame(codex)
    coverage.to_csv(O/'tables/DE_valid_support.csv', index=False)
    matched.to_csv(O/'tables/DE_precision_matched_support.csv', index=False)
    codex.to_csv(O/'tables/ComboSciPlex_CODEX_mean_vs_sampled.csv', index=False)

    text = insert_before(text, 'pbmc-contract', '三seed结果均使用独立验证选择', '''
**前后两表不是同一预算/输出方式的重复实验。** 上表 CellFlow 使用最高500k预算内验证选点，CODEX使用Gaussian抽样；下面三seed表则使用CODEX条件均值及CellFlow的100k预算内验证选点。不能把前后数字变化归因于seed，也不能声称已完成CellFlow 500k三seed验证。

| 结果位置 | 模型 | 输出方式 | 检查点/预算口径 |
|---|---|---|---|
| v2主表 | CellFlow | transport样本的均值 | 最高500k预算，验证集选点 |
| v2主表 | CODEX | Gaussian抽样均值 | v2验证集选点，不是条件均值 |
| 下方三seed表 | CellFlow | transport样本的均值 | selected100k，100k预算内验证选点 |
| 下方三seed表 | CODEX | 条件均值 | 各seed独立验证选点，不是Gaussian抽样 |

条件均值用于比较平均效应恢复；抽样结果另用于评价生成分布，两者不能互相替代。
''')
    text = insert_before(text, 'donor-support', '![PBMC分层增量]', '''
**留donor分析的支持范围与流程不同。** 同donor主分析每档为63个组合×实验条件组；留出H1/H2/H3时，满足四臂细胞数及训练基线支持要求的组分别为9、16、16。未纳入的组不能当作模型预测失败，也不能将这41组与原63组视为同一支持集。

每个留donor折的基因选择和PCA仅在另外两个donor上拟合，故与同donor实验不保证是同一组2000基因；CellFlow也改用type/day编码，避免未训练的donor one-hot。已有 `known_type_day` 编码对照，详见[PBMC后续报告](../pbmc_followup_20261022/report/PBMC组合增量与标签敏感性报告_zh.md)及[逐实验明细](../pbmc_followup_20261022/report/followup_seed_macro.csv)。

因此，当前结论限定为“本次留donor流程下，第二因子增量收益未稳定保留”，不能把全部前后差距因果归于donor泛化下降。跨设置比较应优先统一支持条件、检查编码对照，并在各自空间内比较相对基线增益；不能直接把不同基因/PCA空间的绝对误差当成严格配对比较。本报告未新增共同支持条件的跨设置重评测。
''')
    text = insert_before(text, 'codex-mean', 'scBalFlow只有6个单药独立响应标签', '''
**补充：CODEX条件均值结果。** 上表及后续配对图仍保留历史抽样口径；为与PBMC的均值恢复分析对应，补充相同7组合上的已有条件均值RMSE：

''' + codex.to_markdown(index=False, floatfmt='.4f') + '''

条件均值下，CODEX单因子→组合RMSE为0.3376，仍弱于scBalFlow的0.2370和加和的0.1903；组合留出为0.1417，优于其抽样结果0.1639。主要胜负关系不变，但均值改善不能证明生成分布或交互恢复更好。此处没有把条件均值替换进抽样分布指标、历史配对区间或内在交互指标。

数值来源：[CODEX双口径明细](tables/ComboSciPlex_CODEX_mean_vs_sampled.csv)。
''')
    text = insert_before(text, 'de-support', '完整主分析/全覆盖、各组合指标', '''
**DE表的缺失值与有效覆盖须单独解释。** 无预测DEG时precision未定义；无真实DEG时recall未定义。当前评估器先对三次重复使用普通均值，因此任一次未定义会使该组相应指标为NaN；随后组合内、组合间汇总跳过NaN。这意味着上表各模型的precision并非来自完全相同的组，不能直接据其高低排名。

''' + coverage.to_markdown(index=False) + '''

“三次均无预测DEG”来自三次平均pred_deg等于0；不等同于“至少一次无预测DEG”。现有汇总未保存逐重复计数，不能据此还原每组有效重复次数或至少一次为零的精确频率。原始NaN保留，不填零，也不改写历史DE结果。

下表仅在同数据集、同任务的两个模型precision均有效的相同组合×背景组上比较，再先组合内平均、后组合等权平均：

''' + matched.to_markdown(index=False, floatfmt='.4f') + '''

这是**共同有效子集的条件性对照**，仍排除了无预测DEG等未定义情况，不能取代全覆盖表现，也不能据此消除PCA解码和方差差异的影响。完整覆盖计数及子集结果：[DE有效支持](tables/DE_valid_support.csv)、[共同有效组precision](tables/DE_precision_matched_support.csv)。
''')
    text = insert_before(text, 'revision-log', '复核主脚本为', '''
8. 2026-10-28补充可比性审查修订：标注DE有效支持与缺失处理，补充共同有效子集precision、PBMC预算/输出方式合同、留donor覆盖与编码边界，以及ComboSciPlex的CODEX条件均值。只读取现有CSV生成补充表，不重训、不重算DE、不修改历史预测或主表指标。修订前报告与生成脚本保存在 `audit/comparability_revision_20261028_before/`；修订逻辑为 `scripts/report_comparability.py`，生成脚本也调用同一逻辑。
''')
    return text


if __name__ == '__main__':
    report = O/'组合扰动预测测评_最终汇总与完成审计_zh.md'
    report.write_text(revise_report(report.read_text()))
    print(report)
