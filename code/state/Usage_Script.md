# Split Script Usage

脚本目录：

- [build_split_manifest.py](/data/zyfeng/State/Script/build_split_manifest.py)
- [validate_split_manifest.py](/data/zyfeng/State/Script/validate_split_manifest.py)

建议统一在 `state_env` 中运行，因为默认系统 `python` 缺少 `pandas`。

## 1. 支持的协议

当前 `build_split_manifest.py` 支持 4 种协议：

1. `in_distribution`
2. `fewshot`
3. `zeroshot`
4. `perturb_holdout`

其中：

- `in_distribution` 是 `In-distribution sanity check`
- `fewshot / zeroshot` 可额外生成 `State` 可直接读取的 `toml`
- `perturb_holdout` 当前生成 manifest 和摘要，不直接生成 `State toml`

## 2. In-distribution sanity check

这个协议按 `context x perturbation` 组合内部做细胞级随机拆分。

适用场景：

1. 验证训练、预测、评测链路是否正常
2. 做最低难度 baseline
3. 排查 few-shot / zero-shot 结果过低到底是模型问题还是流程问题

示例：

```bash
conda run -n state_env python /data/zyfeng/State/Script/build_split_manifest.py \
  --dataset-name replogle \
  --metadata-path /data_fast/jony/AIVC/datasets/Replogle_Nadig/replogle.h5ad \
  --output-dir /data/zyfeng/State/tmp/id_splits \
  --protocol in_distribution \
  --context-col cell_line \
  --pert-col gene \
  --control-pert non-targeting \
  --id-contexts k562 \
  --train-frac 0.7 \
  --val-frac 0.1 \
  --min-cells-per-combo 20 \
  --seed 42
```

输出：

1. `*_manifest.json`
2. `*_obs_assignments.csv`
3. `*_combo_split_counts.csv`
4. `*_summary.json`

说明：

1. 这个协议是细胞级拆分，不是 perturbation holdout
2. 因为 `State` 官方 `toml` 主要表达的是 few-shot / zero-shot 规则，所以这里不自动生成 `toml`

## 3. Few-shot

示例：

```bash
conda run -n state_env python /data/zyfeng/State/Script/build_split_manifest.py \
  --dataset-name replogle \
  --metadata-path /data_fast/jony/AIVC/datasets/Replogle_Nadig/replogle.h5ad \
  --output-dir /data/zyfeng/State/tmp/fewshot_splits \
  --protocol fewshot \
  --context-col cell_line \
  --pert-col gene \
  --control-pert non-targeting \
  --target-contexts k562 \
  --support-frac 0.3 \
  --val-frac 0.15 \
  --min-cells-per-combo 20 \
  --seed 42 \
  --state-dataset-dir /data/zyfeng/State/replogle/data/processed_data
```

输出：

1. `*_manifest.json`
2. `*_combo_summary.csv`
3. `*_summary.json`
4. `*.toml`

## 4. Zeroshot

示例：

```bash
conda run -n state_env python /data/zyfeng/State/Script/build_split_manifest.py \
  --dataset-name replogle \
  --metadata-path /data_fast/jony/AIVC/datasets/Replogle_Nadig/replogle.h5ad \
  --output-dir /data/zyfeng/State/tmp/zeroshot_splits \
  --protocol zeroshot \
  --context-col cell_line \
  --pert-col gene \
  --control-pert non-targeting \
  --target-contexts k562 \
  --seed 42 \
  --state-dataset-dir /data/zyfeng/State/replogle/data/processed_data
```

## 5. Perturbation Holdout

示例：

```bash
conda run -n state_env python /data/zyfeng/State/Script/build_split_manifest.py \
  --dataset-name replogle \
  --metadata-path /data_fast/jony/AIVC/datasets/Replogle_Nadig/replogle.h5ad \
  --output-dir /data/zyfeng/State/tmp/holdout_splits \
  --protocol perturb_holdout \
  --context-col cell_line \
  --pert-col gene \
  --control-pert non-targeting \
  --holdout-frac 0.2 \
  --val-frac 0.2 \
  --seed 42
```

## 6. 校验 manifest

示例：

```bash
conda run -n state_env python /data/zyfeng/State/Script/validate_split_manifest.py \
  --manifest-path /data/zyfeng/State/tmp/id_splits/replogle_in_distribution_seed42_manifest.json \
  --output-dir /data/zyfeng/State/tmp/id_splits/validation
```

校验内容：

1. 必需列是否存在
2. leakage 检查
3. few-shot support 比例
4. in-distribution 细胞级比例
5. context coverage
6. control 完整性

## 7. Smoke Test 结果

我已经在 `Replogle` 上做过 2 轮 smoke test：

1. `fewshot`
   - 输出目录：`/data/zyfeng/State/tmp/split_smoke`
   - 校验结果：`pass`

2. `in_distribution`
   - 输出目录：`/data/zyfeng/State/tmp/id_smoke`
   - 校验结果：`pass`
