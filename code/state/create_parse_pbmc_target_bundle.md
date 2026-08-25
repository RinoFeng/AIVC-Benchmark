# Create Parse_PBMC Target Bundle

这个脚本用于为新的 `celltype` 或 `donor` 目标快速生成一套可直接运行的 `env + baseline + run_all.sh`。

脚本路径：

- `/data/zyfeng/State/Script/create_parse_pbmc_target_bundle.py`

输出目录：

- `/data/zyfeng/State/Script/env_files/generated_parse_pbmc_runs/<bundle_name>`

## 生成新的 celltype few-shot

示例：把目标从 `pDC` 换成 `B Intermediate/Memory`

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python \
  /data/zyfeng/State/Script/create_parse_pbmc_target_bundle.py \
  --context-kind celltype \
  --protocol fewshot \
  --target-context "B Intermediate/Memory" \
  --alpha 0.3 \
  --seed 42
```

## 生成新的 celltype zero-shot

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python \
  /data/zyfeng/State/Script/create_parse_pbmc_target_bundle.py \
  --context-kind celltype \
  --protocol zeroshot \
  --target-context "B Intermediate/Memory" \
  --seed 42
```

## 生成新的 donor few-shot

示例：把目标从 `Donor1` 换成 `Donor2`

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python \
  /data/zyfeng/State/Script/create_parse_pbmc_target_bundle.py \
  --context-kind donor \
  --protocol fewshot \
  --target-context "Donor2" \
  --alpha 0.3 \
  --seed 42
```

## 生成新的 donor zero-shot

```bash
/home/ziyao_feng/miniforge3/envs/state_env/bin/python \
  /data/zyfeng/State/Script/create_parse_pbmc_target_bundle.py \
  --context-kind donor \
  --protocol zeroshot \
  --target-context "Donor2" \
  --seed 42
```

## 运行

脚本执行后会打印新目录路径，例如：

```bash
/data/zyfeng/State/Script/env_files/generated_parse_pbmc_runs/parse_pbmc_celltype_B_Intermediate_Memory_fewshot
```

进入目录后直接运行：

```bash
cd /data/zyfeng/State/Script/env_files/generated_parse_pbmc_runs/<bundle_name>
nohup bash run_all.sh > run_all.log 2>&1 &
```

## 当前默认设置

生成出来的 bundle 默认沿用你当前 Parse_PBMC 主实验设置：

- `hidden_dim=768`
- `cell_set_len=512`
- `lr=3e-4`
- `max_steps=80000`
- `ckpt_every_n_steps=2000`
- `training.val_freq=1000`
- `RUN_PREPROCESS=0`

也就是说：

- 默认复用 `/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad`
- 只重新做 split / validate / train / predict / baseline
