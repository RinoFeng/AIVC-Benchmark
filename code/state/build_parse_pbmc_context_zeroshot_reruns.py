#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import h5py

DEFAULT_INPUT = "/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad"
DEFAULT_DATA_ROOT = "/data/zyfeng/State/Parse_PBMC/data/context_zeroshot_reruns"
DEFAULT_SPLIT_ROOT = "/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_reruns"
DEFAULT_ENV_ROOT = "/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_reruns"


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def csv_list(value: str) -> list[str]:
    return [x.strip() for x in value.split(',') if x.strip()]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build lightweight State ST+HVG Parse-PBMC zero-shot rerun configs.")
    p.add_argument("--input-h5ad", default=DEFAULT_INPUT)
    p.add_argument("--data-root", default=DEFAULT_DATA_ROOT)
    p.add_argument("--split-root", default=DEFAULT_SPLIT_ROOT)
    p.add_argument("--env-root", default=DEFAULT_ENV_ROOT)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--control-pert", default="PBS")
    p.add_argument("--donor-col", default="donor")
    p.add_argument("--celltype-col", default="cell_type")
    p.add_argument("--pert-col", default="cytokine")
    p.add_argument(
        "--donor-train",
        default="Donor3,Donor7,Donor2,Donor6,Donor1,Donor4,Donor5,Donor8",
        help="Eight donor contexts visible for training.",
    )
    p.add_argument("--donor-val", default="Donor9", help="One donor held out for validation.")
    p.add_argument("--donor-test", default="Donor10,Donor11,Donor12", help="Remaining donor contexts for final test.")
    p.add_argument(
        "--celltype-val",
        default="cDC",
        help="One cell type held out for validation.",
    )
    p.add_argument(
        "--celltype-test",
        default="pDC,Plasmablast,HSPC,MAIT",
        help="Held-out cell types for final test. Defaults avoid '/' in names to keep output filenames simple.",
    )
    p.add_argument("--overwrite", action="store_true")
    return p.parse_args()


def read_categories(h5ad: Path, obs_key: str) -> list[str]:
    with h5py.File(h5ad, "r") as f:
        obj = f["obs"][obs_key]
        if not isinstance(obj, h5py.Group) or "categories" not in obj:
            raise TypeError(f"obs/{obs_key} must be categorical with categories; found {type(obj)}")
        return [x.decode() if isinstance(x, bytes) else str(x) for x in obj["categories"][:]]


def safe_dataset_dir(path: Path, input_h5ad: Path, overwrite: bool) -> None:
    path.mkdir(parents=True, exist_ok=True)
    target = path / "train_data.h5ad"
    if target.exists():
        if not overwrite:
            return
        target.unlink()
    os.link(input_h5ad, target)
    summary = {
        "source_h5ad": str(input_h5ad),
        "train_data_h5ad": str(target),
        "storage": "hardlink",
        "note": "No expression matrix copy. The TOML controls train/val/test context splits.",
    }
    (path / "train_data.h5ad.link_summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def write_toml(path: Path, dataset_name: str, dataset_dir: Path, val_contexts: list[str], test_contexts: list[str]) -> None:
    lines = [
        "[datasets]",
        f'{dataset_name} = "{dataset_dir}"',
        "",
        "[training]",
        f'{dataset_name} = "train"',
        "",
        "[zeroshot]",
    ]
    for ctx in val_contexts:
        lines.append(f'"{dataset_name}.{ctx}" = "val"')
    for ctx in test_contexts:
        lines.append(f'"{dataset_name}.{ctx}" = "test"')
    lines += ["", "[fewshot]", ""]
    path.write_text("\n".join(lines))


def write_manifest(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2) + "\n")


def write_env(path: Path, *, dataset_name: str, task_name: str, run_tag: str, dataset_dir: Path, toml_path: Path,
              context_col: str, batch_col: str, val_contexts: list[str], test_contexts: list[str], train_contexts: list[str],
              args: argparse.Namespace) -> None:
    text = f'''PROJECT_ROOT="/data/zyfeng/State"
MODEL="state"
MODEL_CONFIG_NAME="state"
DATASET="{dataset_name}"
PROTOCOL="zeroshot"
TASK_NAME="{task_name}"
SEED="{args.seed}"
RUN_TAG="{run_tag}"

RAW_ADATA_PATH="{dataset_dir}/train_data.h5ad"
METADATA_PATH="${{RAW_ADATA_PATH}}"
STATE_DATASET_DIR="{dataset_dir}"
STATE_TOML_PATH="{toml_path}"

CONTEXT_COL="{context_col}"
PERT_COL="{args.pert_col}"
CONTROL_PERT="{args.control_pert}"
BATCH_COL="{batch_col}"

TRAIN_CONTEXTS="{','.join(train_contexts)}"
VAL_CONTEXTS="{','.join(val_contexts)}"
TEST_CONTEXTS="{','.join(test_contexts)}"
TARGET_CONTEXT="{','.join(test_contexts)}"

CONDA_ENV="state_env"
WANDB_MODE="disabled"
TMPDIR="${{PROJECT_ROOT}}/tmp"
NUMBA_CACHE_DIR="${{PROJECT_ROOT}}/tmp/numba_cache"
MPLCONFIGDIR="${{PROJECT_ROOT}}/tmp/matplotlib_cache"

NUM_HVGS="2000"
EMBED_KEY="X_hvg"
OUTPUT_SPACE="gene"
DATA_NUM_WORKERS="4"
VAL_SUBSAMPLE_FRACTION="0.1"
USE_CONSECUTIVE_LOADING="false"
TRAIN_MAX_STEPS="80000"
TRAIN_CKPT_EVERY_N_STEPS="2000"
TRAIN_BATCH_SIZE="32"
TRAIN_LR="3e-4"
CELL_SET_LEN="512"
MODEL_HIDDEN_DIM="768"
MODEL_BATCH_ENCODER="true"
STATE_TRAIN_EXTRA_ARGS="training.val_freq=1000 model.kwargs.n_encoder_layers=4 model.kwargs.n_decoder_layers=4 model.kwargs.transformer_backbone_key=llama model.kwargs.transformer_backbone_kwargs.num_attention_heads=12"
PREDICT_CHECKPOINT="best.ckpt"
PREDICT_PROFILE="minimal"
PREDICT_PSEUDOBULK="1"
PREDICT_SKIP_ADATAS="1"
PREDICT_SHARED_ONLY="0"
'''
    path.write_text(text)


def write_run_script(path: Path, env_path: Path) -> None:
    text = f'''#!/usr/bin/env bash
set -euo pipefail

ENV_FILE="{env_path}"
# shellcheck disable=SC1090
source "${{ENV_FILE}}"

export TMPDIR="${{TMPDIR}}"
export NUMBA_CACHE_DIR="${{NUMBA_CACHE_DIR}}"
export MPLCONFIGDIR="${{MPLCONFIGDIR}}"
export WANDB_MODE="${{WANDB_MODE}}"
mkdir -p "${{TMPDIR}}" "${{NUMBA_CACHE_DIR}}" "${{MPLCONFIGDIR}}"

RUN_PARENT_DIR="${{PROJECT_ROOT}}/results/${{MODEL}}/${{DATASET}}/${{TASK_NAME}}/seed_${{SEED}}/${{RUN_TAG}}"
TRAIN_OUTPUT_DIR="${{RUN_PARENT_DIR}}/${{RUN_TAG}}"
mkdir -p "${{RUN_PARENT_DIR}}"

cat > "${{RUN_PARENT_DIR}}/run_metadata.json" <<JSON
{{
  "model": "${{MODEL}}",
  "dataset": "${{DATASET}}",
  "protocol": "${{PROTOCOL}}",
  "task_name": "${{TASK_NAME}}",
  "seed": "${{SEED}}",
  "train_contexts": "${{TRAIN_CONTEXTS}}",
  "val_contexts": "${{VAL_CONTEXTS}}",
  "test_contexts": "${{TEST_CONTEXTS}}",
  "toml_path": "${{STATE_TOML_PATH}}",
  "dataset_dir": "${{STATE_DATASET_DIR}}",
  "predict_profile": "${{PREDICT_PROFILE}}",
  "predict_pseudobulk": "${{PREDICT_PSEUDOBULK}}",
  "predict_skip_adatas": "${{PREDICT_SKIP_ADATAS}}"
}}
JSON

echo "[$(date '+%F %T')] Training ${{TASK_NAME}} ${{RUN_TAG}}"
conda run -n "${{CONDA_ENV}}" python -m state tx train \
  data.kwargs.toml_config_path="${{STATE_TOML_PATH}}" \
  data.kwargs.num_workers="${{DATA_NUM_WORKERS}}" \
  data.kwargs.embed_key="${{EMBED_KEY}}" \
  data.kwargs.output_space="${{OUTPUT_SPACE}}" \
  data.kwargs.batch_col="${{BATCH_COL}}" \
  data.kwargs.pert_col="${{PERT_COL}}" \
  data.kwargs.cell_type_key="${{CONTEXT_COL}}" \
  data.kwargs.control_pert="${{CONTROL_PERT}}" \
  data.kwargs.val_subsample_fraction="${{VAL_SUBSAMPLE_FRACTION}}" \
  data.kwargs.use_consecutive_loading="${{USE_CONSECUTIVE_LOADING}}" \
  training.max_steps="${{TRAIN_MAX_STEPS}}" \
  training.ckpt_every_n_steps="${{TRAIN_CKPT_EVERY_N_STEPS}}" \
  training.batch_size="${{TRAIN_BATCH_SIZE}}" \
  training.lr="${{TRAIN_LR}}" \
  model.kwargs.cell_set_len="${{CELL_SET_LEN}}" \
  model.kwargs.hidden_dim="${{MODEL_HIDDEN_DIM}}" \
  model.kwargs.batch_encoder="${{MODEL_BATCH_ENCODER}}" \
  model="${{MODEL_CONFIG_NAME}}" \
  ${{STATE_TRAIN_EXTRA_ARGS}} \
  output_dir="${{RUN_PARENT_DIR}}" \
  name="${{RUN_TAG}}"

checkpoint="${{PREDICT_CHECKPOINT}}"
if [[ "${{checkpoint}}" == "best.ckpt" && ! -f "${{TRAIN_OUTPUT_DIR}}/checkpoints/best.ckpt" ]]; then
  if [[ -f "${{TRAIN_OUTPUT_DIR}}/checkpoints/final.ckpt" ]]; then
    checkpoint="final.ckpt"
  else
    checkpoint="last.ckpt"
  fi
fi

echo "[$(date '+%F %T')] Predict/eval ${{TASK_NAME}} ${{RUN_TAG}} checkpoint=${{checkpoint}} profile=${{PREDICT_PROFILE}}"
predict_args=(
  python -m state tx predict
  --output-dir "${{TRAIN_OUTPUT_DIR}}"
  --checkpoint "${{checkpoint}}"
  --toml "${{STATE_TOML_PATH}}"
  --profile "${{PREDICT_PROFILE}}"
)
if [[ "${{PREDICT_PSEUDOBULK}}" == "1" ]]; then
  predict_args+=(--pseudobulk)
fi
if [[ "${{PREDICT_SKIP_ADATAS}}" == "1" ]]; then
  predict_args+=(--skip-adatas)
fi
if [[ "${{PREDICT_SHARED_ONLY}}" == "1" ]]; then
  predict_args+=(--shared-only)
fi
conda run -n "${{CONDA_ENV}}" "${{predict_args[@]}}"

echo "[$(date '+%F %T')] Finished ${{TASK_NAME}} ${{RUN_TAG}}"
'''
    path.write_text(text)
    path.chmod(0o755)


def write_predict_only(path: Path, env_path: Path) -> None:
    text = f'''#!/usr/bin/env bash
set -euo pipefail
ENV_FILE="{env_path}"
# shellcheck disable=SC1090
source "${{ENV_FILE}}"

export TMPDIR="${{TMPDIR}}"
export NUMBA_CACHE_DIR="${{NUMBA_CACHE_DIR}}"
export MPLCONFIGDIR="${{MPLCONFIGDIR}}"
export WANDB_MODE="${{WANDB_MODE}}"
mkdir -p "${{TMPDIR}}" "${{NUMBA_CACHE_DIR}}" "${{MPLCONFIGDIR}}"

RUN_PARENT_DIR="${{PROJECT_ROOT}}/results/${{MODEL}}/${{DATASET}}/${{TASK_NAME}}/seed_${{SEED}}/${{RUN_TAG}}"
TRAIN_OUTPUT_DIR="${{RUN_PARENT_DIR}}/${{RUN_TAG}}"
checkpoint="${{PREDICT_CHECKPOINT}}"
if [[ "${{checkpoint}}" == "best.ckpt" && ! -f "${{TRAIN_OUTPUT_DIR}}/checkpoints/best.ckpt" ]]; then
  if [[ -f "${{TRAIN_OUTPUT_DIR}}/checkpoints/final.ckpt" ]]; then
    checkpoint="final.ckpt"
  else
    checkpoint="last.ckpt"
  fi
fi

predict_args=(
  python -m state tx predict
  --output-dir "${{TRAIN_OUTPUT_DIR}}"
  --checkpoint "${{checkpoint}}"
  --toml "${{STATE_TOML_PATH}}"
  --profile "${{PREDICT_PROFILE}}"
)
if [[ "${{PREDICT_PSEUDOBULK}}" == "1" ]]; then
  predict_args+=(--pseudobulk)
fi
if [[ "${{PREDICT_SKIP_ADATAS}}" == "1" ]]; then
  predict_args+=(--skip-adatas)
fi
if [[ "${{PREDICT_SHARED_ONLY}}" == "1" ]]; then
  predict_args+=(--shared-only)
fi
conda run -n "${{CONDA_ENV}}" "${{predict_args[@]}}"
'''
    path.write_text(text)
    path.chmod(0o755)


def main() -> None:
    args = parse_args()
    input_h5ad = Path(args.input_h5ad)
    if not input_h5ad.exists():
        raise FileNotFoundError(input_h5ad)

    donors = read_categories(input_h5ad, args.donor_col)
    celltypes = read_categories(input_h5ad, args.celltype_col)
    donor_train = csv_list(args.donor_train)
    donor_val = csv_list(args.donor_val)
    donor_test = csv_list(args.donor_test)
    celltype_val = csv_list(args.celltype_val)
    celltype_test = csv_list(args.celltype_test)

    for label, values, available in [
        ("donor_train", donor_train, donors),
        ("donor_val", donor_val, donors),
        ("donor_test", donor_test, donors),
        ("celltype_val", celltype_val, celltypes),
        ("celltype_test", celltype_test, celltypes),
    ]:
        missing = sorted(set(values) - set(available))
        if missing:
            raise KeyError(f"{label} contains unavailable contexts: {missing}; available={available}")
    if len(set(donor_train) & (set(donor_val) | set(donor_test))) or len(set(donor_val) & set(donor_test)):
        raise ValueError("donor train/val/test contexts overlap")
    if len(set(celltype_val) & set(celltype_test)):
        raise ValueError("celltype val/test contexts overlap")
    if len(donor_train) != 8 or len(donor_val) != 1:
        raise ValueError("donor task expects exactly 8 train donors and 1 val donor")
    if len(celltype_val) != 1 or len(celltype_test) < 4:
        raise ValueError("celltype task expects 1 val celltype and at least 4 test celltypes")

    seed_root_data = Path(args.data_root) / f"seed_{args.seed}"
    seed_root_split = Path(args.split_root) / f"seed_{args.seed}"
    seed_root_env = Path(args.env_root) / f"seed_{args.seed}"
    seed_root_env.mkdir(parents=True, exist_ok=True)

    tasks = [
        {
            "task_name": "donor8_train1_val3_test_zeroshot",
            "dataset_name": "parse_pbmc_donor8_train1_val3_test_zeroshot",
            "run_tag": f"donor8train_val{donor_val[0]}_test3_seed{args.seed}_st_hvg",
            "context_col": args.donor_col,
            "batch_col": args.celltype_col,
            "train_contexts": donor_train,
            "val_contexts": donor_val,
            "test_contexts": donor_test,
        },
        {
            "task_name": "celltype13_train1_val4_test_zeroshot",
            "dataset_name": "parse_pbmc_celltype13_train1_val4_test_zeroshot",
            "run_tag": f"celltype_val_{celltype_val[0].replace(' ', '_').replace('/', '_')}_test4_seed{args.seed}_st_hvg",
            "context_col": args.celltype_col,
            "batch_col": args.donor_col,
            "train_contexts": [c for c in celltypes if c not in set(celltype_val + celltype_test)],
            "val_contexts": celltype_val,
            "test_contexts": celltype_test,
        },
    ]

    run_scripts = []
    for task in tasks:
        task_data = seed_root_data / task["task_name"]
        task_split = seed_root_split / task["task_name"]
        task_env = seed_root_env / task["task_name"]
        task_split.mkdir(parents=True, exist_ok=True)
        task_env.mkdir(parents=True, exist_ok=True)
        safe_dataset_dir(task_data, input_h5ad, args.overwrite)
        toml_path = task_split / f"{task['dataset_name']}_seed{args.seed}.toml"
        manifest_path = task_split / f"{task['dataset_name']}_seed{args.seed}_manifest.json"
        env_path = task_env / "state_st_hvg.env"
        run_path = task_env / "run_train_predict_minimal.sh"
        pred_path = task_env / "run_predict_minimal_only.sh"

        write_toml(toml_path, task["dataset_name"], task_data, task["val_contexts"], task["test_contexts"])
        write_manifest(manifest_path, {
            "manifest_version": 1,
            "dataset_name": task["dataset_name"],
            "protocol": "zeroshot_context_rerun",
            "task_name": task["task_name"],
            "seed": args.seed,
            "source_h5ad": str(input_h5ad),
            "dataset_dir": str(task_data),
            "toml_path": str(toml_path),
            "columns": {
                "context_col": task["context_col"],
                "batch_col": task["batch_col"],
                "pert_col": args.pert_col,
                "control_pert": args.control_pert,
            },
            "splits": {
                "train_contexts": task["train_contexts"],
                "val_contexts": task["val_contexts"],
                "test_contexts": task["test_contexts"],
                "rule": "zeroshot: held-out context controls are visible in train; held-out perturbed cells are val/test according to TOML",
            },
            "evaluation": {
                "profile": "minimal",
                "pseudobulk": True,
                "skip_adatas": True,
            },
        })
        write_env(
            env_path,
            dataset_name=task["dataset_name"],
            task_name=task["task_name"],
            run_tag=task["run_tag"],
            dataset_dir=task_data,
            toml_path=toml_path,
            context_col=task["context_col"],
            batch_col=task["batch_col"],
            val_contexts=task["val_contexts"],
            test_contexts=task["test_contexts"],
            train_contexts=task["train_contexts"],
            args=args,
        )
        write_run_script(run_path, env_path)
        write_predict_only(pred_path, env_path)
        run_scripts.append(run_path)
        log(f"wrote task {task['task_name']} to {task_env}")

    run_all = seed_root_env / "run_all_sequential.sh"
    text = "#!/usr/bin/env bash\nset -euo pipefail\n\n"
    for script in run_scripts:
        text += f'echo "[$(date \'+%F %T\')] Running {script}"\n'
        text += f'bash "{script}"\n\n'
    run_all.write_text(text)
    run_all.chmod(0o755)

    readme = seed_root_env / "README.md"
    readme.write_text(f'''# Parse-PBMC context zero-shot reruns, seed {args.seed}

Input HVG-only h5ad:

```text
{input_h5ad}
```

The generated dataset directories contain hard links to the input h5ad; they do not duplicate the 74G matrix.

## Donor task

- Train donors: `{','.join(donor_train)}`
- Validation donor: `{','.join(donor_val)}`
- Test donors: `{','.join(donor_test)}`
- Context key: `{args.donor_col}`
- Batch key: `{args.celltype_col}`

Run:

```bash
cd {seed_root_env}/donor8_train1_val3_test_zeroshot
CUDA_VISIBLE_DEVICES=0 nohup bash run_train_predict_minimal.sh > run_train_predict_minimal_gpu0.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## Celltype task

- Validation celltype: `{','.join(celltype_val)}`
- Test celltypes: `{','.join(celltype_test)}`
- Train celltypes: all remaining celltypes
- Context key: `{args.celltype_col}`
- Batch key: `{args.donor_col}`

Run:

```bash
cd {seed_root_env}/celltype13_train1_val4_test_zeroshot
CUDA_VISIBLE_DEVICES=2 nohup bash run_train_predict_minimal.sh > run_train_predict_minimal_gpu2.$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

## Predict-only after training

Each task directory also contains:

```text
run_predict_minimal_only.sh
```

The predict command uses:

```text
state tx predict --profile minimal --pseudobulk --skip-adatas
```

This avoids full cell-level AnnData writes and should be faster/lighter than previous full cell-eval runs.

To save h5ad outputs, edit `state_st_hvg.env` and set:

```bash
PREDICT_SKIP_ADATAS="0"
```
''')
    log(f"wrote run_all: {run_all}")
    log(f"wrote readme: {readme}")


if __name__ == "__main__":
    main()
