#!/usr/bin/env bash
set -euo pipefail

# Resume Parse-PBMC ST+SE celltype zero-shot training from the existing last.ckpt.
# This script intentionally reuses the same output_dir/name so State auto-resumes
# from checkpoints/last.ckpt. Before resuming it preserves the current best/last
# checkpoints and best-val metadata under checkpoint_backups/.

ROOT="/data/zyfeng/State"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
STATE_PYTHONPATH="${STATE_PYTHONPATH:-${ROOT}/git_clone/state/src}"
SAFE_CONSECUTIVE_PATCH_DIR="${SAFE_CONSECUTIVE_PATCH_DIR:-${ROOT}/Script/patches/cell_load_safe_consecutive}"

export CELL_LOAD_SAFE_CONSECUTIVE_FALLBACK="${CELL_LOAD_SAFE_CONSECUTIVE_FALLBACK:-1}"
export STATE_FORCE_TORCH_LOAD_WEIGHTS_ONLY_FALSE="${STATE_FORCE_TORCH_LOAD_WEIGHTS_ONLY_FALSE:-1}"
export STATE_CHECKPOINT_RESUME_VERBOSE="${STATE_CHECKPOINT_RESUME_VERBOSE:-1}"
export PYTHONPATH="${SAFE_CONSECUTIVE_PATCH_DIR}:${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
export WANDB_MODE="${WANDB_MODE:-disabled}"

# Keep checkpoint temp files away from the old directory that ran out of space.
export TMPDIR="${TMPDIR:-${ROOT}/tmp_resume_ckpt}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

GPU_ID="${1:-${GPU_ID:-3}}"
SEED="${SEED:-42}"
EXTRA_STEPS="${EXTRA_STEPS:-40000}"

TASK_NAME="celltype13_train1_val4_test_zeroshot"
DATASET_NAME="parse_pbmc_st_se_protein_celltype13_train1_val4_test_zeroshot"
CONTEXT_COL="cell_type"
BATCH_COL="donor"
RUN_TAG="celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k"

DATA_ROOT="${ROOT}/Parse_PBMC/data/context_zeroshot_protein_hvg2000_20260804/st_se_sorted"
SPLIT_ROOT="${ROOT}/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se"
RESULT_ROOT="${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se"

STATE_DATASET_DIR="${DATA_ROOT}/${TASK_NAME}"
STATE_TOML_PATH="${SPLIT_ROOT}/${TASK_NAME}/seed_${SEED}/${DATASET_NAME}_seed${SEED}.toml"
RUN_PARENT_DIR="${RESULT_ROOT}/${TASK_NAME}/seed_${SEED}"
RUN_DIR="${RUN_PARENT_DIR}/${RUN_TAG}"
METRICS_CSV="${RUN_DIR}/version_0/metrics.csv"
CKPT_DIR="${RUN_DIR}/checkpoints"
LAST_CKPT="${CKPT_DIR}/last.ckpt"
BEST_CKPT="${CKPT_DIR}/best.ckpt"

[[ -e "${STATE_DATASET_DIR}/train_data.h5ad" ]] || { echo "[error] missing h5ad: ${STATE_DATASET_DIR}/train_data.h5ad" >&2; exit 1; }
[[ -f "${STATE_TOML_PATH}" ]] || { echo "[error] missing TOML: ${STATE_TOML_PATH}" >&2; exit 1; }
[[ -f "${LAST_CKPT}" ]] || { echo "[error] missing last checkpoint: ${LAST_CKPT}" >&2; exit 1; }
[[ -f "${BEST_CKPT}" ]] || { echo "[error] missing best checkpoint: ${BEST_CKPT}" >&2; exit 1; }

METRICS_SOURCE="${METRICS_CSV}"
if [[ ! -f "${METRICS_SOURCE}" ]]; then
  METRICS_SOURCE="$(find "${RUN_DIR}/checkpoint_backups" -path '*/metrics_pre_resume.csv' -type f -printf '%T@ %p\n' 2>/dev/null | sort -nr | awk 'NR==1{print $2}')"
  if [[ -z "${METRICS_SOURCE}" || ! -f "${METRICS_SOURCE}" ]]; then
    echo "[error] missing metrics and no backup metrics found: ${METRICS_CSV}" >&2
    exit 1
  fi
  echo "[warn] original metrics missing; using latest backup metrics: ${METRICS_SOURCE}" >&2
fi

readarray -t status_lines < <("${PY}" - <<PY
import json
from pathlib import Path
import pandas as pd

metrics = Path("${METRICS_SOURCE}")
df = pd.read_csv(metrics)
train = df[["step", "train_loss"]].dropna(subset=["train_loss"])
val = df[["step", "val_loss"]].dropna(subset=["val_loss"])
last_step = int(train["step"].max())
target_max_steps = last_step + int("${EXTRA_STEPS}")
best = val.loc[val["val_loss"].idxmin()] if len(val) else None
last_val = val.iloc[-1] if len(val) else None
summary = {
    "metrics_csv": str(metrics),
    "metrics_mtime": metrics.stat().st_mtime,
    "last_train_step": last_step,
    "target_max_steps": target_max_steps,
    "extra_steps_requested": int("${EXTRA_STEPS}"),
    "last_train_loss": float(train.iloc[-1]["train_loss"]) if len(train) else None,
    "last_val_step": int(last_val["step"]) if last_val is not None else None,
    "last_val_loss": float(last_val["val_loss"]) if last_val is not None else None,
    "best_val_step": int(best["step"]) if best is not None else None,
    "best_val_loss": float(best["val_loss"]) if best is not None else None,
}
print(last_step)
print(target_max_steps)
print(json.dumps(summary, indent=2))
PY
)

LAST_STEP="${status_lines[0]}"
TARGET_MAX_STEPS="${status_lines[1]}"
STATUS_JSON="$(printf '%s\n' "${status_lines[@]:2}")"

STAMP="$(date +%Y%m%d_%H%M%S)"
BACKUP_DIR="${RUN_DIR}/checkpoint_backups/pre_resume_${STAMP}"
mkdir -p "${BACKUP_DIR}"

printf '%s\n' "${STATUS_JSON}" > "${BACKUP_DIR}/pre_resume_training_status.json"
cp -a "${METRICS_SOURCE}" "${BACKUP_DIR}/metrics_pre_resume.csv"

# Hardlinks preserve the old checkpoint contents without doubling disk usage.
# If hardlinking fails, fall back to a real copy.
ln "${BEST_CKPT}" "${BACKUP_DIR}/best_pre_resume.ckpt" 2>/dev/null || cp -a "${BEST_CKPT}" "${BACKUP_DIR}/best_pre_resume.ckpt"
ln "${LAST_CKPT}" "${BACKUP_DIR}/last_pre_resume.ckpt" 2>/dev/null || cp -a "${LAST_CKPT}" "${BACKUP_DIR}/last_pre_resume.ckpt"

cat > "${RUN_DIR}/resume_request_${STAMP}.json" <<JSON
{
  "resume_type": "continue_existing_celltype_st_se_run",
  "run_dir": "${RUN_DIR}",
  "last_ckpt": "${LAST_CKPT}",
  "metrics_source": "${METRICS_SOURCE}",
  "best_ckpt_backup": "${BACKUP_DIR}/best_pre_resume.ckpt",
  "last_ckpt_backup": "${BACKUP_DIR}/last_pre_resume.ckpt",
  "last_step_before_resume": ${LAST_STEP},
  "extra_steps_requested": ${EXTRA_STEPS},
  "target_training_max_steps": ${TARGET_MAX_STEPS},
  "tmpdir": "${TMPDIR}",
  "gpu_id": "${GPU_ID}",
  "state_force_torch_load_weights_only_false": "${STATE_FORCE_TORCH_LOAD_WEIGHTS_ONLY_FALSE}",
  "created_at": "${STAMP}"
}
JSON

echo "[$(date '+%F %T')] [backup] ${BACKUP_DIR}"
cat "${BACKUP_DIR}/pre_resume_training_status.json"
echo "[$(date '+%F %T')] [resume] from last.ckpt; target max_steps=${TARGET_MAX_STEPS}; gpu=${GPU_ID}"
echo "[tmpdir] ${TMPDIR}"

train_cmd=(
  "${PY}" -m state tx train
  "data.kwargs.toml_config_path=${STATE_TOML_PATH}"
  "data.kwargs.num_workers=${DATA_NUM_WORKERS:-16}"
  "data.kwargs.embed_key=X_state"
  "data.kwargs.output_space=all"
  "data.kwargs.batch_col=${BATCH_COL}"
  "data.kwargs.pert_col=cytokine"
  "data.kwargs.cell_type_key=${CONTEXT_COL}"
  "data.kwargs.control_pert=PBS"
  "data.kwargs.val_subsample_fraction=${VAL_SUBSAMPLE_FRACTION:-0.02}"
  "data.kwargs.use_consecutive_loading=${USE_CONSECUTIVE_LOADING:-true}"
  "training.max_steps=${TARGET_MAX_STEPS}"
  "training.ckpt_every_n_steps=${TRAIN_CKPT_EVERY_N_STEPS:-5000}"
  "training.batch_size=${TRAIN_BATCH_SIZE:-32}"
  "training.lr=${TRAIN_LR:-3e-4}"
  "model.kwargs.cell_set_len=${CELL_SET_LEN:-512}"
  "model.kwargs.hidden_dim=768"
  "model.kwargs.batch_encoder=true"
  "model=state"
  "training.val_freq=${TRAIN_VAL_FREQ:-5000}"
  "model.kwargs.n_encoder_layers=4"
  "model.kwargs.n_decoder_layers=4"
  "model.kwargs.transformer_backbone_key=llama"
  "model.kwargs.transformer_backbone_kwargs.num_attention_heads=12"
  "output_dir=${RUN_PARENT_DIR}"
  "name=${RUN_TAG}"
)

CUDA_VISIBLE_DEVICES="${GPU_ID}" "${train_cmd[@]}"
echo "[$(date '+%F %T')] [done] resumed training completed"
