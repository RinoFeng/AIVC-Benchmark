#!/usr/bin/env bash
set -euo pipefail

# Predict + full cell-eval for Parse-PBMC ST+SE donor zero-shot using current best.ckpt.
# This does not train. It preserves adata_pred.h5ad / adata_real.h5ad and full cell-eval outputs.

ROOT="/data/zyfeng/State"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
STATE_PYTHONPATH="${STATE_PYTHONPATH:-${ROOT}/git_clone/state/src}"

export PYTHONPATH="${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
export WANDB_MODE="${WANDB_MODE:-disabled}"
export PYTHONUNBUFFERED=1
export TMPDIR="${TMPDIR:-${ROOT}/tmp_predict_full}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

GPU_ID="${1:-${GPU_ID:-4}}"
THREADS="${THREADS:-16}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"

SEED="${SEED:-42}"
TASK_NAME="donor8_train1_val3_test_zeroshot"
DATASET_NAME="parse_pbmc_st_se_protein_donor8_train1_val3_test_zeroshot"
RUN_TAG="donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k"

RESULT_ROOT="${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se"
SPLIT_ROOT="${ROOT}/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se"

RUN_DIR="${RESULT_ROOT}/${TASK_NAME}/seed_${SEED}/${RUN_TAG}"
TOML_PATH="${SPLIT_ROOT}/${TASK_NAME}/seed_${SEED}/${DATASET_NAME}_seed${SEED}.toml"
CKPT_NAME="${CKPT_NAME:-best.ckpt}"
CKPT_PATH="${RUN_DIR}/checkpoints/${CKPT_NAME}"
RESULT_DIR="${RUN_DIR}/eval_${CKPT_NAME}"

[[ -d "${RUN_DIR}" ]] || { echo "[error] missing run dir: ${RUN_DIR}" >&2; exit 1; }
[[ -f "${TOML_PATH}" ]] || { echo "[error] missing TOML: ${TOML_PATH}" >&2; exit 1; }
[[ -f "${CKPT_PATH}" ]] || { echo "[error] missing checkpoint: ${CKPT_PATH}" >&2; exit 1; }

if [[ -e "${RESULT_DIR}" ]]; then
  STAMP="$(date +%Y%m%d_%H%M%S)"
  BACKUP="${RESULT_DIR}.backup_${STAMP}"
  echo "[warn] existing result dir found; moving it to ${BACKUP}"
  mv "${RESULT_DIR}" "${BACKUP}"
fi

cat > "${RUN_DIR}/predict_best_full_request_$(date +%Y%m%d_%H%M%S).json" <<JSON
{
  "task": "${TASK_NAME}",
  "model_variant": "State ST+SE",
  "checkpoint": "${CKPT_NAME}",
  "checkpoint_path": "${CKPT_PATH}",
  "toml": "${TOML_PATH}",
  "run_dir": "${RUN_DIR}",
  "result_dir": "${RESULT_DIR}",
  "profile": "full",
  "preserve_adatas": true,
  "gpu_id": "${GPU_ID}",
  "threads": "${THREADS}",
  "tmpdir": "${TMPDIR}"
}
JSON

echo "[$(date '+%F %T')] [predict+cell-eval full] donor ST+SE"
echo "[gpu] ${GPU_ID}"
echo "[run_dir] ${RUN_DIR}"
echo "[checkpoint] ${CKPT_NAME}"
echo "[result_dir] ${RESULT_DIR}"
echo "[tmpdir] ${TMPDIR}"

CUDA_VISIBLE_DEVICES="${GPU_ID}" "${PY}" -m state tx predict \
  --output-dir "${RUN_DIR}" \
  --checkpoint "${CKPT_NAME}" \
  --toml "${TOML_PATH}" \
  --profile full

echo "[$(date '+%F %T')] [done] ${RESULT_DIR}"
find "${RESULT_DIR}" -maxdepth 1 -type f -printf '%s %p\n' | sort -nr | head -40
