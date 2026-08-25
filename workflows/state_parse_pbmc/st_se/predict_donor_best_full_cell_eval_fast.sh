#!/usr/bin/env bash
set -euo pipefail

# Fast full predict + full cell-eval for Parse-PBMC ST+SE donor zero-shot.
# It keeps full adata_pred.h5ad / adata_real.h5ad and full cell-eval outputs.
# Worker count can be overridden without editing code:
#   PREDICT_NUM_WORKERS=8 THREADS=16 bash predict_donor_best_full_cell_eval_fast.sh 3

ROOT="/data/zyfeng/State"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
STATE_PYTHONPATH="${STATE_PYTHONPATH:-${ROOT}/git_clone/state/src}"

export PYTHONPATH="${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
export WANDB_MODE="${WANDB_MODE:-disabled}"
export PYTHONUNBUFFERED=1

# Use a dedicated temp/cache namespace for this full prediction run.
export TMPDIR="${TMPDIR:-${ROOT}/tmp_predict_full_fast}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

GPU_ID="${1:-${GPU_ID:-3}}"
THREADS="${THREADS:-16}"
PREDICT_NUM_WORKERS="${PREDICT_NUM_WORKERS:-16}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"
export STATE_PREDICT_NUM_WORKERS="${PREDICT_NUM_WORKERS}"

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
LOG_ROOT="${ROOT}/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_se/logs"
mkdir -p "${LOG_ROOT}"

[[ -d "${RUN_DIR}" ]] || { echo "[error] missing run dir: ${RUN_DIR}" >&2; exit 1; }
[[ -f "${TOML_PATH}" ]] || { echo "[error] missing TOML: ${TOML_PATH}" >&2; exit 1; }
[[ -f "${CKPT_PATH}" ]] || { echo "[error] missing checkpoint: ${CKPT_PATH}" >&2; exit 1; }

if [[ -e "${RESULT_DIR}" ]]; then
  STAMP="$(date +%Y%m%d_%H%M%S)"
  BACKUP="${RESULT_DIR}.backup_${STAMP}"
  echo "[warn] existing result dir found; moving it to ${BACKUP}"
  mv "${RESULT_DIR}" "${BACKUP}"
fi

REQUEST_JSON="${RUN_DIR}/predict_best_full_fast_request_$(date +%Y%m%d_%H%M%S).json"
cat > "${REQUEST_JSON}" <<JSON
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
  "predict_num_workers": "${PREDICT_NUM_WORKERS}",
  "tmpdir": "${TMPDIR}"
}
JSON

START_TS="$(date +%s)"
echo "[$(date '+%F %T')] [predict+cell-eval full fast] donor ST+SE"
echo "[gpu] ${GPU_ID}"
echo "[threads] ${THREADS}"
echo "[predict_num_workers] ${PREDICT_NUM_WORKERS}"
echo "[run_dir] ${RUN_DIR}"
echo "[checkpoint] ${CKPT_NAME}"
echo "[result_dir] ${RESULT_DIR}"
echo "[tmpdir] ${TMPDIR}"
echo "[request_json] ${REQUEST_JSON}"

CUDA_VISIBLE_DEVICES="${GPU_ID}" "${PY}" -m state tx predict \
  --output-dir "${RUN_DIR}" \
  --checkpoint "${CKPT_NAME}" \
  --toml "${TOML_PATH}" \
  --profile full

END_TS="$(date +%s)"
echo "[$(date '+%F %T')] [done] ${RESULT_DIR}"
echo "[elapsed_sec] $((END_TS - START_TS))"
find "${RESULT_DIR}" -maxdepth 1 -type f -printf '%s %p\n' | sort -nr | head -40
