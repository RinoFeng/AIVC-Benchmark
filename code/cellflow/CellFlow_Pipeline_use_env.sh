#!/usr/bin/env bash
set -euo pipefail

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

require_file() {
    [[ -f "$1" ]] || die "Required file not found: $1"
}

ensure_dir() {
    if [[ ! -d "$1" ]]; then
        log "Creating directory: $1"
        mkdir -p "$1"
    fi
}

usage() {
    cat <<'EOF'
Usage:
  bash /data/zyfeng/CellFlow/Script/CellFlow_Pipeline_use_env.sh /path/to/pipeline.env

This pipeline is env-driven. It prepares a run-specific CellFlow notebook,
writes run metadata, and can optionally run cell-eval after prediction files exist.

See:
  /data/zyfeng/CellFlow/Script/cellflow_pipeline_env_template.env
  /data/zyfeng/CellFlow/Script/CellFlow_Pipeline_use_env.md
EOF
}

[[ $# -eq 1 ]] || { usage; exit 1; }
ENV_PATH="$1"
require_file "${ENV_PATH}"
# shellcheck disable=SC1090
source "${ENV_PATH}"

PROJECT_ROOT="${PROJECT_ROOT:-/data/zyfeng/CellFlow}"
STATE_PROJECT_ROOT="${STATE_PROJECT_ROOT:-/data/zyfeng/State}"
CONDA_ENV_NOTEBOOK="${CONDA_ENV_NOTEBOOK:-cellflow}"
CONDA_ENV_EVAL="${CONDA_ENV_EVAL:-state_env}"
DATASET="${DATASET:-parse_pbmc}"
MODEL="${MODEL:-cellflow}"
PROTOCOL="${PROTOCOL:-fewshot}"
TARGET_CONTEXT="${TARGET_CONTEXT:-pDC}"
ALPHA="${ALPHA:-0.3}"
SEED="${SEED:-42}"
RUN_NAME="${RUN_NAME:-full_run}"
MODE="${MODE:-full}"

RAW_ADATA_PATH="${RAW_ADATA_PATH:-/data_fast/jony/AIVC/datasets/Parse_PBMC/Parse_10M_PBMC_cytokines.h5ad}"
STATE_PROCESSED_PATH="${STATE_PROCESSED_PATH:-/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad}"
MANIFEST_PATH="${MANIFEST_PATH:-/data/zyfeng/State/splits/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/parse_pbmc_fewshot_seed42_manifest.json}"

RESULTS_ROOT="${RESULTS_ROOT:-${STATE_PROJECT_ROOT}/results}"
RUN_DIR="${RUN_DIR:-${RESULTS_ROOT}/${MODEL}/${DATASET}/${PROTOCOL}/${TARGET_CONTEXT}/alpha_${ALPHA}/seed_${SEED}/${RUN_NAME}}"
NOTEBOOK_DIR="${NOTEBOOK_DIR:-${RUN_DIR}}"
GENERATED_NOTEBOOK_PATH="${GENERATED_NOTEBOOK_PATH:-${NOTEBOOK_DIR}/${DATASET}_${PROTOCOL}_${TARGET_CONTEXT}_alpha_${ALPHA}_seed_${SEED}_${RUN_NAME}.ipynb}"

TEMPLATE_NOTEBOOK_PATH="${TEMPLATE_NOTEBOOK_PATH:-${PROJECT_ROOT}/Script/CellFlow_Parse_PBMC_full_pipeline.ipynb}"
if [[ "${MODE}" == "manifest" ]]; then
    TEMPLATE_NOTEBOOK_PATH="${TEMPLATE_NOTEBOOK_PATH:-${PROJECT_ROOT}/Script/CellFlow_Parse_PBMC_manifest_pipeline.ipynb}"
fi

SAVED_LOGGED_ADATA_PATH="${SAVED_LOGGED_ADATA_PATH:-${PROJECT_ROOT}/tmp/${DATASET}_hvg_split_logged.h5ad}"
SAVED_TRAIN_VISIBLE_PCA_PATH="${SAVED_TRAIN_VISIBLE_PCA_PATH:-${PROJECT_ROOT}/tmp/${DATASET}_train_visible_pca.h5ad}"
SAVED_VAL_PROJECTED_PATH="${SAVED_VAL_PROJECTED_PATH:-${PROJECT_ROOT}/tmp/${DATASET}_val_projected_full.h5ad}"
SAVED_TEST_PROJECTED_PATH="${SAVED_TEST_PROJECTED_PATH:-${PROJECT_ROOT}/tmp/${DATASET}_test_projected_full.h5ad}"

CUDA_VISIBLE_DEVICES_CFG="${CUDA_VISIBLE_DEVICES_CFG:-0}"
XLA_MEM_FRACTION="${XLA_MEM_FRACTION:-0.70}"
USE_SAVED_LOGGED_ADATA="${USE_SAVED_LOGGED_ADATA:-true}"
USE_SAVED_TRAIN_VISIBLE_PCA="${USE_SAVED_TRAIN_VISIBLE_PCA:-true}"
USE_SAVED_VAL_TEST_PROJECTED="${USE_SAVED_VAL_TEST_PROJECTED:-false}"
WRITE_INTERMEDIATE_CACHE="${WRITE_INTERMEDIATE_CACHE:-true}"
N_PCS="${N_PCS:-100}"
TARGET_SUM="${TARGET_SUM:-10000}"
TRAIN_BATCH_SIZE="${TRAIN_BATCH_SIZE:-256}"
NUM_ITERATIONS="${NUM_ITERATIONS:-50000}"
VALID_FREQ="${VALID_FREQ:-5000}"
VALIDATION_PROFILE="${VALIDATION_PROFILE:-filtered_subsample}"
MAX_VAL_CELLS_PER_CONDITION="${MAX_VAL_CELLS_PER_CONDITION:-500}"
N_CONDITIONS_ON_LOG_ITERATION="${N_CONDITIONS_ON_LOG_ITERATION:-5}"
N_CONDITIONS_ON_TRAIN_END="${N_CONDITIONS_ON_TRAIN_END:-20}"
USE_FULL_CONTROL_FOR_PREDICTION="${USE_FULL_CONTROL_FOR_PREDICTION:-true}"
MAX_PRED_CTRL_CELLS_PER_GROUP="${MAX_PRED_CTRL_CELLS_PER_GROUP:-}"
WRITE_PREDICTION_FILES="${WRITE_PREDICTION_FILES:-true}"
RUN_CELL_EVAL="${RUN_CELL_EVAL:-0}"
CELL_EVAL_PROFILE="${CELL_EVAL_PROFILE:-minimal}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"
THREADS="${THREADS:-16}"

PREPARE_NOTEBOOK="${PREPARE_NOTEBOOK:-1}"
WRITE_RUN_METADATA="${WRITE_RUN_METADATA:-1}"

require_file "${RAW_ADATA_PATH}"
require_file "${STATE_PROCESSED_PATH}"
require_file "${MANIFEST_PATH}"
require_file "${TEMPLATE_NOTEBOOK_PATH}"
require_file "${PROJECT_ROOT}/Script/prepare_cellflow_notebook.py"

ensure_dir "${RUN_DIR}"
ensure_dir "${NOTEBOOK_DIR}"
ensure_dir "$(dirname "${SAVED_LOGGED_ADATA_PATH}")"

if [[ "${PREPARE_NOTEBOOK}" == "1" ]]; then
    log "Preparing run-specific notebook: ${GENERATED_NOTEBOOK_PATH}"
    python "${PROJECT_ROOT}/Script/prepare_cellflow_notebook.py" \
        --template-path "${TEMPLATE_NOTEBOOK_PATH}" \
        --output-notebook "${GENERATED_NOTEBOOK_PATH}" \
        --mode "${MODE}" \
        --cuda-visible-devices "${CUDA_VISIBLE_DEVICES_CFG}" \
        --xla-mem-fraction "${XLA_MEM_FRACTION}" \
        --raw-adata-path "${RAW_ADATA_PATH}" \
        --state-processed-path "${STATE_PROCESSED_PATH}" \
        --manifest-path "${MANIFEST_PATH}" \
        --output-dir "${RUN_DIR}" \
        --saved-logged-adata-path "${SAVED_LOGGED_ADATA_PATH}" \
        --saved-train-visible-pca-path "${SAVED_TRAIN_VISIBLE_PCA_PATH}" \
        --saved-val-projected-path "${SAVED_VAL_PROJECTED_PATH}" \
        --saved-test-projected-path "${SAVED_TEST_PROJECTED_PATH}" \
        --use-saved-logged-adata "${USE_SAVED_LOGGED_ADATA}" \
        --use-saved-train-visible-pca "${USE_SAVED_TRAIN_VISIBLE_PCA}" \
        --use-saved-val-test-projected "${USE_SAVED_VAL_TEST_PROJECTED}" \
        --write-intermediate-cache "${WRITE_INTERMEDIATE_CACHE}" \
        --n-pcs "${N_PCS}" \
        --target-sum "${TARGET_SUM}" \
        --train-batch-size "${TRAIN_BATCH_SIZE}" \
        --num-iterations "${NUM_ITERATIONS}" \
        --valid-freq "${VALID_FREQ}" \
        --rng-seed "${SEED}" \
        --validation-profile "${VALIDATION_PROFILE}" \
        --max-val-cells-per-condition "${MAX_VAL_CELLS_PER_CONDITION}" \
        --n-conditions-on-log-iteration "${N_CONDITIONS_ON_LOG_ITERATION}" \
        --n-conditions-on-train-end "${N_CONDITIONS_ON_TRAIN_END}" \
        --use-full-control-for-prediction "${USE_FULL_CONTROL_FOR_PREDICTION}" \
        --max-pred-ctrl-cells-per-group "${MAX_PRED_CTRL_CELLS_PER_GROUP}" \
        --write-prediction-files "${WRITE_PREDICTION_FILES}" \
        --run-cell-eval false \
        --cell-eval-profile "${CELL_EVAL_PROFILE}"
fi

if [[ "${WRITE_RUN_METADATA}" == "1" ]]; then
    RUN_METADATA_PATH="${RUN_DIR}/run_metadata.json"
    log "Writing run metadata: ${RUN_METADATA_PATH}"
    cat > "${RUN_METADATA_PATH}" <<EOF
{
  "model": "${MODEL}",
  "dataset": "${DATASET}",
  "protocol": "${PROTOCOL}",
  "target_context": "${TARGET_CONTEXT}",
  "alpha": "${ALPHA}",
  "seed": ${SEED},
  "manifest_path": "${MANIFEST_PATH}",
  "raw_adata_path": "${RAW_ADATA_PATH}",
  "state_processed_path": "${STATE_PROCESSED_PATH}",
  "run_dir": "${RUN_DIR}",
  "generated_notebook_path": "${GENERATED_NOTEBOOK_PATH}",
  "mode": "${MODE}",
  "cuda_visible_devices": "${CUDA_VISIBLE_DEVICES_CFG}",
  "xla_mem_fraction": "${XLA_MEM_FRACTION}",
  "train_batch_size": ${TRAIN_BATCH_SIZE},
  "num_iterations": ${NUM_ITERATIONS},
  "valid_freq": ${VALID_FREQ},
  "validation_profile": "${VALIDATION_PROFILE}",
  "cell_eval_profiles": "${CELL_EVAL_PROFILE}"
}
EOF
fi

if [[ "${RUN_CELL_EVAL}" == "1" ]]; then
    log "Running post-hoc cell-eval"
    RUN_DIR="${RUN_DIR}" \
    STATE_ENV="${CONDA_ENV_EVAL}" \
    CELL_EVAL_BIN="${CELL_EVAL_BIN}" \
    PERT_COL="${PERT_COL}" \
    CONTROL_PERT="${CONTROL_PERT}" \
    PROFILES="${CELL_EVAL_PROFILE}" \
    THREADS="${THREADS}" \
    bash "${PROJECT_ROOT}/Script/run_parse_pbmc_cellflow_cell_eval.sh"
else
    log "Notebook prepared. Next step: open and run ${GENERATED_NOTEBOOK_PATH}"
    log "After adata_pred.h5ad and adata_real.h5ad exist, rerun this script with RUN_CELL_EVAL=1 or run run_parse_pbmc_cellflow_cell_eval.sh directly."
fi
