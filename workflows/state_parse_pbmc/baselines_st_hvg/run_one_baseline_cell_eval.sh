#!/usr/bin/env bash
set -euo pipefail

TASK="${1:?Usage: bash run_one_baseline_cell_eval.sh <donor|celltype>}"

ROOT="/data/zyfeng/State"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/cell-eval}"
export PYTHONPATH="${ROOT}/git_clone/state/src${PYTHONPATH:+:${PYTHONPATH}}"
export WANDB_MODE="${WANDB_MODE:-disabled}"
export TMPDIR="${ROOT}/tmp/runtime_tmp"
export TEMP="${TMPDIR}"
export TMP="${TMPDIR}"
export NUMBA_CACHE_DIR="${ROOT}/tmp/numba_cache"
export MPLCONFIGDIR="${ROOT}/tmp/matplotlib_cache"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

SEED="${SEED:-42}"
BASELINE="${BASELINE:-all}"  # all | perturbation_mean | context_mean
PROFILE="${PROFILE:-full}"   # full recommended for final comparison; minimal for smoke test
NUM_THREADS="${NUM_THREADS:-16}"
CHUNK_SIZE="${CHUNK_SIZE:-32768}"
HIGH_MEMORY="${HIGH_MEMORY:-1}"  # 1 = load full 2000-HVG matrix into RAM for faster baseline generation
HIGH_MEMORY_LOAD_CHUNK_SIZE="${HIGH_MEMORY_LOAD_CHUNK_SIZE:-131072}"
MAX_EVAL_CELLS_PER_COMBO="${MAX_EVAL_CELLS_PER_COMBO:-0}"  # 0 = full eval cells
RUN_CELL_EVAL="${RUN_CELL_EVAL:-1}"
DELETE_ADATAS_AFTER_EVAL="${DELETE_ADATAS_AFTER_EVAL:-0}"

DATA_ROOT="${ROOT}/Parse_PBMC/data/context_zeroshot_protein_hvg2000_20260804/st_hvg_sorted"
SPLIT_ROOT="${ROOT}/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg"
OUT_ROOT="${ROOT}/results/baselines/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg"

case "${TASK}" in
  donor)
    TASK_NAME="donor8_train1_val3_test_zeroshot"
    DATASET_NAME="parse_pbmc_protein_hvg2000_donor8_train1_val3_test_zeroshot"
    CELL_EVAL_CONTEXT_COL="donor"
    ;;
  celltype)
    TASK_NAME="celltype13_train1_val4_test_zeroshot"
    DATASET_NAME="parse_pbmc_protein_hvg2000_celltype13_train1_val4_test_zeroshot"
    CELL_EVAL_CONTEXT_COL="cell_type"
    ;;
  *)
    echo "[error] TASK must be donor or celltype, got: ${TASK}" >&2
    exit 1
    ;;
esac

ADATA_PATH="${DATA_ROOT}/${TASK_NAME}/train_data.h5ad"
SRC_MANIFEST="${SPLIT_ROOT}/${TASK_NAME}/seed_${SEED}/${DATASET_NAME}_seed${SEED}_manifest.json"
OUTPUT_DIR="${OUT_ROOT}/${TASK_NAME}/seed_${SEED}"

[[ -s "${ADATA_PATH}" ]] || { echo "[error] missing h5ad: ${ADATA_PATH}" >&2; exit 1; }
[[ -s "${SRC_MANIFEST}" ]] || { echo "[error] missing manifest: ${SRC_MANIFEST}" >&2; exit 1; }
mkdir -p "${OUTPUT_DIR}"

cat > "${OUTPUT_DIR}/baseline_run_request.json" <<JSON
{
  "task": "${TASK}",
  "task_name": "${TASK_NAME}",
  "model_variant_compared_to": "State ST+HVG",
  "gene_space": "SE protein-space HVG2000",
  "adata_path": "${ADATA_PATH}",
  "source_manifest": "${SRC_MANIFEST}",
  "baseline": "${BASELINE}",
  "baseline_semantics": "State official context_mean / perturb_mean formulas",
  "profile": "${PROFILE}",
  "high_memory": "${HIGH_MEMORY}",
  "high_memory_load_chunk_size": ${HIGH_MEMORY_LOAD_CHUNK_SIZE},
  "max_eval_cells_per_combo": ${MAX_EVAL_CELLS_PER_COMBO},
  "delete_adatas_after_eval": "${DELETE_ADATAS_AFTER_EVAL}"
}
JSON

echo "[$(date '+%F %T')] [baseline-build] task=${TASK} baseline=${BASELINE}"
extra_args=()
if [[ "${HIGH_MEMORY}" == "1" ]]; then
  extra_args+=(--high-memory --high-memory-load-chunk-size "${HIGH_MEMORY_LOAD_CHUNK_SIZE}")
fi
"${PY}" "${ROOT}/Script/compute_state_official_mean_baselines.py" \
  --adata-path "${ADATA_PATH}" \
  --manifest-path "${SRC_MANIFEST}" \
  --output-dir "${OUTPUT_DIR}" \
  --baseline "${BASELINE}" \
  --feature-space all \
  --chunk-size "${CHUNK_SIZE}" \
  --num-threads "${NUM_THREADS}" \
  --max-eval-cells-per-combo "${MAX_EVAL_CELLS_PER_COMBO}" \
  --subsample-seed "${SEED}" \
  "${extra_args[@]}"

if [[ "${RUN_CELL_EVAL}" != "1" ]]; then
  echo "[$(date '+%F %T')] [done] baseline h5ad only: ${OUTPUT_DIR}"
  exit 0
fi

baselines=()
if [[ "${BASELINE}" == "all" ]]; then
  baselines=(perturbation_mean context_mean)
else
  baselines=("${BASELINE}")
fi

for b in "${baselines[@]}"; do
  for h in adata_pred.h5ad adata_real.h5ad; do
    [[ -s "${OUTPUT_DIR}/${b}/${h}" ]] || { echo "[error] missing ${OUTPUT_DIR}/${b}/${h}" >&2; exit 1; }
  done
  echo "[$(date '+%F %T')] [cell-eval] task=${TASK} baseline=${b} profile=${PROFILE}"
  "${CELL_EVAL_BIN}" run \
    --adata-pred "${OUTPUT_DIR}/${b}/adata_pred.h5ad" \
    --adata-real "${OUTPUT_DIR}/${b}/adata_real.h5ad" \
    --control-pert "PBS" \
    --pert-col "cytokine" \
    --celltype-col "${CELL_EVAL_CONTEXT_COL}" \
    --outdir "${OUTPUT_DIR}/${b}" \
    --profile "${PROFILE}" \
    --num-threads "${NUM_THREADS}"

  if [[ "${DELETE_ADATAS_AFTER_EVAL}" == "1" ]]; then
    echo "[$(date '+%F %T')] [cleanup] removing baseline adatas for ${b}"
    rm -f "${OUTPUT_DIR}/${b}/adata_pred.h5ad" "${OUTPUT_DIR}/${b}/adata_real.h5ad"
  fi
done

echo "[$(date '+%F %T')] [done] ${OUTPUT_DIR}"
