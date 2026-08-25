#!/usr/bin/env bash
set -euo pipefail

CONTEXT_KIND="${1:-}"
PROTOCOL="${2:-}"
TARGET_CONTEXT="${3:-}"
ALPHA="${4:-0.3}"
SEED="${5:-42}"
NUM_THREADS="${NUM_THREADS:-8}"
MAX_EVAL_CELLS_PER_COMBO="${MAX_EVAL_CELLS_PER_COMBO:-0}"
RUN_CELL_EVAL="${RUN_CELL_EVAL:-1}"
SKIP_BASELINE_BUILD="${SKIP_BASELINE_BUILD:-0}"

if [[ -z "${CONTEXT_KIND}" || -z "${PROTOCOL}" || -z "${TARGET_CONTEXT}" ]]; then
  echo "Usage: $0 {celltype|donor} {fewshot|zeroshot} TARGET_CONTEXT [ALPHA] [SEED]" >&2
  exit 1
fi

PY="/home/ziyao_feng/miniforge3/envs/state_env/bin/python"
STATE_ROOT="/data/zyfeng/State"

export PYTHONPATH="${STATE_ROOT}/git_clone/state/src"
export MPLCONFIGDIR="${STATE_ROOT}/tmp/matplotlib_cache"
export NUMBA_CACHE_DIR="${STATE_ROOT}/tmp/numba_cache"
export TMPDIR="${STATE_ROOT}/tmp/runtime_tmp"
export TEMP="${STATE_ROOT}/tmp/runtime_tmp"
export TMP="${STATE_ROOT}/tmp/runtime_tmp"
export WANDB_MODE="disabled"

mkdir -p "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$TMPDIR"
cd "${STATE_ROOT}"

if [[ "${CONTEXT_KIND}" == "celltype" ]]; then
  DATASET="parse_pbmc"
  BASELINE_PREFIX="celltype_context"
  CELLTYPE_COL="cell_type"
elif [[ "${CONTEXT_KIND}" == "donor" ]]; then
  DATASET="parse_pbmc_donorctx"
  BASELINE_PREFIX="donor_context"
  CELLTYPE_COL="donor"
else
  echo "Unsupported context kind: ${CONTEXT_KIND}" >&2
  exit 1
fi

if [[ "$PROTOCOL" == "fewshot" ]]; then
  MANIFEST_PATH="${STATE_ROOT}/splits/${DATASET}/fewshot/${TARGET_CONTEXT}/alpha_${ALPHA}/seed_${SEED}/${DATASET}_fewshot_seed${SEED}_manifest.json"
  OUTPUT_DIR="${STATE_ROOT}/results/baselines/parse_pbmc/${BASELINE_PREFIX}/fewshot/${TARGET_CONTEXT}/alpha_${ALPHA}/seed_${SEED}"
elif [[ "$PROTOCOL" == "zeroshot" ]]; then
  MANIFEST_PATH="${STATE_ROOT}/splits/${DATASET}/zeroshot/${TARGET_CONTEXT}/alpha_na/seed_${SEED}/${DATASET}_zeroshot_seed${SEED}_manifest.json"
  OUTPUT_DIR="${STATE_ROOT}/results/baselines/parse_pbmc/${BASELINE_PREFIX}/zeroshot/${TARGET_CONTEXT}/seed_${SEED}"
else
  echo "Unsupported protocol: ${PROTOCOL}" >&2
  exit 1
fi

ADATA_PATH="${STATE_ROOT}/Parse_PBMC/data/processed_data/train_data.h5ad"

if [[ "${SKIP_BASELINE_BUILD}" == "1" ]]; then
  echo "[baseline-build] skipped; using existing h5ad files under ${OUTPUT_DIR}"
else
  echo "[baseline-build] kind=${CONTEXT_KIND} protocol=${PROTOCOL} target=${TARGET_CONTEXT} seed=${SEED}"
  "$PY" "${STATE_ROOT}/Script/compute_mean_baselines.py" \
    --adata-path "${ADATA_PATH}" \
    --manifest-path "${MANIFEST_PATH}" \
    --output-dir "${OUTPUT_DIR}" \
    --baseline all \
    --feature-space highly_variable \
    --num-threads "${NUM_THREADS}" \
    --max-eval-cells-per-combo "${MAX_EVAL_CELLS_PER_COMBO}" \
    --subsample-seed "${SEED}"
fi

if [[ "${RUN_CELL_EVAL}" != "1" ]]; then
  echo "[done] baseline h5ad files only: ${OUTPUT_DIR}"
  echo "[note] RUN_CELL_EVAL=0 was set; skipping cell-eval."
  exit 0
fi

for baseline_name in perturbation_mean context_mean; do
  for h5ad_name in adata_pred.h5ad adata_real.h5ad; do
    if [[ ! -s "${OUTPUT_DIR}/${baseline_name}/${h5ad_name}" ]]; then
      echo "Missing required file: ${OUTPUT_DIR}/${baseline_name}/${h5ad_name}" >&2
      exit 1
    fi
  done
done

echo "[cell-eval] perturbation_mean"
cell-eval run \
  --adata-pred "${OUTPUT_DIR}/perturbation_mean/adata_pred.h5ad" \
  --adata-real "${OUTPUT_DIR}/perturbation_mean/adata_real.h5ad" \
  --control-pert "PBS" \
  --pert-col "cytokine" \
  --celltype-col "${CELLTYPE_COL}" \
  --outdir "${OUTPUT_DIR}/perturbation_mean" \
  --profile minimal \
  --num-threads "${NUM_THREADS}"

echo "[cell-eval] context_mean"
cell-eval run \
  --adata-pred "${OUTPUT_DIR}/context_mean/adata_pred.h5ad" \
  --adata-real "${OUTPUT_DIR}/context_mean/adata_real.h5ad" \
  --control-pert "PBS" \
  --pert-col "cytokine" \
  --celltype-col "${CELLTYPE_COL}" \
  --outdir "${OUTPUT_DIR}/context_mean" \
  --profile minimal \
  --num-threads "${NUM_THREADS}"

echo "[done] ${OUTPUT_DIR}"
