#!/usr/bin/env bash
set -euo pipefail

PROTOCOL="${1:-fewshot}"
TARGET_DONOR="${2:-Donor1}"
ALPHA="${3:-0.3}"
SEED="${4:-42}"
NUM_THREADS="${NUM_THREADS:-8}"
MAX_EVAL_CELLS_PER_COMBO="${MAX_EVAL_CELLS_PER_COMBO:-0}"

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

if [[ "$PROTOCOL" == "fewshot" ]]; then
  MANIFEST_PATH="${STATE_ROOT}/splits/parse_pbmc_donorctx/fewshot/${TARGET_DONOR}/alpha_${ALPHA}/seed_${SEED}/parse_pbmc_donorctx_fewshot_seed${SEED}_manifest.json"
  OUTPUT_DIR="${STATE_ROOT}/results/baselines/parse_pbmc/donor_context/fewshot/${TARGET_DONOR}/alpha_${ALPHA}/seed_${SEED}"
elif [[ "$PROTOCOL" == "zeroshot" ]]; then
  MANIFEST_PATH="${STATE_ROOT}/splits/parse_pbmc_donorctx/zeroshot/${TARGET_DONOR}/alpha_na/seed_${SEED}/parse_pbmc_donorctx_zeroshot_seed${SEED}_manifest.json"
  OUTPUT_DIR="${STATE_ROOT}/results/baselines/parse_pbmc/donor_context/zeroshot/${TARGET_DONOR}/seed_${SEED}"
else
  echo "Unsupported protocol: $PROTOCOL" >&2
  echo "Usage: $0 {fewshot|zeroshot} [TARGET_DONOR] [ALPHA] [SEED]" >&2
  exit 1
fi

ADATA_PATH="${STATE_ROOT}/Parse_PBMC/data/processed_data/train_data.h5ad"

echo "[baseline-build] protocol=${PROTOCOL} donor=${TARGET_DONOR} seed=${SEED}"
"$PY" "${STATE_ROOT}/Script/compute_mean_baselines.py" \
  --adata-path "${ADATA_PATH}" \
  --manifest-path "${MANIFEST_PATH}" \
  --output-dir "${OUTPUT_DIR}" \
  --baseline all \
  --num-threads "${NUM_THREADS}" \
  --max-eval-cells-per-combo "${MAX_EVAL_CELLS_PER_COMBO}" \
  --subsample-seed "${SEED}"

echo "[cell-eval] perturbation_mean"
cell-eval run \
  --adata-pred "${OUTPUT_DIR}/perturbation_mean/adata_pred.h5ad" \
  --adata-real "${OUTPUT_DIR}/perturbation_mean/adata_real.h5ad" \
  --control-pert "PBS" \
  --pert-col "cytokine" \
  --celltype-col "donor" \
  --outdir "${OUTPUT_DIR}/perturbation_mean" \
  --profile minimal \
  --num-threads "${NUM_THREADS}"

echo "[cell-eval] context_mean"
cell-eval run \
  --adata-pred "${OUTPUT_DIR}/context_mean/adata_pred.h5ad" \
  --adata-real "${OUTPUT_DIR}/context_mean/adata_real.h5ad" \
  --control-pert "PBS" \
  --pert-col "cytokine" \
  --celltype-col "donor" \
  --outdir "${OUTPUT_DIR}/context_mean" \
  --profile minimal \
  --num-threads "${NUM_THREADS}"

echo "[done] ${OUTPUT_DIR}"
