#!/usr/bin/env bash
set -euo pipefail

STATE_ENV="${STATE_ENV:-state_env}"
ADATA_PATH="${ADATA_PATH:-/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad}"
OUTPUT_DIR="${OUTPUT_DIR:-/data/zyfeng/State/results/summary/parse_pbmc_pca_donor_celltype}"
MAX_PER_COMBO="${MAX_PER_COMBO:-1000}"
MAX_TOTAL="${MAX_TOTAL:-200000}"
N_PCS="${N_PCS:-20}"
SEED="${SEED:-42}"
CONTROL_ONLY="${CONTROL_ONLY:-0}"
STANDARDIZE="${STANDARDIZE:-0}"
THREADS="${THREADS:-16}"

mkdir -p "${OUTPUT_DIR}" /data/zyfeng/State/tmp/matplotlib_cache /data/zyfeng/State/tmp/joblib_tmp
export MPLCONFIGDIR="/data/zyfeng/State/tmp/matplotlib_cache"
export TMPDIR="/data/zyfeng/State/tmp"
export OMP_NUM_THREADS="${THREADS}"
export MKL_NUM_THREADS="${THREADS}"
export OPENBLAS_NUM_THREADS="${THREADS}"

args=(
  --adata-path "${ADATA_PATH}"
  --output-dir "${OUTPUT_DIR}"
  --max-cells-per-donor-celltype "${MAX_PER_COMBO}"
  --max-total-cells "${MAX_TOTAL}"
  --n-pcs "${N_PCS}"
  --seed "${SEED}"
)
if [[ "${CONTROL_ONLY}" == "1" ]]; then
  args+=(--control-only)
fi
if [[ "${STANDARDIZE}" == "1" ]]; then
  args+=(--standardize)
fi

conda run -n "${STATE_ENV}" python /data/zyfeng/State/Script/plot_parse_pbmc_pca_by_donor_celltype.py "${args[@]}"
