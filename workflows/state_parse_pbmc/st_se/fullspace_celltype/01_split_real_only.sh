#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/State"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_ROOT="${SCRIPT_ROOT:-${ROOT}/Script}"

BASE_DIR="${BASE_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
REAL_SRC="${REAL_SRC:-${BASE_DIR}/adata_real.h5ad}"
SPLIT_ROOT="${SPLIT_ROOT:-${BASE_DIR}/split_by_cell_type_full_space_for_cell_eval}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_se/logs}"
mkdir -p "${SPLIT_ROOT}" "${LOG_DIR}"

CELLTYPE_VALUES=("B Intermediate/Memory" "CD4 Memory" "CD14 Mono" "pDC")
X_CHUNK_ROWS="${X_CHUNK_ROWS:-8192}"

log(){ echo "[$(date '+%F %T')] $*"; }

[[ -f "${REAL_SRC}" ]] || { echo "[error] missing REAL_SRC=${REAL_SRC}" >&2; exit 1; }

log "ST+SE celltype full-space real split only"
log "REAL_SRC=${REAL_SRC}"
log "SPLIT_ROOT=${SPLIT_ROOT}"
log "PCA fitting is intentionally disabled for this full-space split step."
df -h /data_fast /data || true
ls -lh "${REAL_SRC}"

if [[ -f "${SPLIT_ROOT}/pDC/adata_real.h5ad" && "${FORCE_SPLIT:-0}" != "1" ]]; then
  log "skip existing real split under ${SPLIT_ROOT}; set FORCE_SPLIT=1 to overwrite"
else
  log "split real full-space h5ad by cell_type"
  split_args=(
    "${SCRIPT_ROOT}/split_dense_h5ad_by_categorical_obs_stream.py"
    --input "${REAL_SRC}"
    --out-root "${SPLIT_ROOT}"
    --split-col cell_type
    --output-name adata_real.h5ad
    --x-chunk-rows "${X_CHUNK_ROWS}"
    --manifest-name split_dense_real_manifest.json
    --values "${CELLTYPE_VALUES[@]}"
  )
  [[ "${FORCE_SPLIT:-0}" == "1" ]] && split_args+=(--overwrite)
  "${PYTHON_BIN}" "${split_args[@]}"
fi

log "real split done; verify outputs"
find "${SPLIT_ROOT}" -maxdepth 2 -type f -name 'adata_real.h5ad' -printf '%s %p\n' | sort -nr
log "If verification looks correct and you need space, run cleanup script with CONFIRM_DELETE=1 DELETE_REAL=1."
