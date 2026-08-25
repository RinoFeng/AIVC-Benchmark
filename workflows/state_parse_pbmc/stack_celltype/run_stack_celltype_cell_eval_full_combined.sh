#!/usr/bin/env bash
set -euo pipefail

# Stack Parse-PBMC celltype zero-shot full cell-eval on the combined 4-celltype files.
# This intentionally does not split by cell type first; it relies on --celltype-col.

RUN_DIR="${RUN_DIR:-/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/stack_generation/eval}"
STATE_ENV="${STATE_ENV:-state_env}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
PROFILE="${PROFILE:-full}"
THREADS="${THREADS:-8}"
PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"
CELLTYPE_COL="${CELLTYPE_COL:-cell_type}"
OUTDIR="${OUTDIR:-${RUN_DIR}/cell_eval_${PROFILE}_by_celltype_combined}"

MPLCONFIGDIR="${MPLCONFIGDIR:-/data/zyfeng/State/tmp/matplotlib_cache}"
NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-/data/zyfeng/State/tmp/numba_cache}"
TMPDIR="${TMPDIR:-/data/zyfeng/State/tmp}"
export MPLCONFIGDIR NUMBA_CACHE_DIR TMPDIR HDF5_USE_FILE_LOCKING=FALSE
mkdir -p "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}" "${TMPDIR}"

PRED="${PRED:-${RUN_DIR}/prediction_all_4celltypes_91cytokines.h5ad}"
REAL="${REAL:-${RUN_DIR}/real_all_4celltypes_91cytokines.h5ad}"

log() {
  printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

require_complete_file() {
  local path="$1"
  [[ -f "${path}" ]] || { log "ERROR missing file: ${path}"; exit 1; }
  [[ ! -f "${path}.part" ]] || { log "ERROR incomplete copy still exists: ${path}.part"; exit 1; }
  local size
  size=$(stat -c '%s' "${path}")
  [[ "${size}" -gt 0 ]] || { log "ERROR empty file: ${path}"; exit 1; }
}

require_complete_file "${PRED}"
require_complete_file "${REAL}"

if [[ -e "${OUTDIR}" && "${FORCE_RERUN:-0}" == "1" ]]; then
  backup="${OUTDIR}.backup_$(date +%Y%m%d_%H%M%S)"
  log "moving existing outdir to ${backup}"
  mv "${OUTDIR}" "${backup}"
fi
mkdir -p "${OUTDIR}"

cat > "${OUTDIR}/cell_eval_request.json" <<JSON
{
  "task": "Stack celltype zero-shot",
  "grouping": "cell_type",
  "input_mode": "combined_4_celltypes",
  "profile": "${PROFILE}",
  "adata_pred": "${PRED}",
  "adata_real": "${REAL}",
  "outdir": "${OUTDIR}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}",
  "celltype_col": "${CELLTYPE_COL}",
  "threads": "${THREADS}",
  "note": "Stack files appear to use a larger native gene space than CellFlow/ST+HVG; memory can be much higher."
}
JSON

log "cell-eval Stack celltype combined start"
log "run_dir=${RUN_DIR}"
log "outdir=${OUTDIR}"
log "profile=${PROFILE}"
log "threads=${THREADS}"
log "pert_col=${PERT_COL}"
log "celltype_col=${CELLTYPE_COL}"
ls -lh "${PRED}" "${REAL}"

conda run --no-capture-output -n "${STATE_ENV}" "${CELL_EVAL_BIN}" run \
  --adata-pred "${PRED}" \
  --adata-real "${REAL}" \
  --pert-col "${PERT_COL}" \
  --control-pert "${CONTROL_PERT}" \
  --celltype-col "${CELLTYPE_COL}" \
  --profile "${PROFILE}" \
  --num-threads "${THREADS}" \
  --outdir "${OUTDIR}"

log "done: ${OUTDIR}"
find "${OUTDIR}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
