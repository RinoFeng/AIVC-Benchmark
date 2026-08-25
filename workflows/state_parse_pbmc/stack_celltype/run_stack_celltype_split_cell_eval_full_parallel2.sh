#!/usr/bin/env bash
set -euo pipefail

# Run full cell-eval for Stack Parse-PBMC celltype split pairs.
# Starts two fixed lanes concurrently:
# lane1: pDC -> CD4_Memory
# lane2: B_Intermediate_Memory -> CD14_Mono

STATE_ENV="${STATE_ENV:-state_env}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
PROFILE="${PROFILE:-full}"
THREADS_PER_JOB="${THREADS_PER_JOB:-16}"
MAX_PARALLEL="${MAX_PARALLEL:-2}"
FORCE_RERUN="${FORCE_RERUN:-0}"

RUN_DIR="${RUN_DIR:-/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/stack_generation/eval}"
SPLIT_ROOT="${SPLIT_ROOT:-${RUN_DIR}/split_by_cell_type_for_cell_eval}"
OUT_ROOT="${OUT_ROOT:-${RUN_DIR}/cell_eval_${PROFILE}_by_celltype_split}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/stack_celltype/logs/cell_eval_split_parallel2}"

PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"

MPLCONFIGDIR="${MPLCONFIGDIR:-/data/zyfeng/State/tmp/matplotlib_cache}"
NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-/data/zyfeng/State/tmp/numba_cache}"
TMPDIR="${TMPDIR:-/data/zyfeng/State/tmp}"
export MPLCONFIGDIR NUMBA_CACHE_DIR TMPDIR HDF5_USE_FILE_LOCKING=FALSE

mkdir -p "${OUT_ROOT}" "${LOG_DIR}" "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}" "${TMPDIR}"

LANE1=(
  "pDC"
  "CD4_Memory"
)

LANE2=(
  "B_Intermediate_Memory"
  "CD14_Mono"
)

log() {
  printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

run_one() {
  local ct="$1"
  local pred="${SPLIT_ROOT}/${ct}/adata_pred.h5ad"
  local real="${SPLIT_ROOT}/${ct}/adata_real.h5ad"
  local outdir="${OUT_ROOT}/${ct}"
  local logfile="${LOG_DIR}/${ct}.cell_eval_${PROFILE}.$(date +%Y%m%d_%H%M%S).log"

  [[ -f "${pred}" ]] || { log "ERROR missing pred for ${ct}: ${pred}"; return 1; }
  [[ -f "${real}" ]] || { log "ERROR missing real for ${ct}: ${real}"; return 1; }

  if [[ -e "${outdir}" && "${FORCE_RERUN}" == "1" ]]; then
    local backup="${outdir}.backup_$(date +%Y%m%d_%H%M%S)"
    log "${ct}: moving existing outdir to ${backup}"
    mv "${outdir}" "${backup}"
  fi
  mkdir -p "${outdir}"

  if [[ "${FORCE_RERUN}" != "1" && -f "${outdir}/results.csv" && -f "${outdir}/agg_results.csv" ]]; then
    log "${ct}: skip existing complete results at ${outdir}"
    return 0
  fi

  cat > "${outdir}/cell_eval_request.json" <<JSON
{
  "task": "Stack celltype zero-shot split",
  "celltype_safe": "${ct}",
  "profile": "${PROFILE}",
  "adata_pred": "${pred}",
  "adata_real": "${real}",
  "outdir": "${outdir}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}",
  "threads": "${THREADS_PER_JOB}",
  "note": "Single-celltype split pair; no --celltype-col is passed."
}
JSON

  {
    log "${ct}: start"
    log "${ct}: pred=${pred}"
    log "${ct}: real=${real}"
    log "${ct}: outdir=${outdir}"
    log "${ct}: profile=${PROFILE} threads=${THREADS_PER_JOB}"
    ls -lh "${pred}" "${real}"

    conda run --no-capture-output -n "${STATE_ENV}" "${CELL_EVAL_BIN}" run \
      --adata-pred "${pred}" \
      --adata-real "${real}" \
      --pert-col "${PERT_COL}" \
      --control-pert "${CONTROL_PERT}" \
      --profile "${PROFILE}" \
      --num-threads "${THREADS_PER_JOB}" \
      --outdir "${outdir}"

    log "${ct}: done"
    find "${outdir}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
  } > "${logfile}" 2>&1
}

run_lane() {
  local lane_name="$1"
  shift
  log "${lane_name}: start sequence: $*"
  local ct
  for ct in "$@"; do
    log "${lane_name}: run ${ct}"
    run_one "${ct}"
    log "${lane_name}: finished ${ct}"
  done
  log "${lane_name}: done"
}

log "Stack split cell-eval parallel start"
log "split_root=${SPLIT_ROOT}"
log "out_root=${OUT_ROOT}"
log "log_dir=${LOG_DIR}"
log "profile=${PROFILE}"
log "threads_per_job=${THREADS_PER_JOB}"
log "max_parallel=${MAX_PARALLEL} (fixed lanes; value kept for metadata)"
log "lane1=${LANE1[*]}"
log "lane2=${LANE2[*]}"
df -h "${RUN_DIR}" || true

log "launch lane1 and lane2"
run_lane "lane1" "${LANE1[@]}" &
pid1=$!
run_lane "lane2" "${LANE2[@]}" &
pid2=$!

log "lanes launched; waiting pid1=${pid1} pid2=${pid2}"
wait
log "all lanes finished"

log "summary files"
find "${OUT_ROOT}" -maxdepth 2 -type f \( -name '*results.csv' -o -name '*agg_results.csv' -o -name '*_de.csv' -o -name 'cell_eval_request.json' \) \
  -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
