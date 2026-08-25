#!/usr/bin/env bash
set -euo pipefail

# Re-run Stack Parse-PBMC celltype split cell-eval while skipping high-memory metrics.
# For celltypes with existing DE CSVs, pass --de-pred/--de-real to avoid recomputing DE.
# Intended for B_Intermediate_Memory and CD4_Memory after original full run produced DE but not results.csv.

STATE_ENV="${STATE_ENV:-state_env}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
PROFILE="${PROFILE:-full}"
THREADS_PER_JOB="${THREADS_PER_JOB:-24}"
FORCE_RERUN="${FORCE_RERUN:-0}"
SKIP_METRICS="${SKIP_METRICS:-pearson_edistance,clustering_agreement}"
CELLTYPES="${CELLTYPES:-B_Intermediate_Memory CD4_Memory}"

RUN_DIR="${RUN_DIR:-/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/stack_generation/eval}"
SPLIT_ROOT="${SPLIT_ROOT:-${RUN_DIR}/split_by_cell_type_for_cell_eval}"
PREV_EVAL_ROOT="${PREV_EVAL_ROOT:-${RUN_DIR}/cell_eval_full_by_celltype_split}"
OUT_ROOT="${OUT_ROOT:-${RUN_DIR}/cell_eval_full_skip_highmem_by_celltype_split}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/stack_celltype/logs/cell_eval_split_skip_highmem}"

PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"

MPLCONFIGDIR="${MPLCONFIGDIR:-/data/zyfeng/State/tmp/matplotlib_cache}"
NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-/data/zyfeng/State/tmp/numba_cache}"
TMPDIR="${TMPDIR:-/data/zyfeng/State/tmp}"
export MPLCONFIGDIR NUMBA_CACHE_DIR TMPDIR HDF5_USE_FILE_LOCKING=FALSE

mkdir -p "${OUT_ROOT}" "${LOG_DIR}" "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}" "${TMPDIR}"

log() {
  printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

run_one() {
  local ct="$1"
  local pred="${SPLIT_ROOT}/${ct}/adata_pred.h5ad"
  local real="${SPLIT_ROOT}/${ct}/adata_real.h5ad"
  local prev_de_pred="${PREV_EVAL_ROOT}/${ct}/pred_de.csv"
  local prev_de_real="${PREV_EVAL_ROOT}/${ct}/real_de.csv"
  local outdir="${OUT_ROOT}/${ct}"
  local logfile="${LOG_DIR}/${ct}.cell_eval_${PROFILE}_skip_highmem.$(date +%Y%m%d_%H%M%S).log"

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

  local de_args=()
  local de_mode="recompute_de"
  if [[ -f "${prev_de_pred}" && -f "${prev_de_real}" ]]; then
    de_args=(--de-pred "${prev_de_pred}" --de-real "${prev_de_real}")
    de_mode="reuse_existing_de"
  fi

  cat > "${outdir}/cell_eval_request.json" <<JSON
{
  "task": "Stack celltype zero-shot split skip high-memory metrics",
  "celltype_safe": "${ct}",
  "profile": "${PROFILE}",
  "skip_metrics": "${SKIP_METRICS}",
  "de_mode": "${de_mode}",
  "adata_pred": "${pred}",
  "adata_real": "${real}",
  "de_pred": "${prev_de_pred}",
  "de_real": "${prev_de_real}",
  "outdir": "${outdir}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}",
  "threads": "${THREADS_PER_JOB}",
  "note": "Single-celltype split pair; no --celltype-col is passed. pearson_edistance/clustering_agreement skipped to avoid large pairwise memory."
}
JSON

  {
    log "${ct}: start"
    log "${ct}: pred=${pred}"
    log "${ct}: real=${real}"
    log "${ct}: outdir=${outdir}"
    log "${ct}: profile=${PROFILE} threads=${THREADS_PER_JOB} skip_metrics=${SKIP_METRICS} de_mode=${de_mode}"
    ls -lh "${pred}" "${real}" || true
    if [[ "${de_mode}" == "reuse_existing_de" ]]; then
      ls -lh "${prev_de_pred}" "${prev_de_real}" || true
    fi

    conda run --no-capture-output -n "${STATE_ENV}" "${CELL_EVAL_BIN}" run \
      --adata-pred "${pred}" \
      --adata-real "${real}" \
      "${de_args[@]}" \
      --pert-col "${PERT_COL}" \
      --control-pert "${CONTROL_PERT}" \
      --profile "${PROFILE}" \
      --skip-metrics "${SKIP_METRICS}" \
      --num-threads "${THREADS_PER_JOB}" \
      --outdir "${outdir}"

    log "${ct}: done"
    find "${outdir}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
  } > "${logfile}" 2>&1
}

log "Stack split cell-eval skip-highmem start"
log "split_root=${SPLIT_ROOT}"
log "prev_eval_root=${PREV_EVAL_ROOT}"
log "out_root=${OUT_ROOT}"
log "log_dir=${LOG_DIR}"
log "profile=${PROFILE} threads_per_job=${THREADS_PER_JOB} skip_metrics=${SKIP_METRICS}"
log "celltypes=${CELLTYPES}"
df -h "${RUN_DIR}" || true

for ct in ${CELLTYPES}; do
  log "run ${ct}"
  run_one "${ct}"
  log "finished ${ct}"
done

log "all requested celltypes finished"
find "${OUT_ROOT}" -maxdepth 2 -type f \( -name '*results.csv' -o -name '*agg_results.csv' -o -name '*_de.csv' -o -name 'cell_eval_request.json' \) \
  -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
