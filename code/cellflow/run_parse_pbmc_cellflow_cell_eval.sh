#!/usr/bin/env bash
set -euo pipefail

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

RUN_DIR="${RUN_DIR:-/data/zyfeng/State/results/cellflow/parse_pbmc/fewshot/pDC/alpha_0.3/seed_42/full_run}"
PRED_PATH="${PRED_PATH:-${RUN_DIR}/adata_pred.h5ad}"
REAL_PATH="${REAL_PATH:-${RUN_DIR}/adata_real.h5ad}"
STATE_ENV="${STATE_ENV:-state_env}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"
CELLTYPE_COL="${CELLTYPE_COL:-cell_type}"
PROFILES="${PROFILES:-minimal de}"
THREADS="${THREADS:-16}"
FORCE_RERUN="${FORCE_RERUN:-0}"
MPLCONFIGDIR="${MPLCONFIGDIR:-/data/zyfeng/CellFlow/tmp/matplotlib_cache}"
NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-/data/zyfeng/CellFlow/tmp/numba_cache}"

mkdir -p "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}"
export MPLCONFIGDIR NUMBA_CACHE_DIR

[[ -f "${PRED_PATH}" ]] || die "Prediction file not found: ${PRED_PATH}"
[[ -f "${REAL_PATH}" ]] || die "Real file not found: ${REAL_PATH}"
[[ -d "${RUN_DIR}" ]] || die "Run directory not found: ${RUN_DIR}"

for profile in ${PROFILES}; do
    OUT_DIR="${RUN_DIR}/cell_eval_${profile}"
    AGG_GLOB="${OUT_DIR}"/*_agg_results.csv

    if [[ "${FORCE_RERUN}" != "1" ]] && compgen -G "${AGG_GLOB}" > /dev/null; then
        log "Skipping profile=${profile}; results already exist in ${OUT_DIR}"
        continue
    fi

    mkdir -p "${OUT_DIR}"
    log "Running cell-eval profile=${profile}"
    conda run -n "${STATE_ENV}" "${CELL_EVAL_BIN}" run \
        --adata-pred "${PRED_PATH}" \
        --adata-real "${REAL_PATH}" \
        --pert-col "${PERT_COL}" \
        --control-pert "${CONTROL_PERT}" \
        --celltype-col "${CELLTYPE_COL}" \
        --profile "${profile}" \
        --num-threads "${THREADS}" \
        --outdir "${OUT_DIR}"

    log "cell-eval ${profile} output: ${OUT_DIR}"
done

log "Finished cell-eval run(s)."
