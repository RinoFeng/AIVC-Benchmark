#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/State"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/cell-eval}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
export PYTHONPATH="${ROOT}/git_clone/state/src${PYTHONPATH:+:${PYTHONPATH}}"
export PYTHONUNBUFFERED=1
export TMPDIR="${TMPDIR:-${ROOT}/tmp_stse_celltype_fullspace_eval}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

BASE_DIR="${BASE_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
SPLIT_ROOT="${SPLIT_ROOT:-${BASE_DIR}/split_by_cell_type_full_space_for_cell_eval}"
OUT_BASE="${OUT_BASE:-${BASE_DIR}/cell_eval_full_space_by_celltype}"
PLUS_BASE="${PLUS_BASE:-${BASE_DIR}/cell_eval_plus_full_space_by_celltype}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_se/logs/fullspace_celltype_eval}"
mkdir -p "${OUT_BASE}" "${PLUS_BASE}" "${LOG_DIR}"

LABELS=(pDC B_Intermediate_Memory CD14_Mono CD4_Memory)
PROFILE="${PROFILE:-full}"
THREADS="${THREADS:-32}"
PARALLEL_JOBS="${PARALLEL_JOBS:-1}"
RUN_CELL_EVAL="${RUN_CELL_EVAL:-1}"
RUN_PLUS="${RUN_PLUS:-1}"
RUN_PLUS_DELTA="${RUN_PLUS_DELTA:-1}"
RUN_PLUS_DISTRIBUTION="${RUN_PLUS_DISTRIBUTION:-0}"
RUN_PLUS_DE_RECOVERY="${RUN_PLUS_DE_RECOVERY:-1}"
FORCE_CELL_EVAL="${FORCE_CELL_EVAL:-0}"
FORCE_PLUS="${FORCE_PLUS:-0}"
SKIP_METRICS="${SKIP_METRICS:-}"
PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY:-1}"
MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA:-0}"
MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST:-300}"
MMD_SUBSAMPLE="${MMD_SUBSAMPLE:-300}"
N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS:-64}"
MIN_CELLS_PER_GROUP="${MIN_CELLS_PER_GROUP:-20}"
PCA_MODEL_IN="${PCA_MODEL_IN:-}"
MMD_GAMMA="${MMD_GAMMA:-}"
if [[ "${RUN_PLUS_DISTRIBUTION}" == "1" ]]; then
  [[ -s "${PCA_MODEL_IN}" ]] || { echo "[error] RUN_PLUS_DISTRIBUTION=1 requires PCA_MODEL_IN" >&2; exit 1; }
  if [[ -z "${MMD_GAMMA}" ]]; then
    echo "[error] RUN_PLUS_DISTRIBUTION=1 requires MMD_GAMMA" >&2
    exit 1
  fi
fi

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"

log(){ echo "[$(date '+%F %T')] $*"; }

run_one(){
  local label="$1"
  local pair_dir="${SPLIT_ROOT}/${label}"
  local pred="${pair_dir}/adata_pred.h5ad"
  local real="${pair_dir}/adata_real.h5ad"
  local ce_out="${OUT_BASE}/${label}"
  local plus_out="${PLUS_BASE}/${label}"
  local log_file="${LOG_DIR}/${label}.fullspace_cell_eval_plus.$(date +%Y%m%d_%H%M%S).log"
  [[ -s "${pred}" && -s "${real}" ]] || { echo "[error] missing pair for ${label}: ${pair_dir}" >&2; return 1; }
  (
    set -euo pipefail
    log "${label}: start"
    ls -lh "${pred}" "${real}"
    if [[ "${RUN_CELL_EVAL}" == "1" ]]; then
      if [[ -s "${ce_out}/results.csv" && -s "${ce_out}/pred_de.csv" && "${FORCE_CELL_EVAL}" != "1" ]]; then
        log "${label}: skip existing cell-eval ${ce_out}"
      else
        [[ "${FORCE_CELL_EVAL}" == "1" && -d "${ce_out}" ]] && mv "${ce_out}" "${ce_out}.backup_$(date +%Y%m%d_%H%M%S)"
        mkdir -p "${ce_out}"
        cat > "${ce_out}/cell_eval_request.json" <<JSON
{
  "model_variant": "State ST+SE",
  "task": "celltype full-space native split",
  "label": "${label}",
  "adata_pred": "${pred}",
  "adata_real": "${real}",
  "profile": "${PROFILE}",
  "skip_metrics": "${SKIP_METRICS}",
  "gene_space": "native_full_protein",
  "threads": "${THREADS}"
}
JSON
        args=(run --adata-pred "${pred}" --adata-real "${real}" --control-pert PBS --pert-col cytokine --profile "${PROFILE}" --num-threads "${THREADS}" --outdir "${ce_out}")
        [[ -n "${SKIP_METRICS}" ]] && args+=(--skip-metrics "${SKIP_METRICS}")
        log "${label}: cell-eval start"
        "${CELL_EVAL_BIN}" "${args[@]}"
        log "${label}: cell-eval done"
      fi
    fi
    if [[ "${RUN_PLUS}" == "1" ]]; then
      if [[ -s "${plus_out}/de_recovery/cell_eval_plus_de_recovery_metrics.csv" && "${FORCE_PLUS}" != "1" ]]; then
        log "${label}: skip existing Cell-Eval+ ${plus_out}"
      else
        [[ "${FORCE_PLUS}" == "1" && -d "${plus_out}" ]] && mv "${plus_out}" "${plus_out}.backup_$(date +%Y%m%d_%H%M%S)"
        mkdir -p "${plus_out}"
        log "${label}: Cell-Eval+ full-space start"
        ADATA_PRED="${pred}" \
        ADATA_REAL="${real}" \
        OUTDIR="${plus_out}" \
        PERT_COL=cytokine \
        CONTROL_PERT=PBS \
        GROUP_COLS=cytokine \
        CONTROL_GROUP_COLS= \
        GENE_LIST= \
        DE_GENE_LIST= \
        VAR_GENE_LIST= \
        PCA_MODEL_IN="${PCA_MODEL_IN}" \
        MMD_GAMMA="${MMD_GAMMA}" \
        PRED_DE="${ce_out}/pred_de.csv" \
        REAL_DE="${ce_out}/real_de.csv" \
        RUN_DELTA="${RUN_PLUS_DELTA}" \
        RUN_DISTRIBUTION="${RUN_PLUS_DISTRIBUTION}" \
        RUN_DE_RECOVERY="${RUN_PLUS_DE_RECOVERY}" \
        PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY}" \
        MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA}" \
        MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST}" \
        MMD_SUBSAMPLE="${MMD_SUBSAMPLE}" \
        N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS}" \
        MIN_CELLS_PER_GROUP="${MIN_CELLS_PER_GROUP}" \
        bash "${ROOT}/Script/run_cell_eval_plus_all_for_pair.sh"
        log "${label}: Cell-Eval+ done"
      fi
    fi
    # A disabled module does not create its output directory. Do not turn that
    # expected state into a failed job under `set -euo pipefail`.
    local completed_dirs=()
    [[ -d "${ce_out}" ]] && completed_dirs+=("${ce_out}")
    [[ -d "${plus_out}" ]] && completed_dirs+=("${plus_out}")
    if (( ${#completed_dirs[@]} > 0 )); then
      find "${completed_dirs[@]}" -maxdepth 3 -type f \
        -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort | tail -80
    fi
    log "${label}: done"
  ) > "${log_file}" 2>&1
}

log "ST+SE celltype full-space cell-eval + Cell-Eval+"
log "split_root=${SPLIT_ROOT} out_base=${OUT_BASE} plus_base=${PLUS_BASE}"
log "threads=${THREADS} parallel_jobs=${PARALLEL_JOBS} preload_plus=${PRELOAD_X_IN_MEMORY}"
log "Cell-Eval+ modules: delta=${RUN_PLUS_DELTA} distribution=${RUN_PLUS_DISTRIBUTION} de_recovery=${RUN_PLUS_DE_RECOVERY}"
log "Full-space run intentionally leaves GENE_LIST empty. Distribution/PCA is off by default; use common-HVG results for PCA-based distribution comparison."
df -h /data_fast /data || true

active=0
for label in "${LABELS[@]}"; do
  run_one "${label}" &
  active=$((active + 1))
  if (( active >= PARALLEL_JOBS )); then
    wait -n
    active=$((active - 1))
  fi
done
wait
log "all done"
