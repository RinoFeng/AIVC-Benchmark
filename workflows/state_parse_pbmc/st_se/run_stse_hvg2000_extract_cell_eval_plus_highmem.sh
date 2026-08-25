#!/usr/bin/env bash
set -euo pipefail

# Extract State ST+SE full-protein prediction/real h5ads into clean 2000-HVG h5ads,
# then run full cell-eval and Cell-Eval+ on the extracted common HVG space.
# Defaults run both donor and celltype. Override with TASKS="donor" or TASKS="celltype".

ROOT="${ROOT:-/data/zyfeng/State}"
STATE_ENV="${STATE_ENV:-state_env}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/python}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/cell-eval}"
EXTRACT_SCRIPT="${EXTRACT_SCRIPT:-${ROOT}/Script/extract_h5ad_to_gene_list_clean.py}"
PLUS_WRAPPER="${PLUS_WRAPPER:-${ROOT}/Script/run_cell_eval_plus_all_for_pair.sh}"
MERGE_DE_SCRIPT="${MERGE_DE_SCRIPT:-${ROOT}/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/merge_context_de_files.py}"

TASKS="${TASKS:-donor celltype}"
THREADS="${THREADS:-48}"
COMPRESSION="${COMPRESSION:-lzf}"
EXTRACT_READ_MODE="${EXTRACT_READ_MODE:-full_x_then_subset}"
EXTRACT_MAX_MEMORY_GB="${EXTRACT_MAX_MEMORY_GB:-800}"
FORCE_EXTRACT="${FORCE_EXTRACT:-0}"
FORCE_CELL_EVAL="${FORCE_CELL_EVAL:-0}"
FORCE_PLUS="${FORCE_PLUS:-0}"
RUN_EXTRACT="${RUN_EXTRACT:-1}"
RUN_CELL_EVAL="${RUN_CELL_EVAL:-1}"
RUN_PLUS="${RUN_PLUS:-1}"

MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA:-0}"
MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST:-500}"
MMD_SUBSAMPLE="${MMD_SUBSAMPLE:-500}"
N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS:-64}"
PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY:-1}"

VAR_GENE_LIST="${VAR_GENE_LIST:-${ROOT}/Parse_PBMC/data/raw_se_protein_gene_space/matched_se_protein_genes.txt}"
TEMPLATE_ROOT="${TEMPLATE_ROOT:-${ROOT}/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates}"

export PYTHONUNBUFFERED=1
export HDF5_USE_FILE_LOCKING="${HDF5_USE_FILE_LOCKING:-FALSE}"
export TMPDIR="${TMPDIR:-${ROOT}/tmp/stse_hvg2000_extract_eval}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

log() { printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"; }

configure_task() {
  local task="$1"
  case "${task}" in
    donor)
      TASK_NAME="donor8_train1_val3_test_zeroshot"
      RUN_TAG="donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k"
      SRC_DIR="/data_fast/zyfeng/State_prediction_adatas_archive_20260806/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt"
      OUT_BASE="${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_hvg2000_clean/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt"
      TEMPLATE_TASK="donor"
      CELLTYPE_COL="donor"
      CONTEXT_REGEX='^Donor[0-9]+$'
      ;;
    celltype)
      TASK_NAME="celltype13_train1_val4_test_zeroshot"
      RUN_TAG="celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k"
      SRC_DIR="/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt"
      OUT_BASE="${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_hvg2000_clean/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt"
      TEMPLATE_TASK="celltype"
      CELLTYPE_COL="cell_type"
      CONTEXT_REGEX=''
      ;;
    *)
      log "ERROR unknown task=${task}; expected donor or celltype"
      return 2
      ;;
  esac
  ADATA_PRED_SRC="${SRC_DIR}/adata_pred.h5ad"
  ADATA_REAL_SRC="${SRC_DIR}/adata_real.h5ad"
  GENE_LIST="${TEMPLATE_ROOT}/${TEMPLATE_TASK}/pca_eval_genes.txt"
  EXTRACT_DIR="${OUT_BASE}/hvg2000_clean_pair"
  ADATA_PRED_HVG="${EXTRACT_DIR}/adata_pred.h5ad"
  ADATA_REAL_HVG="${EXTRACT_DIR}/adata_real.h5ad"
  CELL_EVAL_DIR="${OUT_BASE}/cell_eval_full_hvg2000"
  PLUS_DIR="${OUT_BASE}/cell_eval_plus_hvg2000"
  DE_INPUT_DIR="${PLUS_DIR}/de_inputs"
}

run_extract() {
  local force_arg=()
  [[ "${FORCE_EXTRACT}" == "1" ]] && force_arg=(--force)
  if [[ "${RUN_EXTRACT}" != "1" ]]; then
    log "${task}: skip extract by RUN_EXTRACT=0"
    return 0
  fi
  if [[ "${FORCE_EXTRACT}" != "1" && -s "${ADATA_PRED_HVG}" && -s "${ADATA_REAL_HVG}" ]]; then
    log "${task}: reuse extracted pair ${EXTRACT_DIR}"
    return 0
  fi
  mkdir -p "${EXTRACT_DIR}"
  log "${task}: extract 2000HVG clean pair start"
  "${PYTHON_BIN}" "${EXTRACT_SCRIPT}" \
    --adata-pred "${ADATA_PRED_SRC}" \
    --adata-real "${ADATA_REAL_SRC}" \
    --outdir "${EXTRACT_DIR}" \
    --gene-list "${GENE_LIST}" \
    --var-gene-list "${VAR_GENE_LIST}" \
    --compression "${COMPRESSION}" \
    --read-mode "${EXTRACT_READ_MODE}" \
    --max-memory-gb "${EXTRACT_MAX_MEMORY_GB}" \
    "${force_arg[@]}"
  log "${task}: extract done"
  ls -lh "${ADATA_PRED_HVG}" "${ADATA_REAL_HVG}"
}

run_cell_eval() {
  if [[ "${RUN_CELL_EVAL}" != "1" ]]; then
    log "${task}: skip cell-eval by RUN_CELL_EVAL=0"
    return 0
  fi
  if [[ "${FORCE_CELL_EVAL}" != "1" && -d "${CELL_EVAL_DIR}" ]] && \
     { compgen -G "${CELL_EVAL_DIR}/*_pred_de.csv" > /dev/null || [[ -s "${CELL_EVAL_DIR}/pred_de.csv" ]]; }; then
    log "${task}: reuse cell-eval ${CELL_EVAL_DIR}"
    return 0
  fi
  if [[ "${FORCE_CELL_EVAL}" == "1" && -e "${CELL_EVAL_DIR}" ]]; then
    mv "${CELL_EVAL_DIR}" "${CELL_EVAL_DIR}.backup_$(date +%Y%m%d_%H%M%S)"
  fi
  mkdir -p "${CELL_EVAL_DIR}"
  cat > "${CELL_EVAL_DIR}/cell_eval_request.json" <<JSON
{
  "task": "${task}",
  "model_variant": "State ST+SE HVG2000 clean extracted",
  "adata_pred": "${ADATA_PRED_HVG}",
  "adata_real": "${ADATA_REAL_HVG}",
  "source_adata_pred": "${ADATA_PRED_SRC}",
  "source_adata_real": "${ADATA_REAL_SRC}",
  "gene_list": "${GENE_LIST}",
  "var_gene_list": "${VAR_GENE_LIST}",
  "profile": "full",
  "pert_col": "cytokine",
  "control_pert": "PBS",
  "celltype_col": "${CELLTYPE_COL}",
  "threads": "${THREADS}",
  "tmpdir": "${TMPDIR}"
}
JSON
  log "${task}: cell-eval full HVG2000 start"
  "${CELL_EVAL_BIN}" run \
    --adata-pred "${ADATA_PRED_HVG}" \
    --adata-real "${ADATA_REAL_HVG}" \
    --control-pert PBS \
    --pert-col cytokine \
    --celltype-col "${CELLTYPE_COL}" \
    --profile full \
    --num-threads "${THREADS}" \
    --outdir "${CELL_EVAL_DIR}"
  log "${task}: cell-eval done"
  find "${CELL_EVAL_DIR}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort | tail -40
}

merge_de_for_plus() {
  mkdir -p "${DE_INPUT_DIR}"
  if [[ "${FORCE_PLUS}" != "1" && -s "${DE_INPUT_DIR}/merged_pred_de.csv" && -s "${DE_INPUT_DIR}/merged_real_de.csv" ]]; then
    log "${task}: reuse merged DE ${DE_INPUT_DIR}"
    return 0
  fi
  local args=("${PYTHON_BIN}" "${MERGE_DE_SCRIPT}" --cell-eval-dir "${CELL_EVAL_DIR}" --outdir "${DE_INPUT_DIR}")
  [[ -n "${CONTEXT_REGEX}" ]] && args+=(--context-regex "${CONTEXT_REGEX}")
  log "${task}: merge cell-eval DE for Cell-Eval+"
  local merge_log="${DE_INPUT_DIR}.merge_de.$(date +%Y%m%d_%H%M%S).log"
  printf '[%s] [merge command]' "$(date '+%F %T')" > "${merge_log}"
  printf ' %q' "${args[@]}" >> "${merge_log}"
  printf '\n' >> "${merge_log}"
  "${args[@]}" >> "${merge_log}" 2>&1
}

run_plus() {
  if [[ "${RUN_PLUS}" != "1" ]]; then
    log "${task}: skip Cell-Eval+ by RUN_PLUS=0"
    return 0
  fi
  if [[ "${FORCE_PLUS}" != "1" && -s "${PLUS_DIR}/delta/cell_eval_plus_delta_summary.json" && -s "${PLUS_DIR}/distribution/cell_eval_plus_summary.json" && -s "${PLUS_DIR}/de_recovery/cell_eval_plus_de_recovery_summary.json" ]]; then
    log "${task}: reuse Cell-Eval+ ${PLUS_DIR}"
    return 0
  fi
  if [[ "${FORCE_PLUS}" == "1" && -e "${PLUS_DIR}" ]]; then
    mv "${PLUS_DIR}" "${PLUS_DIR}.backup_$(date +%Y%m%d_%H%M%S)"
  fi
  mkdir -p "${PLUS_DIR}"
  DE_INPUT_DIR="${PLUS_DIR}/de_inputs"
  merge_de_for_plus
  log "${task}: Cell-Eval+ HVG2000 start"
  env \
    ADATA_PRED="${ADATA_PRED_HVG}" \
    ADATA_REAL="${ADATA_REAL_HVG}" \
    PRED_DE="${DE_INPUT_DIR}/merged_pred_de.csv" \
    REAL_DE="${DE_INPUT_DIR}/merged_real_de.csv" \
    OUTDIR="${PLUS_DIR}" \
    PERT_COL="cytokine" \
    CONTROL_PERT="PBS" \
    PARSE_PBMC_TEMPLATE_TASK="${TEMPLATE_TASK}" \
    PARSE_PBMC_ADATA_LAYOUT="full" \
    PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY}" \
    MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA}" \
    MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST}" \
    MMD_SUBSAMPLE="${MMD_SUBSAMPLE}" \
    N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS}" \
    bash "${PLUS_WRAPPER}"
  log "${task}: Cell-Eval+ done"
}

log "ST+SE HVG2000 extract + cell-eval + Cell-Eval+ highmem start"
log "tasks=${TASKS} threads=${THREADS} compression=${COMPRESSION} extract_read_mode=${EXTRACT_READ_MODE} extract_max_memory_gb=${EXTRACT_MAX_MEMORY_GB} preload=${PRELOAD_X_IN_MEMORY} max_dist=${MAX_CELLS_PER_GROUP_DIST}"
df -h /data /data_fast || true

for task in ${TASKS}; do
  configure_task "${task}"
  log "${task}: source pred=${ADATA_PRED_SRC}"
  log "${task}: source real=${ADATA_REAL_SRC}"
  log "${task}: output base=${OUT_BASE}"
  [[ -s "${ADATA_PRED_SRC}" ]] || { log "ERROR missing pred ${ADATA_PRED_SRC}"; exit 1; }
  [[ -s "${ADATA_REAL_SRC}" ]] || { log "ERROR missing real ${ADATA_REAL_SRC}"; exit 1; }
  [[ -s "${GENE_LIST}" ]] || { log "ERROR missing gene list ${GENE_LIST}"; exit 1; }
  [[ -s "${VAR_GENE_LIST}" ]] || { log "ERROR missing var gene list ${VAR_GENE_LIST}"; exit 1; }
  run_extract
  run_cell_eval
  run_plus
  log "${task}: all done"
done

log "all requested ST+SE HVG2000 tasks done"
