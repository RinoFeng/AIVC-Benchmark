#!/usr/bin/env bash
set -euo pipefail

# Stack Parse-PBMC matched stratified HVG-overlap evaluation.
# The sampler matches pred/real within:
#   donor task    : donor x cytokine x cell_type
#   celltype task : cell_type x cytokine x donor
# It then runs cell-eval full and Cell-Eval+ on the sampled HVG-overlap pairs.

ROOT="${ROOT:-/data/zyfeng/State}"
STATE_ENV="${STATE_ENV:-state_env}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/python}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
SAMPLER="${SAMPLER:-${ROOT}/Script/sample_stack_h5ad_pair_matched_stratified.py}"
PLUS_WRAPPER="${PLUS_WRAPPER:-${ROOT}/Script/run_cell_eval_plus_all_for_pair.sh}"
MERGE_DE_SCRIPT="${MERGE_DE_SCRIPT:-${ROOT}/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/merge_context_de_files.py}"

TASKS="${TASKS:-donor celltype}"
RUN_SAMPLE="${RUN_SAMPLE:-1}"
RUN_CELL_EVAL="${RUN_CELL_EVAL:-1}"
RUN_PLUS="${RUN_PLUS:-1}"
FORCE_SAMPLE="${FORCE_SAMPLE:-0}"
FORCE_CELL_EVAL="${FORCE_CELL_EVAL:-0}"
FORCE_PLUS="${FORCE_PLUS:-0}"

THREADS="${THREADS:-48}"
PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"
SAMPLING_MODE="${SAMPLING_MODE:-real_stratified}"
MAX_CELLS_PER_STRATUM="${MAX_CELLS_PER_STRATUM:-500}"
MAX_CONTROL_CELLS_PER_STRATUM="${MAX_CONTROL_CELLS_PER_STRATUM:-500}"
MIN_CELLS_PER_STRATUM="${MIN_CELLS_PER_STRATUM:-10}"
SAMPLE_SEED="${SAMPLE_SEED:-42}"
COMPRESSION="${COMPRESSION:-lzf}"

# Full cell-eval profile, but skip the two historically high-memory metrics by default.
# Set SKIP_METRICS="" if you explicitly want every cell-eval full metric on sampled pairs.
PROFILE="${PROFILE:-full}"
SKIP_METRICS="${SKIP_METRICS:-pearson_edistance,clustering_agreement}"

# Stack only overlaps part of the common 2000 HVG list. Distribution/PCA is off by default
# because frozen 2000-HVG PCA is not applicable to a 1718-ish-gene overlap space.
RUN_STACK_PLUS_DISTRIBUTION="${RUN_STACK_PLUS_DISTRIBUTION:-0}"
MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST:-500}"
MMD_SUBSAMPLE="${MMD_SUBSAMPLE:-500}"
N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS:-64}"
PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY:-0}"

TEMPLATE_ROOT="${TEMPLATE_ROOT:-${ROOT}/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates}"
GENE_LIST_DONOR="${GENE_LIST_DONOR:-${TEMPLATE_ROOT}/donor/pca_eval_genes.txt}"
GENE_LIST_CELLTYPE="${GENE_LIST_CELLTYPE:-${TEMPLATE_ROOT}/celltype/pca_eval_genes.txt}"

STACK_DONOR_PRED="${STACK_DONOR_PRED:-/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval/prediction_all_3donors_91cytokines.h5ad}"
STACK_DONOR_REAL="${STACK_DONOR_REAL:-/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval/real_all_3donors_91cytokines.h5ad}"
STACK_CELLTYPE_PRED="${STACK_CELLTYPE_PRED:-/data_fast/xue_li4/stack_model/stack_parse_pbmc_celltype_fine_tuning/generation/eval/prediction_all_4celltypes_91cytokines.h5ad}"
STACK_CELLTYPE_REAL="${STACK_CELLTYPE_REAL:-/data_fast/xue_li4/stack_model/stack_parse_pbmc_celltype_fine_tuning/generation/eval/real_all_4celltypes_91cytokines.h5ad}"

OUT_ROOT="${OUT_ROOT:-${ROOT}/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/matched_stratified_hvg_eval_20260818}"
LOG_DIR="${LOG_DIR:-${ROOT}/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/stack_matched/logs}"

export PYTHONUNBUFFERED=1
export HDF5_USE_FILE_LOCKING="${HDF5_USE_FILE_LOCKING:-FALSE}"
export TMPDIR="${TMPDIR:-${ROOT}/tmp/stack_matched_hvg_eval}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"
mkdir -p "${OUT_ROOT}" "${LOG_DIR}" "${TMPDIR}" "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}"

log() { printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"; }

configure_task() {
  local task="$1"
  case "${task}" in
    donor)
      TASK_NAME="donor8_train1_val3_test_zeroshot"
      TASK_OUT="${OUT_ROOT}/${TASK_NAME}/seed_42"
      ADATA_PRED="${STACK_DONOR_PRED}"
      ADATA_REAL="${STACK_DONOR_REAL}"
      CONTEXT_COL="donor"
      CONTEXT_VALUES="${DONOR_CONTEXT_VALUES:-Donor3,Donor4,Donor6}"
      STRATA_COLS="cell_type"
      CELLTYPE_COL="donor"
      GENE_LIST="${GENE_LIST_DONOR}"
      MERGE_CONTEXT_REGEX='^Donor[0-9]+$'
      ;;
    celltype)
      TASK_NAME="celltype13_train1_val4_test_zeroshot"
      TASK_OUT="${OUT_ROOT}/${TASK_NAME}/seed_42"
      ADATA_PRED="${STACK_CELLTYPE_PRED}"
      ADATA_REAL="${STACK_CELLTYPE_REAL}"
      CONTEXT_COL="cell_type"
      CONTEXT_VALUES="${CELLTYPE_CONTEXT_VALUES:-B Intermediate/Memory,CD4 Memory,CD14 Mono,pDC}"
      STRATA_COLS="donor"
      CELLTYPE_COL="cell_type"
      GENE_LIST="${GENE_LIST_CELLTYPE}"
      MERGE_CONTEXT_REGEX=''
      ;;
    *)
      log "ERROR unknown TASK=${task}; expected donor or celltype"
      return 2
      ;;
  esac
  SAMPLE_ROOT="${TASK_OUT}/matched_sampled_hvg_pairs"
  CELL_EVAL_ROOT="${TASK_OUT}/cell_eval_full_matched_sampled_hvg"
  PLUS_ROOT="${TASK_OUT}/cell_eval_plus_matched_sampled_hvg"
}

run_sampling() {
  if [[ "${RUN_SAMPLE}" != "1" ]]; then
    log "${task}: skip sampling by RUN_SAMPLE=0"
    return 0
  fi
  local force_arg=()
  [[ "${FORCE_SAMPLE}" == "1" ]] && force_arg=(--force)
  log "${task}: matched stratified sampling + HVG-overlap extraction start"
  "${PYTHON_BIN}" "${SAMPLER}" \
    --adata-pred "${ADATA_PRED}" \
    --adata-real "${ADATA_REAL}" \
    --out-root "${SAMPLE_ROOT}" \
    --context-col "${CONTEXT_COL}" \
    --context-values "${CONTEXT_VALUES}" \
    --pert-col "${PERT_COL}" \
    --control-pert "${CONTROL_PERT}" \
    --strata-cols "${STRATA_COLS}" \
    --sampling-mode "${SAMPLING_MODE}" \
    --max-cells-per-stratum "${MAX_CELLS_PER_STRATUM}" \
    --max-control-cells-per-stratum "${MAX_CONTROL_CELLS_PER_STRATUM}" \
    --min-cells-per-stratum "${MIN_CELLS_PER_STRATUM}" \
    --seed "${SAMPLE_SEED}" \
    --gene-list "${GENE_LIST}" \
    --compression "${COMPRESSION}" \
    "${force_arg[@]}"
  log "${task}: sampling done"
}

run_cell_eval_one() {
  local context="$1" label="$2" pred="$3" real="$4"
  local outdir="${CELL_EVAL_ROOT}/${label}"
  local logfile="${LOG_DIR}/${task}.${label}.cell_eval_full.$(date +%Y%m%d_%H%M%S).log"
  if [[ "${RUN_CELL_EVAL}" != "1" ]]; then
    log "${task}/${label}: skip cell-eval by RUN_CELL_EVAL=0"
    return 0
  fi
  if [[ "${FORCE_CELL_EVAL}" != "1" && -d "${outdir}" ]] && \
     { compgen -G "${outdir}/*_pred_de.csv" > /dev/null || [[ -s "${outdir}/pred_de.csv" ]]; }; then
    log "${task}/${label}: reuse cell-eval ${outdir}"
    return 0
  fi
  if [[ "${FORCE_CELL_EVAL}" == "1" && -e "${outdir}" ]]; then
    mv "${outdir}" "${outdir}.backup_$(date +%Y%m%d_%H%M%S)"
  fi
  mkdir -p "${outdir}"
  cat > "${outdir}/cell_eval_request.json" <<JSON
{
  "task": "${task}",
  "context": "${context}",
  "context_safe": "${label}",
  "adata_pred": "${pred}",
  "adata_real": "${real}",
  "sampling_mode": "${SAMPLING_MODE}",
  "strata_cols": "${STRATA_COLS}",
  "gene_list": "${GENE_LIST}",
  "profile": "${PROFILE}",
  "skip_metrics": "${SKIP_METRICS}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}",
  "celltype_col": "${CELLTYPE_COL}",
  "threads": "${THREADS}"
}
JSON
  {
    log "${task}/${label}: cell-eval ${PROFILE} start"
    ls -lh "${pred}" "${real}"
    args=(
      run
      --adata-pred "${pred}"
      --adata-real "${real}"
      --pert-col "${PERT_COL}"
      --control-pert "${CONTROL_PERT}"
      --celltype-col "${CELLTYPE_COL}"
      --profile "${PROFILE}"
      --num-threads "${THREADS}"
      --outdir "${outdir}"
    )
    [[ -n "${SKIP_METRICS}" ]] && args+=(--skip-metrics "${SKIP_METRICS}")
    conda run --no-capture-output -n "${STATE_ENV}" "${CELL_EVAL_BIN}" "${args[@]}"
    log "${task}/${label}: cell-eval done"
    find "${outdir}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
  } > "${logfile}" 2>&1
}

prepare_de_for_plus() {
  local label="$1"
  local ce_dir="${CELL_EVAL_ROOT}/${label}"
  local de_out="${PLUS_ROOT}/${label}/de_inputs"
  mkdir -p "${de_out}"
  if [[ -s "${ce_dir}/pred_de.csv" && -s "${ce_dir}/real_de.csv" ]]; then
    ln -sf "${ce_dir}/pred_de.csv" "${de_out}/merged_pred_de.csv"
    ln -sf "${ce_dir}/real_de.csv" "${de_out}/merged_real_de.csv"
    return 0
  fi
  if [[ -s "${de_out}/merged_pred_de.csv" && -s "${de_out}/merged_real_de.csv" && "${FORCE_PLUS}" != "1" ]]; then
    return 0
  fi
  local merge_log="${de_out}.merge_de.$(date +%Y%m%d_%H%M%S).log"
  args=("${PYTHON_BIN}" "${MERGE_DE_SCRIPT}" --cell-eval-dir "${ce_dir}" --outdir "${de_out}")
  [[ -n "${MERGE_CONTEXT_REGEX}" ]] && args+=(--context-regex "${MERGE_CONTEXT_REGEX}")
  printf '[%s] [merge command]' "$(date '+%F %T')" > "${merge_log}"
  printf ' %q' "${args[@]}" >> "${merge_log}"
  printf '\n' >> "${merge_log}"
  "${args[@]}" >> "${merge_log}" 2>&1
}

run_plus_one() {
  local context="$1" label="$2" pred="$3" real="$4"
  local outdir="${PLUS_ROOT}/${label}"
  local logfile="${LOG_DIR}/${task}.${label}.cell_eval_plus.$(date +%Y%m%d_%H%M%S).log"
  if [[ "${RUN_PLUS}" != "1" ]]; then
    log "${task}/${label}: skip Cell-Eval+ by RUN_PLUS=0"
    return 0
  fi
  if [[ "${FORCE_PLUS}" != "1" && -s "${outdir}/delta/cell_eval_plus_delta_summary.json" && -s "${outdir}/de_recovery/cell_eval_plus_de_recovery_summary.json" ]]; then
    log "${task}/${label}: reuse Cell-Eval+ ${outdir}"
    return 0
  fi
  if [[ "${FORCE_PLUS}" == "1" && -e "${outdir}" ]]; then
    mv "${outdir}" "${outdir}.backup_$(date +%Y%m%d_%H%M%S)"
  fi
  mkdir -p "${outdir}"
  prepare_de_for_plus "${label}"
  {
    log "${task}/${label}: Cell-Eval+ start distribution=${RUN_STACK_PLUS_DISTRIBUTION}"
    env \
      ADATA_PRED="${pred}" \
      ADATA_REAL="${real}" \
      PRED_DE="${outdir}/de_inputs/merged_pred_de.csv" \
      REAL_DE="${outdir}/de_inputs/merged_real_de.csv" \
      OUTDIR="${outdir}" \
      PERT_COL="${PERT_COL}" \
      CONTROL_PERT="${CONTROL_PERT}" \
      GROUP_COLS="${PERT_COL}" \
      CONTROL_GROUP_COLS="" \
      RUN_DELTA=1 \
      RUN_DISTRIBUTION="${RUN_STACK_PLUS_DISTRIBUTION}" \
      RUN_DE_RECOVERY=1 \
      PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY}" \
      MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST}" \
      MMD_SUBSAMPLE="${MMD_SUBSAMPLE}" \
      N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS}" \
      bash "${PLUS_WRAPPER}"
    log "${task}/${label}: Cell-Eval+ done"
  } > "${logfile}" 2>&1
}

run_task_outputs() {
  local manifest="${SAMPLE_ROOT}/sampled_pairs.tsv"
  [[ -s "${manifest}" ]] || { log "ERROR missing manifest ${manifest}"; exit 1; }
  tail -n +2 "${manifest}" | while IFS=$'\t' read -r context context_safe pred real n_obs_pred n_obs_real n_vars reused rest; do
    [[ -n "${context_safe}" ]] || continue
    log "${task}/${context_safe}: pred=${pred} real=${real} n_vars=${n_vars}"
    run_cell_eval_one "${context}" "${context_safe}" "${pred}" "${real}"
    run_plus_one "${context}" "${context_safe}" "${pred}" "${real}"
  done
}

log "Stack matched stratified HVG evaluation start"
log "tasks=${TASKS} sampling_mode=${SAMPLING_MODE} max_cells_per_stratum=${MAX_CELLS_PER_STRATUM} max_control_cells_per_stratum=${MAX_CONTROL_CELLS_PER_STRATUM} skip_metrics=${SKIP_METRICS:-none}"
df -h /data /data_fast || true

for task in ${TASKS}; do
  configure_task "${task}"
  log "${task}: source pred=${ADATA_PRED}"
  log "${task}: source real=${ADATA_REAL}"
  log "${task}: output=${TASK_OUT}"
  [[ -s "${ADATA_PRED}" ]] || { log "ERROR missing pred ${ADATA_PRED}"; exit 1; }
  [[ -s "${ADATA_REAL}" ]] || { log "ERROR missing real ${ADATA_REAL}"; exit 1; }
  [[ -s "${GENE_LIST}" ]] || { log "ERROR missing gene list ${GENE_LIST}"; exit 1; }
  run_sampling
  run_task_outputs
  log "${task}: all done"
done

log "all requested Stack matched stratified HVG tasks done"
