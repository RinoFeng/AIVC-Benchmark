#!/usr/bin/env bash
set -euo pipefail

# Local-IO Stack Parse-PBMC matched stratified HVG-overlap evaluation.
# donor    reads per-donor source files copied to /data/local_sources_20260818/donor.
# celltype reads already split /data celltype pred/real pairs.
# This avoids repeatedly slicing the huge /data_fast combined h5ad files.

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
MAX_CELLS_PER_STRATUM="${MAX_CELLS_PER_STRATUM:-0}"
MAX_CONTROL_CELLS_PER_STRATUM="${MAX_CONTROL_CELLS_PER_STRATUM:-0}"
MIN_CELLS_PER_STRATUM="${MIN_CELLS_PER_STRATUM:-10}"
SAMPLE_SEED="${SAMPLE_SEED:-42}"
COMPRESSION="${COMPRESSION:-lzf}"

PROFILE="${PROFILE:-full}"
SKIP_METRICS="${SKIP_METRICS:-pearson_edistance,clustering_agreement}"
RUN_STACK_PLUS_DISTRIBUTION="${RUN_STACK_PLUS_DISTRIBUTION:-0}"
MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA:-0}"
MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST:-500}"
MMD_SUBSAMPLE="${MMD_SUBSAMPLE:-500}"
N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS:-64}"
PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY:-0}"

TEMPLATE_ROOT="${TEMPLATE_ROOT:-${ROOT}/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates}"
GENE_LIST_DONOR="${GENE_LIST_DONOR:-${TEMPLATE_ROOT}/donor/pca_eval_genes.txt}"
GENE_LIST_CELLTYPE="${GENE_LIST_CELLTYPE:-${TEMPLATE_ROOT}/celltype/pca_eval_genes.txt}"
VAR_GENE_LIST="${VAR_GENE_LIST:-${TEMPLATE_ROOT}/hvg2000_column_gene_map.tsv}"

DONOR_SOURCE_DIR="${DONOR_SOURCE_DIR:-${ROOT}/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/local_sources_20260818/donor}"
CELLTYPE_SOURCE_DIR="${CELLTYPE_SOURCE_DIR:-${ROOT}/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/stack_generation/eval/split_by_cell_type_for_cell_eval}"
OUT_ROOT="${OUT_ROOT:-${ROOT}/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/matched_stratified_hvg_eval_20260818_local_io}"
LOG_DIR="${LOG_DIR:-${ROOT}/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/stack_matched/logs}"

export PYTHONUNBUFFERED=1
export HDF5_USE_FILE_LOCKING="${HDF5_USE_FILE_LOCKING:-FALSE}"
export TMPDIR="${TMPDIR:-${ROOT}/tmp/stack_matched_hvg_eval_local_io}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"
mkdir -p "${OUT_ROOT}" "${LOG_DIR}" "${TMPDIR}" "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}"

log() { printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"; }
safe_name() { echo "$1" | sed -E 's/[^A-Za-z0-9._-]+/_/g; s/^_+//; s/_+$//'; }

run_sampler_one() {
  local task="$1" context="$2" label="$3" pred_src="$4" real_src="$5" task_out="$6" context_col="$7" strata_cols="$8" gene_list="$9"
  local sample_root="${task_out}/matched_sampled_hvg_pairs"
  local out_pred="${sample_root}/${label}/adata_pred.h5ad"
  local out_real="${sample_root}/${label}/adata_real.h5ad"
  if [[ "${RUN_SAMPLE}" != "1" ]]; then
    log "${task}/${label}: skip sampling by RUN_SAMPLE=0"
    return 0
  fi
  if [[ "${FORCE_SAMPLE}" != "1" && -s "${out_pred}" && -s "${out_real}" ]]; then
    log "${task}/${label}: reuse sampled pair ${sample_root}/${label}"
    return 0
  fi
  local force_arg=()
  [[ "${FORCE_SAMPLE}" == "1" ]] && force_arg=(--force)
  log "${task}/${label}: sample start pred=$(du -h "${pred_src}" | awk '{print $1}') real=$(du -h "${real_src}" | awk '{print $1}')"
  "${PYTHON_BIN}" "${SAMPLER}" \
    --adata-pred "${pred_src}" \
    --adata-real "${real_src}" \
    --out-root "${sample_root}" \
    --context-col "${context_col}" \
    --context-values "${context}" \
    --pert-col "${PERT_COL}" \
    --control-pert "${CONTROL_PERT}" \
    --strata-cols "${strata_cols}" \
    --sampling-mode "${SAMPLING_MODE}" \
    --max-cells-per-stratum "${MAX_CELLS_PER_STRATUM}" \
    --max-control-cells-per-stratum "${MAX_CONTROL_CELLS_PER_STRATUM}" \
    --min-cells-per-stratum "${MIN_CELLS_PER_STRATUM}" \
    --seed "${SAMPLE_SEED}" \
    --gene-list "${gene_list}" \
    --compression "${COMPRESSION}" \
    "${force_arg[@]}"
  log "${task}/${label}: sample done"
}

run_cell_eval_one() {
  local task="$1" context="$2" label="$3" pred="$4" real="$5" task_out="$6" celltype_col="$7"
  local cell_eval_root="${task_out}/cell_eval_full_matched_sampled_hvg"
  local outdir="${cell_eval_root}/${label}"
  local logfile="${LOG_DIR}/${task}.${label}.cell_eval_full.$(date +%Y%m%d_%H%M%S).log"
  if [[ "${RUN_CELL_EVAL}" != "1" ]]; then
    log "${task}/${label}: skip cell-eval by RUN_CELL_EVAL=0"
    return 0
  fi
  if [[ "${FORCE_CELL_EVAL}" != "1" && -d "${outdir}" ]] && { compgen -G "${outdir}/*_pred_de.csv" > /dev/null || [[ -s "${outdir}/pred_de.csv" ]]; }; then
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
  "profile": "${PROFILE}",
  "skip_metrics": "${SKIP_METRICS}",
  "celltype_col": "${celltype_col}",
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
      --celltype-col "${celltype_col}"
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
  local task="$1" label="$2" task_out="$3" merge_regex="$4"
  local ce_dir="${task_out}/cell_eval_full_matched_sampled_hvg/${label}"
  local de_out="${task_out}/cell_eval_plus_matched_sampled_hvg/${label}/de_inputs"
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
  local args=("${PYTHON_BIN}" "${MERGE_DE_SCRIPT}" --cell-eval-dir "${ce_dir}" --outdir "${de_out}")
  [[ -n "${merge_regex}" ]] && args+=(--context-regex "${merge_regex}")
  printf '[%s] [merge command]' "$(date '+%F %T')" > "${merge_log}"
  printf ' %q' "${args[@]}" >> "${merge_log}"
  printf '\n' >> "${merge_log}"
  "${args[@]}" >> "${merge_log}" 2>&1
}

run_plus_one() {
  local task="$1" context="$2" label="$3" pred="$4" real="$5" task_out="$6" gene_list="$7" merge_regex="$8"
  local outdir="${task_out}/cell_eval_plus_matched_sampled_hvg/${label}"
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
  prepare_de_for_plus "${task}" "${label}" "${task_out}" "${merge_regex}"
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
      GENE_LIST="${gene_list}" \
      DE_GENE_LIST="${gene_list}" \
      VAR_GENE_LIST="${VAR_GENE_LIST}" \
      RUN_DELTA=1 \
      RUN_DISTRIBUTION="${RUN_STACK_PLUS_DISTRIBUTION}" \
      RUN_DE_RECOVERY=1 \
      PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY}" \
      MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA}" \
      MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST}" \
      MMD_SUBSAMPLE="${MMD_SUBSAMPLE}" \
      N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS}" \
      bash "${PLUS_WRAPPER}"
    log "${task}/${label}: Cell-Eval+ done"
  } > "${logfile}" 2>&1
}

run_context() {
  local task="$1" context="$2" label="$3" pred_src="$4" real_src="$5" task_out="$6" context_col="$7" strata_cols="$8" celltype_col="$9" gene_list="${10}" merge_regex="${11}"
  [[ -s "${pred_src}" ]] || { log "ERROR missing pred source ${pred_src}"; exit 1; }
  [[ -s "${real_src}" ]] || { log "ERROR missing real source ${real_src}"; exit 1; }
  [[ -s "${gene_list}" ]] || { log "ERROR missing gene list ${gene_list}"; exit 1; }
  run_sampler_one "${task}" "${context}" "${label}" "${pred_src}" "${real_src}" "${task_out}" "${context_col}" "${strata_cols}" "${gene_list}"
  local pred="${task_out}/matched_sampled_hvg_pairs/${label}/adata_pred.h5ad"
  local real="${task_out}/matched_sampled_hvg_pairs/${label}/adata_real.h5ad"
  [[ -s "${pred}" && -s "${real}" ]] || { log "ERROR sampled pair missing for ${task}/${label}"; exit 1; }
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${task}" "${context}" "${label}" "${pred_src}" "${real_src}" "${pred}" "${real}" >> "${MASTER_MANIFEST}.tmp"
  run_cell_eval_one "${task}" "${context}" "${label}" "${pred}" "${real}" "${task_out}" "${celltype_col}"
  run_plus_one "${task}" "${context}" "${label}" "${pred}" "${real}" "${task_out}" "${gene_list}" "${merge_regex}"
}

run_donor_task() {
  local task="donor"
  local task_out="${OUT_ROOT}/donor8_train1_val3_test_zeroshot/seed_42"
  local donors="${DONOR_CONTEXTS:-Donor3 Donor4 Donor6}"
  mkdir -p "${task_out}"
  for donor in ${donors}; do
    run_context "${task}" "${donor}" "${donor}" \
      "${DONOR_SOURCE_DIR}/prediction_${donor}_91cytokines.h5ad" \
      "${DONOR_SOURCE_DIR}/real_${donor}_91cytokines.h5ad" \
      "${task_out}" "donor" "cell_type" "donor" "${GENE_LIST_DONOR}" '^Donor[0-9]+$'
  done
}

run_celltype_task() {
  local task="celltype"
  local task_out="${OUT_ROOT}/celltype13_train1_val4_test_zeroshot/seed_42"
  mkdir -p "${task_out}"
  local contexts="${CELLTYPE_CONTEXT_LABELS:-B_Intermediate_Memory CD4_Memory CD14_Mono pDC}"
  for label in ${contexts}; do
    local context
    case "${label}" in
      B_Intermediate_Memory) context="B Intermediate/Memory" ;;
      CD4_Memory) context="CD4 Memory" ;;
      CD14_Mono) context="CD14 Mono" ;;
      pDC) context="pDC" ;;
      *) context="${label}" ;;
    esac
    run_context "${task}" "${context}" "${label}" \
      "${CELLTYPE_SOURCE_DIR}/${label}/adata_pred.h5ad" \
      "${CELLTYPE_SOURCE_DIR}/${label}/adata_real.h5ad" \
      "${task_out}" "cell_type" "donor" "cell_type" "${GENE_LIST_CELLTYPE}" ''
  done
}

log "Stack matched stratified HVG local-IO evaluation start"
log "tasks=${TASKS} sampling_mode=${SAMPLING_MODE} max_cells_per_stratum=${MAX_CELLS_PER_STRATUM} max_control_cells_per_stratum=${MAX_CONTROL_CELLS_PER_STRATUM} skip_metrics=${SKIP_METRICS:-none} distribution=${RUN_STACK_PLUS_DISTRIBUTION}"
log "donor_source_dir=${DONOR_SOURCE_DIR}"
log "celltype_source_dir=${CELLTYPE_SOURCE_DIR}"
log "out_root=${OUT_ROOT}"
df -h /data /data_fast || true
MASTER_MANIFEST="${OUT_ROOT}/local_io_run_manifest.tsv"
printf 'task\tcontext\tlabel\tpred_source\treal_source\tsampled_pred\tsampled_real\n' > "${MASTER_MANIFEST}.tmp"

for task in ${TASKS}; do
  case "${task}" in
    donor) run_donor_task ;;
    celltype) run_celltype_task ;;
    *) log "ERROR unknown TASK=${task}; expected donor or celltype"; exit 2 ;;
  esac
  log "${task}: all done"
done

mv -f "${MASTER_MANIFEST}.tmp" "${MASTER_MANIFEST}"
log "master_manifest=${MASTER_MANIFEST}"
log "all requested Stack matched stratified HVG local-IO tasks done"
