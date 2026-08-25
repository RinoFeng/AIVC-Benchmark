#!/usr/bin/env bash
set -euo pipefail

# Large-celltype evaluation with decoupled DE and sampled AnnData metrics.
# Goal:
#   - DE CSVs are generated/reused by cell-eval (prefer full/native if available/feasible).
#   - Expensive AnnData metrics are computed on sampled common-HVG pairs.
#   - Cell-Eval+ runs on the same sampled pairs and chosen DE CSVs.
#
# DE_MODE:
#   full_existing_or_sampled  : use existing full DE if present, otherwise sampled DE (default)
#   full_existing_or_compute  : use existing full DE, or compute full DE for Stack split pairs; ST+SE needs ALLOW_STSE_NATIVE_FULL_DE=1
#   sampled                  : compute/use sampled DE only
#
# For ST+SE native full DE on the 351G+351G combined files is intentionally disabled by default.

STATE_ENV="${STATE_ENV:-state_env}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/python}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
SCRIPT_ROOT="${SCRIPT_ROOT:-/data/zyfeng/State/Script}"
PLUS_WRAPPER="${PLUS_WRAPPER:-/data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh}"

TARGETS="${TARGETS:-stack st_se}"
CELLTYPES="${CELLTYPES:-B_Intermediate_Memory CD4_Memory CD14_Mono pDC}"
DE_MODE="${DE_MODE:-full_existing_or_sampled}"
ALLOW_STSE_NATIVE_FULL_DE="${ALLOW_STSE_NATIVE_FULL_DE:-0}"

PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"
THREADS_PER_JOB="${THREADS_PER_JOB:-24}"
PROFILE="${PROFILE:-full}"
SKIP_METRICS="${SKIP_METRICS:-pearson_edistance,clustering_agreement}"
FORCE_SAMPLE="${FORCE_SAMPLE:-0}"
FORCE_DE="${FORCE_DE:-0}"
FORCE_CELL_EVAL="${FORCE_CELL_EVAL:-0}"
FORCE_PLUS="${FORCE_PLUS:-0}"

MAX_CELLS_PER_GROUP="${MAX_CELLS_PER_GROUP:-500}"
MAX_CONTROL_CELLS_PER_CONTEXT="${MAX_CONTROL_CELLS_PER_CONTEXT:-2000}"
MIN_CELLS_PER_GROUP="${MIN_CELLS_PER_GROUP:-20}"
SAMPLE_SEED="${SAMPLE_SEED:-42}"
COMPRESSION="${COMPRESSION:-lzf}"

USE_COMMON_HVG="${USE_COMMON_HVG:-1}"
# auto: Stack sampled pairs may only contain the intersection with the 2000-HVG template,
# so do not force a 2000-feature frozen PCA on Stack unless explicitly requested.
USE_FROZEN_PCA_FOR_STACK_PLUS="${USE_FROZEN_PCA_FOR_STACK_PLUS:-0}"
USE_FROZEN_PCA_FOR_STSE_PLUS="${USE_FROZEN_PCA_FOR_STSE_PLUS:-1}"
# Stack currently has only the overlap with the common HVG template in sampled pairs
# (e.g. 1718/2000 genes for CD4). Skip distribution/PCA by default so Stack keeps
# delta + DE-recovery results without producing non-comparable PCA metrics.
RUN_DISTRIBUTION_FOR_STACK_PLUS="${RUN_DISTRIBUTION_FOR_STACK_PLUS:-0}"
RUN_DISTRIBUTION_FOR_STSE_PLUS="${RUN_DISTRIBUTION_FOR_STSE_PLUS:-1}"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/pca_eval_genes.txt}"
VAR_GENE_LIST="${VAR_GENE_LIST:-/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/matched_se_protein_genes.txt}"

STACK_RUN_DIR="${STACK_RUN_DIR:-/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/stack_generation/eval}"
STACK_SPLIT_ROOT="${STACK_SPLIT_ROOT:-${STACK_RUN_DIR}/split_by_cell_type_for_cell_eval}"
STACK_EXISTING_FULL_DE_ROOT="${STACK_EXISTING_FULL_DE_ROOT:-${STACK_RUN_DIR}/cell_eval_full_by_celltype_split}"
STACK_OUT_ROOT="${STACK_OUT_ROOT:-${STACK_RUN_DIR}/full_de_sampled_metrics_common_hvg_by_celltype}"

STSE_RUN_DIR="${STSE_RUN_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
STSE_PRED="${STSE_PRED:-${STSE_RUN_DIR}/adata_pred.h5ad}"
STSE_REAL="${STSE_REAL:-${STSE_RUN_DIR}/adata_real.h5ad}"
STSE_EXISTING_FULL_DE_ROOT="${STSE_EXISTING_FULL_DE_ROOT:-${STSE_RUN_DIR}/cell_eval_full_by_celltype_split}"
STSE_OUT_ROOT="${STSE_OUT_ROOT:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt/full_de_sampled_metrics_common_hvg_by_celltype}"

LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/stack_celltype/logs/full_de_sampled_metrics_big_celltype}"

export MPLCONFIGDIR="${MPLCONFIGDIR:-/data/zyfeng/State/tmp/matplotlib_cache}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-/data/zyfeng/State/tmp/numba_cache}"
export TMPDIR="${TMPDIR:-/data/zyfeng/State/tmp}"
export HDF5_USE_FILE_LOCKING=FALSE
mkdir -p "${LOG_DIR}" "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}" "${TMPDIR}"

log() { printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"; }

orig_celltype() {
  case "$1" in
    B_Intermediate_Memory) printf 'B Intermediate/Memory' ;;
    CD4_Memory) printf 'CD4 Memory' ;;
    CD14_Mono) printf 'CD14 Mono' ;;
    pDC) printf 'pDC' ;;
    *) printf '%s' "$1" ;;
  esac
}

gene_args=()
plus_gene_env=()
if [[ "${USE_COMMON_HVG}" == "1" ]]; then
  gene_args=(--gene-list "${GENE_LIST}" --var-gene-list "${VAR_GENE_LIST}")
  plus_gene_env=(GENE_LIST="${GENE_LIST}" DE_GENE_LIST="${GENE_LIST}" VAR_GENE_LIST="${VAR_GENE_LIST}")
fi

safe_from_value() {
  "${PYTHON_BIN}" - <<PY
import re
v = ${1@Q}
s = re.sub(r'[^A-Za-z0-9._-]+', '_', v.strip()).strip('_') or 'empty'
print(s)
PY
}

sample_one_pair() {
  local label="$1" pred="$2" real="$3" out_root="$4" context_col="$5" context_value="$6"
  local sample_dir="${out_root}/sampled_pairs/${label}"
  if [[ "${FORCE_SAMPLE}" != "1" && -s "${sample_dir}/adata_pred.h5ad" && -s "${sample_dir}/adata_real.h5ad" && -s "${sample_dir}/sampling_request.json" ]]; then
    log "${label}: reuse sampled pair ${sample_dir}"
    return 0
  fi
  rm -rf "${sample_dir}"
  mkdir -p "${out_root}/sampled_pairs"
  local args=(
    "${SCRIPT_ROOT}/sample_h5ad_pair_for_cell_eval.py"
    --adata-pred "${pred}"
    --adata-real "${real}"
    --out-root "${out_root}/sampled_pairs"
    --pert-col "${PERT_COL}"
    --control-pert "${CONTROL_PERT}"
    --max-cells-per-group "${MAX_CELLS_PER_GROUP}"
    --max-control-cells-per-context "${MAX_CONTROL_CELLS_PER_CONTEXT}"
    --min-cells-per-group "${MIN_CELLS_PER_GROUP}"
    --seed "${SAMPLE_SEED}"
    --compression "${COMPRESSION}"
  )
  args+=("${gene_args[@]}")
  if [[ -n "${context_col}" ]]; then
    args+=(--context-col "${context_col}" --context-values "${context_value}")
  fi
  log "${label}: sample pair start"
  "${PYTHON_BIN}" "${args[@]}"
  if [[ -n "${context_col}" ]]; then
    local generated_safe
    generated_safe="$(safe_from_value "${context_value}")"
    if [[ "${generated_safe}" != "${label}" ]]; then
      rm -rf "${sample_dir}"
      mv "${out_root}/sampled_pairs/${generated_safe}" "${sample_dir}"
    fi
  else
    rm -rf "${sample_dir}"
    mv "${out_root}/sampled_pairs/all" "${sample_dir}"
  fi
  log "${label}: sample pair done -> ${sample_dir}"
}

run_cell_eval_de_only() {
  local label="$1" pred="$2" real="$3" de_dir="$4" mode_note="$5"
  local logfile="${LOG_DIR}/${label}.cell_eval_de_only.$(date +%Y%m%d_%H%M%S).log"
  if [[ "${FORCE_DE}" != "1" && -s "${de_dir}/pred_de.csv" && -s "${de_dir}/real_de.csv" ]]; then
    log "${label}: reuse DE ${de_dir}"
    return 0
  fi
  if [[ "${FORCE_DE}" == "1" ]]; then
    rm -rf "${de_dir}"
  fi
  mkdir -p "${de_dir}"
  cat > "${de_dir}/de_request.json" <<JSON
{
  "celltype_safe": "${label}",
  "de_source": "${mode_note}",
  "adata_pred": "${pred}",
  "adata_real": "${real}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}",
  "threads": "${THREADS_PER_JOB}"
}
JSON
  {
    log "${label}: cell-eval DE-only start (${mode_note})"
    ls -lh "${pred}" "${real}"
    conda run --no-capture-output -n "${STATE_ENV}" "${CELL_EVAL_BIN}" run \
      --adata-pred "${pred}" \
      --adata-real "${real}" \
      --pert-col "${PERT_COL}" \
      --control-pert "${CONTROL_PERT}" \
      --profile de \
      --num-threads "${THREADS_PER_JOB}" \
      --outdir "${de_dir}"
    log "${label}: cell-eval DE-only done"
    find "${de_dir}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
  } > "${logfile}" 2>&1
}

choose_de() {
  local target="$1" label="$2" full_pred="$3" full_real="$4" sample_dir="$5" out_root="$6" existing_full_de_root="$7"
  local existing_dir="${existing_full_de_root}/${label}"
  local computed_full_dir="${out_root}/cell_eval_de_full_native/${label}"
  local sampled_de_dir="${out_root}/cell_eval_de_sampled/${label}"
  CHOSEN_DE_DIR=""
  CHOSEN_DE_SOURCE=""

  if [[ "${DE_MODE}" != "sampled" && -s "${existing_dir}/pred_de.csv" && -s "${existing_dir}/real_de.csv" ]]; then
    CHOSEN_DE_DIR="${existing_dir}"
    CHOSEN_DE_SOURCE="existing_full_native_de"
    log "${target}/${label}: using existing full DE ${CHOSEN_DE_DIR}"
    return 0
  fi

  if [[ "${DE_MODE}" == "full_existing_or_compute" ]]; then
    if [[ "${target}" == "stack" ]]; then
      run_cell_eval_de_only "${label}" "${full_pred}" "${full_real}" "${computed_full_dir}" "cell-eval full/native split pair DE"
      CHOSEN_DE_DIR="${computed_full_dir}"
      CHOSEN_DE_SOURCE="computed_full_native_de"
      return 0
    fi
    if [[ "${target}" == "st_se" && "${ALLOW_STSE_NATIVE_FULL_DE}" == "1" ]]; then
      log "ERROR: ST+SE native full DE from combined h5ad is not implemented safely here; split first or set DE_MODE=sampled."
      return 2
    fi
  fi

  # Bounded-memory fallback: DE on sampled pair.
  run_cell_eval_de_only "${label}" "${sample_dir}/adata_pred.h5ad" "${sample_dir}/adata_real.h5ad" "${sampled_de_dir}" "cell-eval sampled common-HVG DE"
  CHOSEN_DE_DIR="${sampled_de_dir}"
  CHOSEN_DE_SOURCE="sampled_de"
}

run_cell_eval_sampled_with_de() {
  local label="$1" sample_dir="$2" out_root="$3" de_dir="$4" de_source="$5"
  local ce_dir="${out_root}/cell_eval_sampled_metrics_with_${de_source}/${label}"
  local logfile="${LOG_DIR}/${label}.cell_eval_sampled_metrics_with_${de_source}.$(date +%Y%m%d_%H%M%S).log"
  if [[ "${FORCE_CELL_EVAL}" != "1" && -s "${ce_dir}/results.csv" && -s "${ce_dir}/agg_results.csv" ]]; then
    log "${label}: reuse sampled cell-eval metrics ${ce_dir}"
    return 0
  fi
  if [[ "${FORCE_CELL_EVAL}" == "1" ]]; then rm -rf "${ce_dir}"; fi
  mkdir -p "${ce_dir}"
  cat > "${ce_dir}/cell_eval_request.json" <<JSON
{
  "celltype_safe": "${label}",
  "profile": "${PROFILE}",
  "skip_metrics": "${SKIP_METRICS}",
  "de_source": "${de_source}",
  "de_pred": "${de_dir}/pred_de.csv",
  "de_real": "${de_dir}/real_de.csv",
  "ann_data_source": "sampled h5ad",
  "max_cells_per_group": "${MAX_CELLS_PER_GROUP}",
  "max_control_cells_per_context": "${MAX_CONTROL_CELLS_PER_CONTEXT}",
  "use_common_hvg": "${USE_COMMON_HVG}",
  "gene_list": "${GENE_LIST}",
  "adata_pred": "${sample_dir}/adata_pred.h5ad",
  "adata_real": "${sample_dir}/adata_real.h5ad"
}
JSON
  {
    log "${label}: sampled cell-eval metrics start with de_source=${de_source}"
    ls -lh "${sample_dir}/adata_pred.h5ad" "${sample_dir}/adata_real.h5ad" "${de_dir}/pred_de.csv" "${de_dir}/real_de.csv"
    conda run --no-capture-output -n "${STATE_ENV}" "${CELL_EVAL_BIN}" run \
      --adata-pred "${sample_dir}/adata_pred.h5ad" \
      --adata-real "${sample_dir}/adata_real.h5ad" \
      --de-pred "${de_dir}/pred_de.csv" \
      --de-real "${de_dir}/real_de.csv" \
      --pert-col "${PERT_COL}" \
      --control-pert "${CONTROL_PERT}" \
      --profile "${PROFILE}" \
      --skip-metrics "${SKIP_METRICS}" \
      --num-threads "${THREADS_PER_JOB}" \
      --outdir "${ce_dir}"
    log "${label}: sampled cell-eval metrics done"
    find "${ce_dir}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
  } > "${logfile}" 2>&1
}

run_plus_sampled() {
  local target="$1" label="$2" sample_dir="$3" out_root="$4" de_dir="$5" de_source="$6"
  local plus_dir="${out_root}/cell_eval_plus_sampled_with_${de_source}/${label}"
  local logfile="${LOG_DIR}/${label}.cell_eval_plus_sampled_with_${de_source}.$(date +%Y%m%d_%H%M%S).log"
  local plus_run_distribution="${RUN_DISTRIBUTION_FOR_STSE_PLUS}"
  if [[ "${target}" == "stack" ]]; then
    plus_run_distribution="${RUN_DISTRIBUTION_FOR_STACK_PLUS}"
  fi
  local distribution_done=1
  if [[ "${plus_run_distribution}" == "1" && ! -s "${plus_dir}/distribution/cell_eval_plus_distribution_summary.json" ]]; then
    distribution_done=0
  fi
  if [[ "${FORCE_PLUS}" != "1" && -s "${plus_dir}/delta/cell_eval_plus_delta_summary.json" && "${distribution_done}" == "1" && -s "${plus_dir}/de_recovery/cell_eval_plus_de_recovery_summary.json" ]]; then
    log "${label}: reuse Cell-Eval+ ${plus_dir}"
    return 0
  fi
  if [[ "${FORCE_PLUS}" == "1" ]]; then rm -rf "${plus_dir}"; fi
  mkdir -p "${plus_dir}"
  {
    log "${label}: Cell-Eval+ start with de_source=${de_source}"
    local template_env=()
    if [[ "${target}" == "st_se" && "${USE_FROZEN_PCA_FOR_STSE_PLUS}" == "1" ]]; then
      template_env=(PARSE_PBMC_TEMPLATE_TASK="celltype" PARSE_PBMC_ADATA_LAYOUT="split")
    elif [[ "${target}" == "stack" && "${USE_FROZEN_PCA_FOR_STACK_PLUS}" == "1" ]]; then
      template_env=(PARSE_PBMC_TEMPLATE_TASK="celltype" PARSE_PBMC_ADATA_LAYOUT="split")
    else
      # No frozen PCA: distribution script fits PCA on the sampled pair gene space.
      template_env=(PARSE_PBMC_TEMPLATE_TASK="" PARSE_PBMC_ADATA_LAYOUT="split" MMD_GAMMA="0")
    fi
    env \
      ADATA_PRED="${sample_dir}/adata_pred.h5ad" \
      ADATA_REAL="${sample_dir}/adata_real.h5ad" \
      PRED_DE="${de_dir}/pred_de.csv" \
      REAL_DE="${de_dir}/real_de.csv" \
      OUTDIR="${plus_dir}" \
      PERT_COL="${PERT_COL}" \
      CONTROL_PERT="${CONTROL_PERT}" \
      GROUP_COLS="${PERT_COL}" \
      RUN_DISTRIBUTION="${plus_run_distribution}" \
      PRELOAD_X_IN_MEMORY="0" \
      MAX_CELLS_PER_GROUP_DELTA="0" \
      MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP}" \
      MMD_SUBSAMPLE="${MAX_CELLS_PER_GROUP}" \
      N_SLICED_PROJECTIONS="64" \
      "${template_env[@]}" \
      "${plus_gene_env[@]}" \
      bash "${PLUS_WRAPPER}"
    log "${label}: Cell-Eval+ done"
  } > "${logfile}" 2>&1
}

run_label() {
  local target="$1" label="$2"
  local full_pred full_real out_root context_col context_value existing_full_de_root
  case "${target}" in
    stack)
      full_pred="${STACK_SPLIT_ROOT}/${label}/adata_pred.h5ad"
      full_real="${STACK_SPLIT_ROOT}/${label}/adata_real.h5ad"
      out_root="${STACK_OUT_ROOT}"
      existing_full_de_root="${STACK_EXISTING_FULL_DE_ROOT}"
      context_col=""
      context_value=""
      ;;
    st_se)
      full_pred="${STSE_PRED}"
      full_real="${STSE_REAL}"
      out_root="${STSE_OUT_ROOT}"
      existing_full_de_root="${STSE_EXISTING_FULL_DE_ROOT}"
      context_col="cell_type"
      context_value="$(orig_celltype "${label}")"
      ;;
    *) log "ERROR unknown target=${target}"; return 2 ;;
  esac
  [[ -f "${full_pred}" ]] || { log "ERROR missing pred ${target}/${label}: ${full_pred}"; return 1; }
  [[ -f "${full_real}" ]] || { log "ERROR missing real ${target}/${label}: ${full_real}"; return 1; }
  mkdir -p "${out_root}"
  local sample_dir="${out_root}/sampled_pairs/${label}"
  log "${target}/${label}: begin"
  sample_one_pair "${label}" "${full_pred}" "${full_real}" "${out_root}" "${context_col}" "${context_value}"
  choose_de "${target}" "${label}" "${full_pred}" "${full_real}" "${sample_dir}" "${out_root}" "${existing_full_de_root}"
  run_cell_eval_sampled_with_de "${label}" "${sample_dir}" "${out_root}" "${CHOSEN_DE_DIR}" "${CHOSEN_DE_SOURCE}"
  run_plus_sampled "${target}" "${label}" "${sample_dir}" "${out_root}" "${CHOSEN_DE_DIR}" "${CHOSEN_DE_SOURCE}"
  log "${target}/${label}: done"
}

log "big celltype full-DE/sampled-metrics start"
log "targets=${TARGETS} celltypes=${CELLTYPES} de_mode=${DE_MODE}"
log "max_cells_per_group=${MAX_CELLS_PER_GROUP} max_control=${MAX_CONTROL_CELLS_PER_CONTEXT} use_common_hvg=${USE_COMMON_HVG} skip_metrics=${SKIP_METRICS} frozen_pca_stack=${USE_FROZEN_PCA_FOR_STACK_PLUS} frozen_pca_stse=${USE_FROZEN_PCA_FOR_STSE_PLUS} run_distribution_stack=${RUN_DISTRIBUTION_FOR_STACK_PLUS} run_distribution_stse=${RUN_DISTRIBUTION_FOR_STSE_PLUS}"
df -h /data || true

for target in ${TARGETS}; do
  for label in ${CELLTYPES}; do
    run_label "${target}" "${label}"
  done
done
log "all requested tasks done"
