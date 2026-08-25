#!/usr/bin/env bash
set -euo pipefail

# Fast sampled cell-eval + Cell-Eval+ for large Stack and State ST+SE Parse-PBMC celltype outputs.
# Workflow per celltype:
#   1) Create sampled pred/real h5ad pair, optionally common 2000 HVG gene subset.
#   2) Run cell-eval on sampled pair. DE is computed by cell-eval on sampled data.
#   3) Run Cell-Eval+ delta/distribution/de_recovery on the sampled pair and sampled DE CSV.
#
# This is intentionally NOT native full-cell full-gene DE. It is a fast, bounded-memory
# benchmark for large files. The output request JSON records this explicitly.

STATE_ENV="${STATE_ENV:-state_env}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/python}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
SCRIPT_ROOT="${SCRIPT_ROOT:-/data/zyfeng/State/Script}"
PLUS_WRAPPER="${PLUS_WRAPPER:-/data/zyfeng/State/Script/run_cell_eval_plus_all_for_pair.sh}"

TARGETS="${TARGETS:-stack st_se}"
CELLTYPES="${CELLTYPES:-B_Intermediate_Memory CD4_Memory CD14_Mono pDC}"

PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"
THREADS_PER_JOB="${THREADS_PER_JOB:-24}"
PROFILE="${PROFILE:-full}"
SKIP_METRICS="${SKIP_METRICS:-pearson_edistance,clustering_agreement}"
FORCE_SAMPLE="${FORCE_SAMPLE:-0}"
FORCE_CELL_EVAL="${FORCE_CELL_EVAL:-0}"
FORCE_PLUS="${FORCE_PLUS:-0}"

# Sampling cap. Control is capped separately because every perturbation metric reuses PBS.
MAX_CELLS_PER_GROUP="${MAX_CELLS_PER_GROUP:-500}"
MAX_CONTROL_CELLS_PER_CONTEXT="${MAX_CONTROL_CELLS_PER_CONTEXT:-2000}"
MIN_CELLS_PER_GROUP="${MIN_CELLS_PER_GROUP:-20}"
SAMPLE_SEED="${SAMPLE_SEED:-42}"
COMPRESSION="${COMPRESSION:-lzf}"

# Common HVG benchmark by default. Set USE_COMMON_HVG=0 for native gene space.
USE_COMMON_HVG="${USE_COMMON_HVG:-1}"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/pca_eval_genes.txt}"
VAR_GENE_LIST="${VAR_GENE_LIST:-/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/matched_se_protein_genes.txt}"

STACK_RUN_DIR="${STACK_RUN_DIR:-/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/stack_generation/eval}"
STACK_SPLIT_ROOT="${STACK_SPLIT_ROOT:-${STACK_RUN_DIR}/split_by_cell_type_for_cell_eval}"
STACK_OUT_ROOT="${STACK_OUT_ROOT:-${STACK_RUN_DIR}/sampled_cell_eval_common_hvg_by_celltype}"

STSE_RUN_DIR="${STSE_RUN_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
STSE_PRED="${STSE_PRED:-${STSE_RUN_DIR}/adata_pred.h5ad}"
STSE_REAL="${STSE_REAL:-${STSE_RUN_DIR}/adata_real.h5ad}"
STSE_OUT_ROOT="${STSE_OUT_ROOT:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt/sampled_cell_eval_common_hvg_by_celltype}"

LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/stack_celltype/logs/sampled_cell_eval_plus_big_celltype}"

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

sample_one_pair() {
  local label="$1"
  local pred="$2"
  local real="$3"
  local out_root="$4"
  local context_col="$5"
  local context_value="$6"
  local sample_dir="${out_root}/sampled_pairs/${label}"
  local marker="${sample_dir}/sampling_request.json"

  if [[ "${FORCE_SAMPLE}" != "1" && -s "${sample_dir}/adata_pred.h5ad" && -s "${sample_dir}/adata_real.h5ad" && -s "${marker}" ]]; then
    log "${label}: skip existing sampled pair ${sample_dir}"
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
  log "${label}: sampling start"
  "${PYTHON_BIN}" "${args[@]}"
  if [[ -n "${context_col}" ]]; then
    local generated_safe
    generated_safe="$(${PYTHON_BIN} - <<PY
import re
v = ${context_value@Q}
s = re.sub(r'[^A-Za-z0-9._-]+', '_', v.strip()).strip('_') or 'empty'
print(s)
PY
)"
    if [[ "${generated_safe}" != "${label}" ]]; then
      rm -rf "${sample_dir}"
      mv "${out_root}/sampled_pairs/${generated_safe}" "${sample_dir}"
    fi
  else
    rm -rf "${sample_dir}"
    mv "${out_root}/sampled_pairs/all" "${sample_dir}"
  fi
  log "${label}: sampling done -> ${sample_dir}"
}

run_cell_eval_sampled() {
  local label="$1"
  local sample_dir="$2"
  local out_root="$3"
  local ce_dir="${out_root}/cell_eval_sampled_full/${label}"
  local logfile="${LOG_DIR}/${label}.cell_eval_sampled_full.$(date +%Y%m%d_%H%M%S).log"

  if [[ "${FORCE_CELL_EVAL}" != "1" && -s "${ce_dir}/results.csv" && -s "${ce_dir}/agg_results.csv" && -s "${ce_dir}/pred_de.csv" && -s "${ce_dir}/real_de.csv" ]]; then
    log "${label}: skip existing sampled cell-eval ${ce_dir}"
    return 0
  fi
  if [[ "${FORCE_CELL_EVAL}" == "1" ]]; then
    rm -rf "${ce_dir}"
  fi
  mkdir -p "${ce_dir}"
  cat > "${ce_dir}/cell_eval_sampled_request.json" <<JSON
{
  "celltype_safe": "${label}",
  "profile": "${PROFILE}",
  "skip_metrics": "${SKIP_METRICS}",
  "de_source": "cell-eval computed on sampled h5ad",
  "sampling_cap_per_perturbation": "${MAX_CELLS_PER_GROUP}",
  "sampling_cap_control": "${MAX_CONTROL_CELLS_PER_CONTEXT}",
  "use_common_hvg": "${USE_COMMON_HVG}",
  "gene_list": "${GENE_LIST}",
  "adata_pred": "${sample_dir}/adata_pred.h5ad",
  "adata_real": "${sample_dir}/adata_real.h5ad"
}
JSON
  {
    log "${label}: sampled cell-eval start"
    ls -lh "${sample_dir}/adata_pred.h5ad" "${sample_dir}/adata_real.h5ad"
    conda run --no-capture-output -n "${STATE_ENV}" "${CELL_EVAL_BIN}" run \
      --adata-pred "${sample_dir}/adata_pred.h5ad" \
      --adata-real "${sample_dir}/adata_real.h5ad" \
      --pert-col "${PERT_COL}" \
      --control-pert "${CONTROL_PERT}" \
      --profile "${PROFILE}" \
      --skip-metrics "${SKIP_METRICS}" \
      --num-threads "${THREADS_PER_JOB}" \
      --outdir "${ce_dir}"
    log "${label}: sampled cell-eval done"
    find "${ce_dir}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
  } > "${logfile}" 2>&1
}

run_plus_sampled() {
  local label="$1"
  local sample_dir="$2"
  local out_root="$3"
  local ce_dir="${out_root}/cell_eval_sampled_full/${label}"
  local plus_dir="${out_root}/cell_eval_plus_sampled/${label}"
  local logfile="${LOG_DIR}/${label}.cell_eval_plus_sampled.$(date +%Y%m%d_%H%M%S).log"
  if [[ "${FORCE_PLUS}" != "1" && -s "${plus_dir}/delta/cell_eval_plus_delta_summary.json" && -s "${plus_dir}/distribution/cell_eval_plus_distribution_summary.json" ]]; then
    log "${label}: skip existing Cell-Eval+ ${plus_dir}"
    return 0
  fi
  if [[ "${FORCE_PLUS}" == "1" ]]; then
    rm -rf "${plus_dir}"
  fi
  mkdir -p "${plus_dir}"
  {
    log "${label}: Cell-Eval+ sampled start"
    env \
      ADATA_PRED="${sample_dir}/adata_pred.h5ad" \
      ADATA_REAL="${sample_dir}/adata_real.h5ad" \
      PRED_DE="${ce_dir}/pred_de.csv" \
      REAL_DE="${ce_dir}/real_de.csv" \
      OUTDIR="${plus_dir}" \
      PERT_COL="${PERT_COL}" \
      CONTROL_PERT="${CONTROL_PERT}" \
      GROUP_COLS="${PERT_COL}" \
      PARSE_PBMC_TEMPLATE_TASK="celltype" \
      PARSE_PBMC_ADATA_LAYOUT="split" \
      PRELOAD_X_IN_MEMORY="0" \
      MAX_CELLS_PER_GROUP_DELTA="0" \
      MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP}" \
      MMD_SUBSAMPLE="${MAX_CELLS_PER_GROUP}" \
      N_SLICED_PROJECTIONS="64" \
      "${plus_gene_env[@]}" \
      bash "${PLUS_WRAPPER}"
    log "${label}: Cell-Eval+ sampled done"
  } > "${logfile}" 2>&1
}

run_label() {
  local target="$1"
  local label="$2"
  local pred real out_root context_col context_value
  case "${target}" in
    stack)
      pred="${STACK_SPLIT_ROOT}/${label}/adata_pred.h5ad"
      real="${STACK_SPLIT_ROOT}/${label}/adata_real.h5ad"
      out_root="${STACK_OUT_ROOT}"
      context_col=""
      context_value=""
      ;;
    st_se)
      pred="${STSE_PRED}"
      real="${STSE_REAL}"
      out_root="${STSE_OUT_ROOT}"
      context_col="cell_type"
      context_value="$(orig_celltype "${label}")"
      ;;
    *)
      log "ERROR unknown target ${target}"; return 2 ;;
  esac
  [[ -f "${pred}" ]] || { log "ERROR ${target}/${label} missing pred: ${pred}"; return 1; }
  [[ -f "${real}" ]] || { log "ERROR ${target}/${label} missing real: ${real}"; return 1; }
  mkdir -p "${out_root}"
  local sample_dir="${out_root}/sampled_pairs/${label}"
  log "${target}/${label}: begin"
  sample_one_pair "${label}" "${pred}" "${real}" "${out_root}" "${context_col}" "${context_value}"
  run_cell_eval_sampled "${label}" "${sample_dir}" "${out_root}"
  run_plus_sampled "${label}" "${sample_dir}" "${out_root}"
  log "${target}/${label}: done"
}

log "sampled Stack/ST+SE celltype cell-eval+ start"
log "targets=${TARGETS} celltypes=${CELLTYPES}"
log "max_cells_per_group=${MAX_CELLS_PER_GROUP} max_control=${MAX_CONTROL_CELLS_PER_CONTEXT} use_common_hvg=${USE_COMMON_HVG} skip_metrics=${SKIP_METRICS}"
df -h /data || true

for target in ${TARGETS}; do
  for label in ${CELLTYPES}; do
    run_label "${target}" "${label}"
  done
done

log "all requested sampled tasks done"
