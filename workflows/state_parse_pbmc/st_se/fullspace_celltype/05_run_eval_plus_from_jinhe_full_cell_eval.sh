#!/usr/bin/env bash
set -euo pipefail

# Reuse the completed external Cell-Eval full DE files and calculate the
# missing ST+SE celltype native/full-protein Cell-Eval+ metrics.
#
# This intentionally skips PCA/distribution. The existing frozen PCA is for
# common 2000HVG and must not be applied to the 18,308-gene native space.

ROOT="/data/zyfeng/State"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_ROOT="${SCRIPT_ROOT:-${ROOT}/Script}"

PAIR_ROOT="${PAIR_ROOT:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt/split_by_cell_type_full_space_for_cell_eval}"
CELL_EVAL_ROOT="${CELL_EVAL_ROOT:-/data_fast/jin_he/projects/celleval/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k}"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_full_protein_native/celltype/cell_eval_plus_by_celltype}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_se/logs/fullspace_celltype_eval_plus}"
VAR_GENE_LIST="${VAR_GENE_LIST:-/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/matched_se_protein_genes.txt}"

# Internal directory labels have no spaces. Override LABELS to test/resume a subset.
LABELS="${LABELS:-pDC B_Intermediate_Memory CD14_Mono CD4_Memory}"
RUN_DE_RECOVERY="${RUN_DE_RECOVERY:-1}"
RUN_DELTA="${RUN_DELTA:-1}"
FORCE_DE_RECOVERY="${FORCE_DE_RECOVERY:-0}"
FORCE_DELTA="${FORCE_DELTA:-0}"
MIN_CELLS_PER_GROUP="${MIN_CELLS_PER_GROUP:-20}"
MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA:-5000}"
PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY:-0}"
TOP_KS="${TOP_KS:-50,100,200,500}"
FDR_THRESHOLD="${FDR_THRESHOLD:-0.05}"
MIN_ABS_LOGFC="${MIN_ABS_LOGFC:-0.0}"
SEED="${SEED:-42}"

export PYTHONUNBUFFERED=1
export TMPDIR="${TMPDIR:-${ROOT}/tmp_stse_native_celltype_plus}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${OUT_ROOT}" "${LOG_DIR}" "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

log() { echo "[$(date '+%F %T')] $*"; }

display_label() {
  case "$1" in
    pDC) printf '%s' 'pDC' ;;
    B_Intermediate_Memory) printf '%s' 'B Intermediate-Memory' ;;
    CD14_Mono) printf '%s' 'CD14 Mono' ;;
    CD4_Memory) printf '%s' 'CD4 Memory' ;;
    *) echo "Unknown label: $1" >&2; return 2 ;;
  esac
}

preflight() {
  [[ -s "${VAR_GENE_LIST}" ]] || { echo "Missing gene map: ${VAR_GENE_LIST}" >&2; exit 2; }
  local n_genes
  n_genes="$(${PYTHON_BIN} -c 'from pathlib import Path; import sys; t=Path(sys.argv[1]).read_text().replace("\\n", "\n").replace("\r", "\n"); print(sum(bool(x.strip()) for x in t.splitlines()))' "${VAR_GENE_LIST}")"
  [[ "${n_genes}" == "18308" ]] || { echo "Expected 18308 native genes, got ${n_genes}" >&2; exit 2; }
  for label in ${LABELS}; do
    local display pair pred real pred_de real_de
    display="$(display_label "${label}")"
    pair="${PAIR_ROOT}/${label}"
    pred="${pair}/adata_pred.h5ad"
    real="${pair}/adata_real.h5ad"
    pred_de="${CELL_EVAL_ROOT}/${display}_pred_de.csv"
    real_de="${CELL_EVAL_ROOT}/${display}_real_de.csv"
    for required in "${pred}" "${real}" "${pred_de}" "${real_de}" "${CELL_EVAL_ROOT}/${display}_results.csv"; do
      [[ -s "${required}" ]] || { echo "Missing input: ${required}" >&2; exit 2; }
    done
  done
  log "preflight complete: native_genes=${n_genes}; labels=${LABELS}"
}

run_de_one() {
  local label="$1" display out pred_de real_de done_file
  display="$(display_label "${label}")"
  out="${OUT_ROOT}/${label}/de_recovery"
  pred_de="${CELL_EVAL_ROOT}/${display}_pred_de.csv"
  real_de="${CELL_EVAL_ROOT}/${display}_real_de.csv"
  done_file="${out}/cell_eval_plus_de_recovery_metrics.csv"
  if [[ -s "${done_file}" && "${FORCE_DE_RECOVERY}" != "1" ]]; then
    log "${label}: skip existing DE recovery"
    return
  fi
  if [[ "${FORCE_DE_RECOVERY}" == "1" && -d "${out}" ]]; then
    mv "${out}" "${out}.backup_$(date +%Y%m%d_%H%M%S)"
  fi
  mkdir -p "${out}"
  log "${label}: DE recovery start (reusing full Cell-Eval DE CSV)"
  "${PYTHON_BIN}" "${SCRIPT_ROOT}/compute_cell_eval_plus_de_recovery_metrics.py" \
    --pred-de "${pred_de}" \
    --real-de "${real_de}" \
    --outdir "${out}" \
    --fdr-threshold "${FDR_THRESHOLD}" \
    --min-abs-logfc "${MIN_ABS_LOGFC}" \
    --top-ks "${TOP_KS}" \
    --gene-list "${VAR_GENE_LIST}" \
    --var-gene-list "${VAR_GENE_LIST}"
  log "${label}: DE recovery done"
}

run_delta_one() {
  local label="$1" out pair pred real done_file
  out="${OUT_ROOT}/${label}/delta"
  pair="${PAIR_ROOT}/${label}"
  pred="${pair}/adata_pred.h5ad"
  real="${pair}/adata_real.h5ad"
  done_file="${out}/cell_eval_plus_delta_metrics.csv"
  if [[ -s "${done_file}" && "${FORCE_DELTA}" != "1" ]]; then
    log "${label}: skip existing delta"
    return
  fi
  if [[ "${FORCE_DELTA}" == "1" && -d "${out}" ]]; then
    mv "${out}" "${out}.backup_$(date +%Y%m%d_%H%M%S)"
  fi
  mkdir -p "${out}"
  local preload_arg=()
  [[ "${PRELOAD_X_IN_MEMORY}" == "1" ]] && preload_arg+=(--preload-x-in-memory)
  log "${label}: delta start; max_cells_per_group=${MAX_CELLS_PER_GROUP_DELTA}; preload=${PRELOAD_X_IN_MEMORY}"
  "${PYTHON_BIN}" "${SCRIPT_ROOT}/compute_cell_eval_plus_delta_metrics.py" \
    --adata-pred "${pred}" \
    --adata-real "${real}" \
    --outdir "${out}" \
    --pert-col cytokine \
    --control-pert PBS \
    --group-cols cytokine \
    --min-cells-per-group "${MIN_CELLS_PER_GROUP}" \
    --max-cells-per-group "${MAX_CELLS_PER_GROUP_DELTA}" \
    --gene-list "${VAR_GENE_LIST}" \
    --var-gene-list "${VAR_GENE_LIST}" \
    --seed "${SEED}" \
    "${preload_arg[@]}"
  log "${label}: delta done"
}

write_manifest() {
  cat > "${OUT_ROOT}/run_manifest.json" <<JSON
{
  "model": "ST+SE",
  "task": "celltype",
  "gene_space": "native_full_protein_18308",
  "pair_root": "${PAIR_ROOT}",
  "cell_eval_root": "${CELL_EVAL_ROOT}",
  "gene_list": "${VAR_GENE_LIST}",
  "labels": "${LABELS}",
  "delta_max_cells_per_group": "${MAX_CELLS_PER_GROUP_DELTA}",
  "preload_x_in_memory": "${PRELOAD_X_IN_MEMORY}",
  "distribution_metrics": "not_run_no_frozen_native_pca",
  "de_source": "completed_full_cell_eval_csv"
}
JSON
}

preflight
write_manifest
log "ST+SE celltype native/full-protein Cell-Eval+ start"
log "DE recovery is computed first for all contexts; delta is then computed sequentially."
log "PCA/distribution is intentionally not run."
df -h /data /data_fast || true

if [[ "${RUN_DE_RECOVERY}" == "1" ]]; then
  for label in ${LABELS}; do
    run_de_one "${label}"
  done
fi

if [[ "${RUN_DELTA}" == "1" ]]; then
  for label in ${LABELS}; do
    run_delta_one "${label}"
  done
fi

log "all requested modules complete"
find "${OUT_ROOT}" -maxdepth 3 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
