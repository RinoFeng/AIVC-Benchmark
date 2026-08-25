#!/usr/bin/env bash
set -euo pipefail

# Generic Cell-Eval+ wrapper for one pred/real AnnData pair.
# Required:
#   ADATA_PRED=/path/adata_pred.h5ad
#   ADATA_REAL=/path/adata_real.h5ad
#   OUTDIR=/path/output
# Optional:
#   PERT_COL, CONTROL_PERT, GROUP_COLS, CONTROL_GROUP_COLS, RUN_DELTA, RUN_DISTRIBUTION, RUN_DE_RECOVERY
#   PRED_DE=/path/pred_de.csv REAL_DE=/path/real_de.csv
#   GENE_LIST=/path/common_genes.txt PCA_MODEL_IN=/path/eval_pca.joblib MMD_GAMMA=...
#   PRELOAD_X_IN_MEMORY=1 for large dense h5ad when RAM is sufficient.
#   DE_GENE_LIST=/path/de_gene_list.txt only when DE "feature" uses matching gene identifiers.
#   VAR_GENE_LIST=/path/full_var_genes.txt for h5ad files whose var_names are numeric column indices.
#   PARSE_PBMC_TEMPLATE_TASK=donor|celltype to auto-fill Parse-PBMC frozen PCA/gene-list/gamma.
#   PARSE_PBMC_ADATA_LAYOUT=split|full; full auto-sets task-aware GROUP_COLS unless explicitly set.

STATE_ENV="${STATE_ENV:-state_env}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/python}"
SCRIPT_ROOT="${SCRIPT_ROOT:-/data/zyfeng/State/Script}"

: "${ADATA_PRED:?set ADATA_PRED}"
: "${ADATA_REAL:?set ADATA_REAL}"
: "${OUTDIR:?set OUTDIR}"

USER_GROUP_COLS_SET="${GROUP_COLS+x}"
USER_CONTROL_GROUP_COLS_SET="${CONTROL_GROUP_COLS+x}"
PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"
GROUP_COLS="${GROUP_COLS:-${PERT_COL}}"
CONTROL_GROUP_COLS="${CONTROL_GROUP_COLS:-}"
RUN_DELTA="${RUN_DELTA:-1}"
RUN_DISTRIBUTION="${RUN_DISTRIBUTION:-1}"
RUN_DE_RECOVERY="${RUN_DE_RECOVERY:-1}"
PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY:-0}"
GENE_LIST="${GENE_LIST:-}"
DE_GENE_LIST="${DE_GENE_LIST:-}"
VAR_GENE_LIST="${VAR_GENE_LIST:-/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/matched_se_protein_genes.txt}"
PCA_MODEL_IN="${PCA_MODEL_IN:-}"
PCA_MODEL_OUT="${PCA_MODEL_OUT:-}"
MMD_GAMMA="${MMD_GAMMA:-0}"
MMD_GAMMA_OUT="${MMD_GAMMA_OUT:-}"
PARSE_PBMC_TEMPLATE_TASK="${PARSE_PBMC_TEMPLATE_TASK:-}"
PARSE_PBMC_TEMPLATE_ROOT="${PARSE_PBMC_TEMPLATE_ROOT:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates}"
PARSE_PBMC_ADATA_LAYOUT="${PARSE_PBMC_ADATA_LAYOUT:-split}"
DONOR_COL="${DONOR_COL:-donor}"
CELLTYPE_COL="${CELLTYPE_COL:-cell_type}"

MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA:-0}"
MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST:-1000}"
MAX_PCA_FIT_CELLS="${MAX_PCA_FIT_CELLS:-50000}"
MMD_SUBSAMPLE="${MMD_SUBSAMPLE:-1000}"
N_PCS="${N_PCS:-50}"
N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS:-128}"
MIN_CELLS_PER_GROUP="${MIN_CELLS_PER_GROUP:-20}"
FDR_THRESHOLD="${FDR_THRESHOLD:-0.05}"
MIN_ABS_LOGFC="${MIN_ABS_LOGFC:-0.0}"
TOP_KS="${TOP_KS:-50,100,200}"

export MPLCONFIGDIR="${MPLCONFIGDIR:-/data/zyfeng/State/tmp/matplotlib_cache}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-/data/zyfeng/State/tmp/numba_cache}"
export TMPDIR="${TMPDIR:-/data/zyfeng/State/tmp}"
mkdir -p "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}" "${TMPDIR}" "${OUTDIR}"

if [[ -n "${PARSE_PBMC_TEMPLATE_TASK}" ]]; then
  if [[ "${PARSE_PBMC_TEMPLATE_TASK}" != "donor" && "${PARSE_PBMC_TEMPLATE_TASK}" != "celltype" ]]; then
    echo "PARSE_PBMC_TEMPLATE_TASK must be donor or celltype, got: ${PARSE_PBMC_TEMPLATE_TASK}" >&2
    exit 2
  fi
  TEMPLATE_DIR="${PARSE_PBMC_TEMPLATE_ROOT}/${PARSE_PBMC_TEMPLATE_TASK}"
  for required in "${TEMPLATE_DIR}/eval_pca.joblib" "${TEMPLATE_DIR}/mmd_gamma.json" "${TEMPLATE_DIR}/pca_eval_genes.txt"; do
    if [[ ! -s "${required}" ]]; then
      echo "Missing Parse-PBMC frozen template file: ${required}" >&2
      exit 2
    fi
  done
  [[ -z "${PCA_MODEL_IN}" ]] && PCA_MODEL_IN="${TEMPLATE_DIR}/eval_pca.joblib"
  [[ -z "${GENE_LIST}" ]] && GENE_LIST="${TEMPLATE_DIR}/pca_eval_genes.txt"
  [[ -z "${DE_GENE_LIST}" ]] && DE_GENE_LIST="${GENE_LIST}"
  if [[ -z "${MMD_GAMMA}" || "${MMD_GAMMA}" == "0" || "${MMD_GAMMA}" == "0.0" ]]; then
    MMD_GAMMA="$("${PYTHON_BIN}" -c 'import json,sys; print(json.load(open(sys.argv[1]))["mmd_gamma"])' "${TEMPLATE_DIR}/mmd_gamma.json")"
  fi
  if [[ "${PARSE_PBMC_ADATA_LAYOUT}" == "full" ]]; then
    if [[ -z "${USER_GROUP_COLS_SET}" ]]; then
      if [[ "${PARSE_PBMC_TEMPLATE_TASK}" == "donor" ]]; then
        GROUP_COLS="${DONOR_COL},${PERT_COL}"
      else
        GROUP_COLS="${CELLTYPE_COL},${PERT_COL}"
      fi
    fi
    if [[ -z "${USER_CONTROL_GROUP_COLS_SET}" ]]; then
      if [[ "${PARSE_PBMC_TEMPLATE_TASK}" == "donor" ]]; then
        CONTROL_GROUP_COLS="${DONOR_COL}"
      else
        CONTROL_GROUP_COLS="${CELLTYPE_COL}"
      fi
    fi
  elif [[ "${PARSE_PBMC_ADATA_LAYOUT}" != "split" ]]; then
    echo "PARSE_PBMC_ADATA_LAYOUT must be split or full, got: ${PARSE_PBMC_ADATA_LAYOUT}" >&2
    exit 2
  fi
  echo "[$(date '+%F %T')] [template] Parse-PBMC ${PARSE_PBMC_TEMPLATE_TASK}: PCA_MODEL_IN=${PCA_MODEL_IN}"
  echo "[$(date '+%F %T')] [template] GENE_LIST=${GENE_LIST}"
  echo "[$(date '+%F %T')] [template] DE_GENE_LIST=${DE_GENE_LIST}"
  echo "[$(date '+%F %T')] [template] MMD_GAMMA=${MMD_GAMMA}"
fi

cat > "${OUTDIR}/cell_eval_plus_run_request.json" <<JSON
{
  "adata_pred": "${ADATA_PRED}",
  "adata_real": "${ADATA_REAL}",
  "outdir": "${OUTDIR}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}",
  "group_cols": "${GROUP_COLS}",
  "control_group_cols": "${CONTROL_GROUP_COLS}",
  "run_delta": "${RUN_DELTA}",
  "run_distribution": "${RUN_DISTRIBUTION}",
  "run_de_recovery": "${RUN_DE_RECOVERY}",
  "preload_x_in_memory": "${PRELOAD_X_IN_MEMORY}",
  "parse_pbmc_template_task": "${PARSE_PBMC_TEMPLATE_TASK}",
  "parse_pbmc_adata_layout": "${PARSE_PBMC_ADATA_LAYOUT}",
  "parse_pbmc_template_root": "${PARSE_PBMC_TEMPLATE_ROOT}",
  "gene_list": "${GENE_LIST}",
  "de_gene_list": "${DE_GENE_LIST}",
  "var_gene_list": "${VAR_GENE_LIST}",
  "pca_model_in": "${PCA_MODEL_IN}",
  "pca_model_out": "${PCA_MODEL_OUT}",
  "mmd_gamma": "${MMD_GAMMA}",
  "pred_de": "${PRED_DE:-}",
  "real_de": "${REAL_DE:-}"
}
JSON

if [[ "${RUN_DELTA}" == "1" ]]; then
  echo "[$(date '+%F %T')] [delta]"
  delta_args=(
    "${SCRIPT_ROOT}/compute_cell_eval_plus_delta_metrics.py"
    --adata-pred "${ADATA_PRED}"
    --adata-real "${ADATA_REAL}"
    --outdir "${OUTDIR}/delta"
    --pert-col "${PERT_COL}"
    --control-pert "${CONTROL_PERT}"
    --group-cols "${GROUP_COLS}"
    --min-cells-per-group "${MIN_CELLS_PER_GROUP}"
    --max-cells-per-group "${MAX_CELLS_PER_GROUP_DELTA}"
  )
  [[ -n "${CONTROL_GROUP_COLS}" ]] && delta_args+=(--control-group-cols "${CONTROL_GROUP_COLS}")
  [[ -n "${GENE_LIST}" ]] && delta_args+=(--gene-list "${GENE_LIST}")
  [[ -n "${VAR_GENE_LIST}" && -s "${VAR_GENE_LIST}" ]] && delta_args+=(--var-gene-list "${VAR_GENE_LIST}")
  [[ "${PRELOAD_X_IN_MEMORY}" == "1" ]] && delta_args+=(--preload-x-in-memory)
  "${PYTHON_BIN}" "${delta_args[@]}"
  echo "[$(date '+%F %T')] [delta done]"
fi

if [[ "${RUN_DISTRIBUTION}" == "1" ]]; then
  echo "[$(date '+%F %T')] [distribution]"
  dist_args=(
    "${SCRIPT_ROOT}/compute_cell_eval_plus_distribution_metrics.py"
    --adata-pred "${ADATA_PRED}" \
    --adata-real "${ADATA_REAL}" \
    --outdir "${OUTDIR}/distribution" \
    --pert-col "${PERT_COL}" \
    --control-pert "${CONTROL_PERT}" \
    --group-cols "${GROUP_COLS}" \
    --min-cells-per-group "${MIN_CELLS_PER_GROUP}" \
    --max-cells-per-group "${MAX_CELLS_PER_GROUP_DIST}" \
    --max-pca-fit-cells "${MAX_PCA_FIT_CELLS}" \
    --mmd-subsample "${MMD_SUBSAMPLE}" \
    --n-pcs "${N_PCS}" \
    --n-sliced-projections "${N_SLICED_PROJECTIONS}" \
    --mmd-gamma "${MMD_GAMMA}"
  )
  [[ -n "${CONTROL_GROUP_COLS}" ]] && dist_args+=(--control-group-cols "${CONTROL_GROUP_COLS}")
  [[ -n "${GENE_LIST}" ]] && dist_args+=(--gene-list "${GENE_LIST}")
  [[ -n "${VAR_GENE_LIST}" && -s "${VAR_GENE_LIST}" ]] && dist_args+=(--var-gene-list "${VAR_GENE_LIST}")
  [[ "${PRELOAD_X_IN_MEMORY}" == "1" ]] && dist_args+=(--preload-x-in-memory)
  [[ -n "${PCA_MODEL_IN}" ]] && dist_args+=(--pca-model-in "${PCA_MODEL_IN}")
  [[ -n "${PCA_MODEL_OUT}" ]] && dist_args+=(--pca-model-out "${PCA_MODEL_OUT}")
  [[ -n "${MMD_GAMMA_OUT}" ]] && dist_args+=(--mmd-gamma-out "${MMD_GAMMA_OUT}")
  "${PYTHON_BIN}" "${dist_args[@]}"
  echo "[$(date '+%F %T')] [distribution done]"
fi

if [[ "${RUN_DE_RECOVERY}" == "1" ]]; then
  if [[ -z "${PRED_DE:-}" || -z "${REAL_DE:-}" ]]; then
    echo "[$(date '+%F %T')] [skip de_recovery] PRED_DE/REAL_DE not set"
  else
    echo "[$(date '+%F %T')] [de_recovery]"
    de_args=(
      "${SCRIPT_ROOT}/compute_cell_eval_plus_de_recovery_metrics.py"
      --pred-de "${PRED_DE}"
      --real-de "${REAL_DE}"
      --outdir "${OUTDIR}/de_recovery"
      --fdr-threshold "${FDR_THRESHOLD}"
      --min-abs-logfc "${MIN_ABS_LOGFC}"
      --top-ks "${TOP_KS}"
    )
    [[ -n "${DE_GENE_LIST}" ]] && de_args+=(--gene-list "${DE_GENE_LIST}")
    [[ -n "${VAR_GENE_LIST}" && -s "${VAR_GENE_LIST}" ]] && de_args+=(--var-gene-list "${VAR_GENE_LIST}")
    "${PYTHON_BIN}" "${de_args[@]}"
    echo "[$(date '+%F %T')] [de_recovery done]"
  fi
fi

echo "[$(date '+%F %T')] [done] ${OUTDIR}"
find "${OUTDIR}" -maxdepth 3 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
