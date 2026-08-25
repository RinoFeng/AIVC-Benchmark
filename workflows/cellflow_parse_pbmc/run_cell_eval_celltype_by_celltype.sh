#!/usr/bin/env bash
set -euo pipefail

# CellFlow celltype zero-shot evaluation grouped by held-out cell_type.
# Uses existing adata_pred.h5ad / adata_real.h5ad. Does not run prediction.

RUN_DIR="/data/zyfeng/State/results/cellflow/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/state_matched_official_embeddings_pca"
STATE_ENV="${STATE_ENV:-state_env}"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-cell-eval}"
PROFILE="${PROFILE:-full}"
THREADS="${THREADS:-32}"
OUTDIR="${OUTDIR:-${RUN_DIR}/cell_eval_${PROFILE}_by_celltype}"
PERT_COL="${PERT_COL:-cytokine}"
CONTROL_PERT="${CONTROL_PERT:-PBS}"
CELLTYPE_COL="cell_type"
MPLCONFIGDIR="${MPLCONFIGDIR:-/data/zyfeng/State/tmp/matplotlib_cache}"
NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-/data/zyfeng/State/tmp/numba_cache}"
TMPDIR="${TMPDIR:-/data/zyfeng/State/tmp}"
export MPLCONFIGDIR NUMBA_CACHE_DIR TMPDIR
mkdir -p "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}" "${TMPDIR}"

PRED="${RUN_DIR}/adata_pred.h5ad"
REAL="${RUN_DIR}/adata_real.h5ad"
[[ -f "${PRED}" ]] || { echo "[error] missing ${PRED}; run celltype_predict_only.env first" >&2; exit 1; }
[[ -f "${REAL}" ]] || { echo "[error] missing ${REAL}; run celltype_predict_only.env first" >&2; exit 1; }

if [[ -e "${OUTDIR}" && "${FORCE_RERUN:-0}" == "1" ]]; then
  backup="${OUTDIR}.backup_$(date +%Y%m%d_%H%M%S)"
  echo "[warn] moving existing ${OUTDIR} to ${backup}"
  mv "${OUTDIR}" "${backup}"
fi
mkdir -p "${OUTDIR}"

cat > "${OUTDIR}/cell_eval_request.json" <<JSON
{
  "task": "CellFlow celltype zero-shot",
  "grouping": "cell_type",
  "profile": "${PROFILE}",
  "adata_pred": "${PRED}",
  "adata_real": "${REAL}",
  "outdir": "${OUTDIR}",
  "pert_col": "${PERT_COL}",
  "control_pert": "${CONTROL_PERT}",
  "celltype_col": "${CELLTYPE_COL}",
  "threads": "${THREADS}"
}
JSON

echo "[$(date '+%F %T')] cell-eval celltype grouped by cell_type"
echo "[run_dir] ${RUN_DIR}"
echo "[outdir] ${OUTDIR}"
echo "[profile] ${PROFILE}"
echo "[threads] ${THREADS}"
ls -lh "${PRED}" "${REAL}"

conda run --no-capture-output -n "${STATE_ENV}" "${CELL_EVAL_BIN}" run \
  --adata-pred "${PRED}" \
  --adata-real "${REAL}" \
  --pert-col "${PERT_COL}" \
  --control-pert "${CONTROL_PERT}" \
  --celltype-col "${CELLTYPE_COL}" \
  --profile "${PROFILE}" \
  --num-threads "${THREADS}" \
  --outdir "${OUTDIR}"

echo "[$(date '+%F %T')] done: ${OUTDIR}"
find "${OUTDIR}" -maxdepth 1 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort
