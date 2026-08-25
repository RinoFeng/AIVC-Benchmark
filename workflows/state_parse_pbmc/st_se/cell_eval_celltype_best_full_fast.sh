#!/usr/bin/env bash
set -euo pipefail

# Full cell-eval for Parse-PBMC State ST+SE celltype zero-shot.
# This assumes predict_celltype_best_anndata_fast.sh already produced adata_pred.h5ad and adata_real.h5ad.
# Usage:
#   THREADS=32 bash cell_eval_celltype_best_full_fast.sh

ROOT="/data/zyfeng/State"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/cell-eval}"
STATE_PYTHONPATH="${STATE_PYTHONPATH:-${ROOT}/git_clone/state/src}"
export PYTHONPATH="${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
export PYTHONUNBUFFERED=1
export TMPDIR="${TMPDIR:-${ROOT}/tmp_cell_eval_celltype_st_se_fast}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

THREADS="${THREADS:-32}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"

SEED="${SEED:-42}"
TASK_NAME="celltype13_train1_val4_test_zeroshot"
RUN_TAG="celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k"
RESULT_ROOT="${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se"
RUN_DIR="${RESULT_ROOT}/${TASK_NAME}/seed_${SEED}/${RUN_TAG}"
CKPT_NAME="${CKPT_NAME:-best.ckpt}"
RESULT_DIR="${RUN_DIR}/eval_${CKPT_NAME}"
ADATA_PRED="${RESULT_DIR}/adata_pred.h5ad"
ADATA_REAL="${RESULT_DIR}/adata_real.h5ad"
OUTDIR="${RESULT_DIR}/cell_eval_full_fast"

[[ -x "${CELL_EVAL_BIN}" ]] || { echo "[error] missing executable cell-eval: ${CELL_EVAL_BIN}" >&2; exit 1; }
[[ -f "${ADATA_PRED}" ]] || { echo "[error] missing adata_pred: ${ADATA_PRED}" >&2; exit 1; }
[[ -f "${ADATA_REAL}" ]] || { echo "[error] missing adata_real: ${ADATA_REAL}" >&2; exit 1; }

if [[ -e "${OUTDIR}" ]]; then
  STAMP="$(date +%Y%m%d_%H%M%S)"
  BACKUP="${OUTDIR}.backup_${STAMP}"
  echo "[warn] existing cell-eval outdir found; moving it to ${BACKUP}"
  mv "${OUTDIR}" "${BACKUP}"
fi
mkdir -p "${OUTDIR}"

REQUEST_JSON="${OUTDIR}/cell_eval_celltype_best_full_fast_request_$(date +%Y%m%d_%H%M%S).json"
cat > "${REQUEST_JSON}" <<JSON
{
  "task": "${TASK_NAME}",
  "model_variant": "State ST+SE",
  "mode": "cell_eval_full_separate",
  "adata_pred": "${ADATA_PRED}",
  "adata_real": "${ADATA_REAL}",
  "outdir": "${OUTDIR}",
  "profile": "full",
  "control_pert": "PBS",
  "pert_col": "cytokine",
  "celltype_col": "cell_type",
  "threads": "${THREADS}",
  "tmpdir": "${TMPDIR}"
}
JSON

START_TS="$(date +%s)"
echo "[$(date '+%F %T')] [cell-eval full fast] celltype ST+SE"
echo "[threads] ${THREADS}"
echo "[adata_pred] ${ADATA_PRED}"
echo "[adata_real] ${ADATA_REAL}"
echo "[outdir] ${OUTDIR}"
echo "[request_json] ${REQUEST_JSON}"
df -h /data /data_fast || true
ls -lh "${ADATA_PRED}" "${ADATA_REAL}"

"${CELL_EVAL_BIN}" run \
  --adata-pred "${ADATA_PRED}" \
  --adata-real "${ADATA_REAL}" \
  --control-pert PBS \
  --pert-col cytokine \
  --celltype-col cell_type \
  --profile full \
  --num-threads "${THREADS}" \
  --outdir "${OUTDIR}"

END_TS="$(date +%s)"
echo "[$(date '+%F %T')] [done cell-eval full] ${OUTDIR}"
echo "[elapsed_sec] $((END_TS - START_TS))"
find "${OUTDIR}" -maxdepth 2 -type f -printf '%s %p\n' | sort -nr | head -80
