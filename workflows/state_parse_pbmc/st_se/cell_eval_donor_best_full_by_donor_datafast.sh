#!/usr/bin/env bash
set -euo pipefail

# Full cell-eval only for Parse-PBMC State ST+SE donor zero-shot.
# It uses the archived full prediction AnnData files on /data_fast and groups
# the evaluation by held-out donor. It does not run prediction or training.

ROOT="/data/zyfeng/State"
CELL_EVAL_BIN="${CELL_EVAL_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/cell-eval}"
STATE_PYTHONPATH="${STATE_PYTHONPATH:-${ROOT}/git_clone/state/src}"
export PYTHONPATH="${STATE_PYTHONPATH}${PYTHONPATH:+:${PYTHONPATH}}"
export PYTHONUNBUFFERED=1

THREADS="${THREADS:-32}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${THREADS}}"
export NUMEXPR_MAX_THREADS="${NUMEXPR_MAX_THREADS:-${THREADS}}"

export TMPDIR="${TMPDIR:-${ROOT}/tmp_cell_eval_donor_st_se_fast}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

SEED="${SEED:-42}"
TASK_NAME="donor8_train1_val3_test_zeroshot"
RUN_TAG="donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k"

RUN_DIR="${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/${TASK_NAME}/seed_${SEED}/${RUN_TAG}"
ARCHIVE_DIR="/data_fast/zyfeng/State_prediction_adatas_archive_20260806/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/${TASK_NAME}/seed_${SEED}/${RUN_TAG}/eval_best.ckpt"

ADATA_PRED="${ADATA_PRED:-${ARCHIVE_DIR}/adata_pred.h5ad}"
ADATA_REAL="${ADATA_REAL:-${ARCHIVE_DIR}/adata_real.h5ad}"
OUTDIR="${OUTDIR:-${RUN_DIR}/eval_best.ckpt/cell_eval_full_by_donor_datafast}"

[[ -x "${CELL_EVAL_BIN}" ]] || { echo "[error] missing executable cell-eval: ${CELL_EVAL_BIN}" >&2; exit 1; }
[[ -f "${ADATA_PRED}" ]] || { echo "[error] missing adata_pred: ${ADATA_PRED}" >&2; exit 1; }
[[ -f "${ADATA_REAL}" ]] || { echo "[error] missing adata_real: ${ADATA_REAL}" >&2; exit 1; }

if [[ -e "${OUTDIR}" && "${FORCE_RERUN:-0}" == "1" ]]; then
  BACKUP="${OUTDIR}.backup_$(date +%Y%m%d_%H%M%S)"
  echo "[warn] moving existing ${OUTDIR} to ${BACKUP}"
  mv "${OUTDIR}" "${BACKUP}"
fi
mkdir -p "${OUTDIR}"

REQUEST_JSON="${OUTDIR}/cell_eval_request.json"
cat > "${REQUEST_JSON}" <<JSON
{
  "task": "${TASK_NAME}",
  "model_variant": "State ST+SE",
  "mode": "cell_eval_only",
  "grouping": "donor",
  "profile": "full",
  "adata_pred": "${ADATA_PRED}",
  "adata_real": "${ADATA_REAL}",
  "outdir": "${OUTDIR}",
  "pert_col": "cytokine",
  "control_pert": "PBS",
  "celltype_col": "donor",
  "threads": "${THREADS}",
  "tmpdir": "${TMPDIR}"
}
JSON

START_TS="$(date +%s)"
echo "[$(date '+%F %T')] [cell-eval full] State ST+SE donor, grouped by donor"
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
  --celltype-col donor \
  --profile full \
  --num-threads "${THREADS}" \
  --outdir "${OUTDIR}"

END_TS="$(date +%s)"
echo "[$(date '+%F %T')] [done cell-eval full] ${OUTDIR}"
echo "[elapsed_sec] $((END_TS - START_TS))"
find "${OUTDIR}" -maxdepth 2 -type f -printf '%s %p\n' | sort -nr | head -80
