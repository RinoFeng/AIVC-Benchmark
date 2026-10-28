#!/usr/bin/env bash
set -Eeuo pipefail

PYTHON="${PYTHON:-/data/zyfeng/conda_envs/scvi_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PARSE_ADATA="${PARSE_ADATA:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922/data/parse_response_retention_balanced.h5ad}"
SLE_QUERY="${SLE_QUERY:-/data/zyfeng/State/results/sle_external_validation_20260831/sle_scarches_mapping_20260922/data/sle_six_celltypes_raw_counts_query.h5ad}"
ROOT="${ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_donor3_excluded_sensitivity_20260924}"
CONFIRMATION="${CONFIRMATION:-$ROOT/parse_confirmation/CONFIRMATION_SUMMARY.json}"
OUTDIR="${OUTDIR:-$ROOT/sle_mapping}"

mkdir -p "$OUTDIR/logs" /tmp/zyfeng_mpl
STAMP="$(date +%Y%m%d_%H%M%S)"
LOG="$OUTDIR/logs/donor3_excluded_sle_mapping.${STAMP}.log"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/zyfeng_mpl}"
export PYTHONUNBUFFERED=1
export CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:-0}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-16}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-16}"
export NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS:-16}"

exec > >(tee -a "$LOG") 2>&1
echo "[$(date '+%F %T')] START exploratory Donor3-excluded SLE mapping"
echo "python=$PYTHON"
echo "output=$OUTDIR"

set +e
"$PYTHON" "$SCRIPT_DIR/run_donor3_excluded_sle_mapping.py" \
  --parse-adata "$PARSE_ADATA" \
  --sle-query "$SLE_QUERY" \
  --confirmation-summary "$CONFIRMATION" \
  --outdir "$OUTDIR" \
  --latent-dim "${LATENT_DIM:-128}" \
  --scvi-epochs "${SCVI_EPOCHS:-100}" \
  --scanvi-epochs "${SCANVI_EPOCHS:-30}" \
  --batch-size "${BATCH_SIZE:-2048}" \
  --ref-cap-per-donor-type "${REF_CAP_PER_DONOR_TYPE:-500}" \
  --query-cap-per-donor-type "${QUERY_CAP_PER_DONOR_TYPE:-100}" \
  --qc-cap-per-type "${QC_CAP_PER_TYPE:-2000}" \
  --seed "${SEED:-42}" \
  --accelerator "${ACCELERATOR:-auto}" \
  --devices "${DEVICES:-1}"
status=$?
set -e
echo "[$(date '+%F %T')] EXIT status=$status log=$LOG"
exit "$status"
