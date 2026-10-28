#!/usr/bin/env bash
set -Eeuo pipefail

PYTHON="${SCVI_PYTHON:-/data/zyfeng/conda_envs/scvi_env/bin/python}"
SCRIPT_DIR="/data/zyfeng/State/Script/sle_external_validation"
ADATA="${ADATA:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922/data/parse_response_retention_balanced.h5ad}"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_nested_donor_cv_20260924}"
LOG_DIR="$OUT_ROOT/logs"
mkdir -p "$LOG_DIR" /tmp/zyfeng_mpl
STAMP="$(date +%Y%m%d_%H%M%S)"
LOG="$LOG_DIR/nested_donor_cv.$STAMP.log"

export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/zyfeng_mpl}"
export PYTHONUNBUFFERED=1
export CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:-0}"

exec > >(tee -a "$LOG") 2>&1
echo "[$(date '+%F %T')] START nested donor CV"
echo "python=$PYTHON"
echo "adata=$ADATA"
echo "out=$OUT_ROOT"
echo "cuda_visible_devices=$CUDA_VISIBLE_DEVICES"

set +e
"$PYTHON" "$SCRIPT_DIR/run_scanvi_nested_donor_cv.py" \
  --adata "$ADATA" \
  --outdir "$OUT_ROOT" \
  --latent-dim "${LATENT_DIM:-128}" \
  --scvi-epochs "${SCVI_EPOCHS:-100}" \
  --scanvi-epochs "${SCANVI_EPOCHS:-30}" \
  --batch-size "${BATCH_SIZE:-2048}" \
  --min-group-cells "${MIN_GROUP_CELLS:-16}" \
  --seed "${SEED:-42}" \
  --accelerator "${ACCELERATOR:-gpu}" \
  --devices "${DEVICES:-1}"
status=$?
set -e
echo "[$(date '+%F %T')] EXIT status=$status log=$LOG"
exit "$status"
