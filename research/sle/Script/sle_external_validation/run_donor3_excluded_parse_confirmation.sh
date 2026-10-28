#!/usr/bin/env bash
set -euo pipefail

PYTHON="${PYTHON:-/data/zyfeng/conda_envs/scvi_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ADATA="${ADATA:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922/data/parse_response_retention_balanced.h5ad}"
NESTED_ROOT="${NESTED_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_nested_donor_cv_20260924}"
OUTDIR="${OUTDIR:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_donor3_excluded_sensitivity_20260924/parse_confirmation}"

mkdir -p "$OUTDIR/logs"
STAMP="$(date +%Y%m%d_%H%M%S)"
LOG="$OUTDIR/logs/parse_confirmation.${STAMP}.log"

exec > >(tee -a "$LOG") 2>&1
echo "[$(date '+%F %T')] START donor3-excluded Parse confirmation"
echo "[$(date '+%F %T')] output=$OUTDIR"

"$PYTHON" "$SCRIPT_DIR/confirm_donor3_excluded_parse_contract.py" \
  --adata "$ADATA" \
  --nested-root "$NESTED_ROOT" \
  --outdir "$OUTDIR" \
  --batch-size "${BATCH_SIZE:-2048}" \
  --min-group-cells "${MIN_GROUP_CELLS:-16}" \
  --seed "${SEED:-42}" \
  --accelerator "${ACCELERATOR:-auto}" \
  --devices "${DEVICES:-1}"

echo "[$(date '+%F %T')] COMPLETE donor3-excluded Parse confirmation"
