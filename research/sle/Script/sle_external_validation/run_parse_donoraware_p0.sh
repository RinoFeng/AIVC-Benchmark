#!/usr/bin/env bash
set -euo pipefail

ENV_DIR="${SCVI_ENV:-/data/zyfeng/conda_envs/scvi_env}"
PYTHON="${ENV_DIR}/bin/python"
SCRIPT_DIR="/data/zyfeng/State/Script/sle_external_validation"
ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_donoraware_reference_p0_20260924}"
ADATA="${ADATA:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922/data/parse_response_retention_balanced.h5ad}"
CONTRACT="${CONTRACT:-${ROOT}/analysis_contract.json}"
REFERENCE_ROOT="${ROOT}/references"
QUERY_ROOT="${ROOT}/pseudoquery"
EVAL_ROOT="${ROOT}/evaluation"
LOG_DIR="${ROOT}/logs"
STAGE="${STAGE:-all}"
GPU_ID="${GPU_ID:-0}"
SCVI_EPOCHS="${SCVI_EPOCHS:-100}"
SCANVI_EPOCHS="${SCANVI_EPOCHS:-30}"
QUERY_EPOCHS="${QUERY_EPOCHS:-60}"
BATCH_SIZE="${BATCH_SIZE:-2048}"
FORCE_TRAIN="${FORCE_TRAIN:-0}"
FORCE_QUERY="${FORCE_QUERY:-0}"

mkdir -p "$REFERENCE_ROOT" "$QUERY_ROOT" "$EVAL_ROOT" "$LOG_DIR" "${ROOT}/.mplconfig"
RUN_LOG="${LOG_DIR}/parse_donoraware_p0.${STAGE}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$RUN_LOG") 2>&1
trap 'rc=$?; echo "[$(date "+%F %T")] EXIT status=$rc stage=$STAGE log=$RUN_LOG"; exit $rc' EXIT

echo "[$(date '+%F %T')] START stage=$STAGE"
echo "root=$ROOT"
echo "adata=$ADATA"
echo "gpu=$GPU_ID batch_size=$BATCH_SIZE epochs=$SCVI_EPOCHS/$SCANVI_EPOCHS/$QUERY_EPOCHS"

[[ -x "$PYTHON" ]] || { echo "ERROR: missing scVI python: $PYTHON" >&2; exit 2; }
[[ -s "$ADATA" ]] || { echo "ERROR: missing input: $ADATA" >&2; exit 2; }
[[ -s "$CONTRACT" ]] || { echo "ERROR: missing frozen contract: $CONTRACT" >&2; exit 2; }

run_train() {
  local force=()
  [[ "$FORCE_TRAIN" == "1" ]] && force=(--force)
  CUDA_VISIBLE_DEVICES="$GPU_ID" MPLCONFIGDIR="${ROOT}/.mplconfig" \
  "$PYTHON" "$SCRIPT_DIR/train_parse_donoraware_references.py" \
    --adata "$ADATA" --outdir "$REFERENCE_ROOT" \
    --scvi-dimension 64 --scanvi-dimension 128 \
    --scvi-epochs "$SCVI_EPOCHS" --scanvi-epochs "$SCANVI_EPOCHS" \
    --batch-size "$BATCH_SIZE" --accelerator gpu --devices 1 "${force[@]}"
}

run_query() {
  local force=()
  [[ "$FORCE_QUERY" == "1" ]] && force=(--force)
  CUDA_VISIBLE_DEVICES="$GPU_ID" MPLCONFIGDIR="${ROOT}/.mplconfig" \
  "$PYTHON" "$SCRIPT_DIR/run_parse_donoraware_pseudoquery.py" \
    --adata "$ADATA" --reference-root "$REFERENCE_ROOT" --outdir "$QUERY_ROOT" \
    --branches scvi_64,scanvi_128 --donors Donor1,Donor3,Donor4,Donor6 \
    --control PBS --epochs "$QUERY_EPOCHS" --batch-size "$BATCH_SIZE" \
    --accelerator gpu --devices 1 "${force[@]}"
}

run_evaluate() {
  MPLCONFIGDIR="${ROOT}/.mplconfig" \
  "$PYTHON" "$SCRIPT_DIR/evaluate_parse_donoraware_p0.py" \
    --adata "$ADATA" --reference-root "$REFERENCE_ROOT" \
    --pseudoquery-root "$QUERY_ROOT" --contract "$CONTRACT" \
    --outdir "$EVAL_ROOT" --branches scvi_64,scanvi_128 \
    --donors Donor1,Donor3,Donor4,Donor6 --control PBS
}

case "$STAGE" in
  all) run_train; run_query; run_evaluate ;;
  train) run_train ;;
  query) run_query ;;
  evaluate) run_evaluate ;;
  *) echo "ERROR: STAGE must be all|train|query|evaluate" >&2; exit 2 ;;
esac

echo "[$(date '+%F %T')] COMPLETE stage=$STAGE"
echo "run_log=$RUN_LOG"
