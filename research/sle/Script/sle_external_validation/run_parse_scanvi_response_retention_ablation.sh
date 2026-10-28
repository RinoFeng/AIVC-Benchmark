#!/usr/bin/env bash
set -euo pipefail

ENV_DIR="${SCVI_ENV:-/data/zyfeng/conda_envs/scvi_env}"
PYTHON="${ENV_DIR}/bin/python"
SCRIPT_DIR="/data/zyfeng/State/Script/sle_external_validation"
ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922}"
INPUT="${INPUT_H5AD:-/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_hvg2000_only/train_data.h5ad}"
SAMPLED="${SAMPLED_H5AD:-${ROOT}/data/parse_response_retention_balanced.h5ad}"
MODEL_ROOT="${MODEL_ROOT:-${ROOT}/models}"
EVAL_ROOT="${EVAL_ROOT:-${ROOT}/evaluation}"
LOG_DIR="${ROOT}/logs"
STAGE="${STAGE:-all}"

DIMENSIONS="${DIMENSIONS:-30,64,128,256}"
TRAIN_CAP="${TRAIN_CAP:-32}"
EVAL_CAP="${EVAL_CAP:-64}"
CONTROL_CAP="${CONTROL_CAP:-256}"
MIN_CELLS="${MIN_CELLS:-16}"
SCVI_EPOCHS="${SCVI_EPOCHS:-100}"
SCANVI_EPOCHS="${SCANVI_EPOCHS:-30}"
BATCH_SIZE="${BATCH_SIZE:-2048}"
GPU_ID="${GPU_ID:-0}"
SEED="${SEED:-42}"
FORCE_PREPARE="${FORCE_PREPARE:-0}"
FORCE_TRAIN="${FORCE_TRAIN:-0}"

mkdir -p "${ROOT}/data" "$MODEL_ROOT" "$EVAL_ROOT" "$LOG_DIR"
RUN_LOG="${LOG_DIR}/scanvi_response_retention.${STAGE}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$RUN_LOG") 2>&1
trap 'rc=$?; echo "[$(date "+%F %T")] EXIT status=$rc stage=$STAGE log=$RUN_LOG"; exit $rc' EXIT

echo "[$(date '+%F %T')] START stage=$STAGE"
echo "environment=$ENV_DIR"
echo "input=$INPUT"
echo "sampled=$SAMPLED"
echo "dimensions=$DIMENSIONS"
echo "caps=train:$TRAIN_CAP eval:$EVAL_CAP PBS:$CONTROL_CAP min:$MIN_CELLS"
echo "epochs=scVI:$SCVI_EPOCHS scANVI:$SCANVI_EPOCHS batch_size=$BATCH_SIZE gpu=$GPU_ID"

if [[ ! -x "$PYTHON" ]]; then
  echo "ERROR: missing scVI environment: $PYTHON" >&2
  exit 2
fi

run_prepare() {
  local force=()
  [[ "$FORCE_PREPARE" == "1" ]] && force=(--force)
  if [[ -s "$SAMPLED" && "$FORCE_PREPARE" != "1" ]]; then
    echo "[$(date '+%F %T')] reuse prepared data: $SAMPLED"
    return
  fi
  "$PYTHON" "$SCRIPT_DIR/prepare_parse_scanvi_response_retention.py" \
    --input "$INPUT" --output "$SAMPLED" \
    --train-cap "$TRAIN_CAP" --eval-cap "$EVAL_CAP" --control-cap "$CONTROL_CAP" \
    --min-cells "$MIN_CELLS" --seed "$SEED" --compression lzf "${force[@]}"
}

run_train() {
  local force=()
  [[ "$FORCE_TRAIN" == "1" ]] && force=(--force)
  CUDA_VISIBLE_DEVICES="$GPU_ID" MPLCONFIGDIR="${ROOT}/.mplconfig" \
  "$PYTHON" "$SCRIPT_DIR/train_parse_scanvi_dimension_ablation.py" \
    --adata "$SAMPLED" --outdir "$MODEL_ROOT" --dimensions "$DIMENSIONS" \
    --seed "$SEED" --scvi-epochs "$SCVI_EPOCHS" --scanvi-epochs "$SCANVI_EPOCHS" \
    --batch-size "$BATCH_SIZE" --accelerator gpu --devices 1 "${force[@]}"
}

run_evaluate() {
  MPLCONFIGDIR="${ROOT}/.mplconfig" \
  "$PYTHON" "$SCRIPT_DIR/evaluate_parse_scanvi_response_retention.py" \
    --adata "$SAMPLED" --latent-root "$MODEL_ROOT" --outdir "$EVAL_ROOT" \
    --control PBS --min-group-cells "$MIN_CELLS" --seed "$SEED"
}

case "$STAGE" in
  all) run_prepare; run_train; run_evaluate ;;
  prepare) run_prepare ;;
  train) run_train ;;
  evaluate) run_evaluate ;;
  *) echo "ERROR: STAGE must be all|prepare|train|evaluate" >&2; exit 2 ;;
esac

echo "[$(date '+%F %T')] COMPLETE stage=$STAGE"
echo "run_log=$RUN_LOG"
