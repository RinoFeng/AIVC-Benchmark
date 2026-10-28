#!/usr/bin/env bash
set -euo pipefail

PYTHON="${SCVI_PYTHON:-/data/zyfeng/conda_envs/scvi_env/bin/python}"
SCRIPT_DIR=/data/zyfeng/State/Script/sle_external_validation
P0_ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/parse_donoraware_reference_p0_20260924
ADATA="${ADATA:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922/data/parse_response_retention_balanced.h5ad}"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_query_contract_donor1_20260924}"
GPU_ID="${GPU_ID:-0}"
STAGE="${STAGE:-all}"
FORCE="${FORCE:-0}"

mkdir -p "$OUT_ROOT/logs" "$OUT_ROOT/.mplconfig"
LOG="$OUT_ROOT/logs/query_contract.${STAGE}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
trap 'rc=$?; echo "[$(date "+%F %T")] EXIT status=$rc stage=$STAGE log=$LOG"; exit $rc' EXIT

force_args=()
[[ "$FORCE" == 1 ]] && force_args=(--force)

optimize() {
  CUDA_VISIBLE_DEVICES="$GPU_ID" MPLCONFIGDIR="$OUT_ROOT/.mplconfig" \
    "$PYTHON" "$SCRIPT_DIR/optimize_scanvi_query_contract_donor1.py" \
      --adata "$ADATA" --reference-root "$P0_ROOT/references" \
      --outdir "$OUT_ROOT/validation_optimization" \
      --donor Donor1 --control PBS --accelerator gpu --devices 1 \
      "${force_args[@]}"
}

confirm() {
  local contract="$OUT_ROOT/validation_optimization/frozen_query_contract.json"
  [[ -s "$contract" ]] || { echo "ERROR: missing frozen contract: $contract" >&2; exit 2; }
  CUDA_VISIBLE_DEVICES="$GPU_ID" MPLCONFIGDIR="$OUT_ROOT/.mplconfig" \
    "$PYTHON" "$SCRIPT_DIR/confirm_scanvi_query_contract_tests.py" \
      --adata "$ADATA" --reference-root "$P0_ROOT/references" \
      --frozen-contract "$contract" --outdir "$OUT_ROOT/test_confirmation" \
      --donors Donor3,Donor4,Donor6 --control PBS --accelerator gpu --devices 1 \
      "${force_args[@]}"
}

echo "[$(date '+%F %T')] START stage=$STAGE out=$OUT_ROOT"
case "$STAGE" in
  all) optimize; confirm ;;
  optimize) optimize ;;
  confirm) confirm ;;
  *) echo "ERROR: STAGE must be all|optimize|confirm" >&2; exit 2 ;;
esac
echo "[$(date '+%F %T')] COMPLETE stage=$STAGE"
