#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=/data/zyfeng/State/Script/sle_external_validation
INPUT_ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_gene_space_ablation_20260924/data/balanced6000
ROOT=${ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_joint_reference_20260928}
PYTHON=${SCVI_PYTHON:-/data/zyfeng/conda_envs/scvi_env/bin/python}
GPU_ID=${GPU_ID:-6}
STAGE=${STAGE:-all}
export CUDA_VISIBLE_DEVICES="$GPU_ID"
export OMP_NUM_THREADS=${BLAS_THREADS:-8}
export OPENBLAS_NUM_THREADS=${BLAS_THREADS:-8}
export MKL_NUM_THREADS=${BLAS_THREADS:-8}
export NUMEXPR_NUM_THREADS=${BLAS_THREADS:-8}
export MPLCONFIGDIR="$ROOT/.mplconfig"
mkdir -p "$ROOT/logs" "$MPLCONFIGDIR" "$ROOT/models/latent_128"
LOG="$ROOT/logs/${STAGE}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
trap 'rc=$?; echo "[$(date "+%F %T")] EXIT status=$rc log=$LOG"; exit "$rc"' EXIT
echo "[$(date '+%F %T')] START stage=$STAGE gpu=$GPU_ID root=$ROOT"

train() {
  "$PYTHON" -u "$SCRIPT_DIR/train_sle_joint_reference.py" \
    --parse-adata "$INPUT_ROOT/parse_response_retention.h5ad" \
    --sle-adata "$INPUT_ROOT/sle_query.h5ad" \
    --outdir "$ROOT/models/latent_128" --parse-fit "${PARSE_FIT:-pbs}" \
    --sle-to-parse-ratio "${SLE_RATIO:-3}" \
    --latent-dim 128 --scvi-epochs "${SCVI_EPOCHS:-100}" \
    --scanvi-epochs "${SCANVI_EPOCHS:-30}" --batch-size "${BATCH_SIZE:-1024}"
  ln -sfn "$ROOT/models/latent_128/parse_latent_scanvi.npy" \
    "$ROOT/models/latent_128/latent_scanvi.npy"
}

evaluate() {
  test -s "$ROOT/models/latent_128/COMPLETE.json"
  test -e "$ROOT/models/latent_128/latent_scanvi.npy" || \
    ln -s "$ROOT/models/latent_128/parse_latent_scanvi.npy" "$ROOT/models/latent_128/latent_scanvi.npy"
  "$PYTHON" -u "$SCRIPT_DIR/evaluate_parse_scanvi_response_retention.py" \
    --adata "$INPUT_ROOT/parse_response_retention.h5ad" \
    --latent-root "$ROOT/models" --outdir "$ROOT/parse_evaluation" \
    --control PBS --min-group-cells 16 --seed 42
  "$PYTHON" -u "$SCRIPT_DIR/evaluate_sle_joint_reference.py" \
    --model-dir "$ROOT/models/latent_128" --parse-evaluation "$ROOT/parse_evaluation" \
    --outdir "$ROOT/joint_validation" --qc-cap-per-celltype 2000 --seed 42
}

case "$STAGE" in
  train) train ;;
  evaluate) evaluate ;;
  all) train; evaluate ;;
  *) echo "Invalid STAGE=$STAGE" >&2; exit 2 ;;
esac
