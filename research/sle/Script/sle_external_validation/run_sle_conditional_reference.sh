#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=/data/zyfeng/State/Script/sle_external_validation
INPUT_ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_gene_space_ablation_20260924/data/balanced6000
BASELINE=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_gene_space_ablation_20260924/balanced6000/evaluation
SCVI_INIT=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_joint_reference_allpert_20260928/models/latent_128/scvi_model
ROOT=${ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_conditional_reference_20260929}
PYTHON=${SCVI_PYTHON:-/data/zyfeng/conda_envs/scvi_env/bin/python}
STAGE=${STAGE:-all}
GPU_ID=${GPU_ID:-6}
export CUDA_VISIBLE_DEVICES="$GPU_ID"
export OMP_NUM_THREADS=${BLAS_THREADS:-8}
export OPENBLAS_NUM_THREADS=${BLAS_THREADS:-8}
export MKL_NUM_THREADS=${BLAS_THREADS:-8}
export NUMEXPR_NUM_THREADS=${BLAS_THREADS:-8}
export MPLCONFIGDIR="$ROOT/.mplconfig"
mkdir -p "$ROOT/logs" "$MPLCONFIGDIR"
LOG="$ROOT/logs/${STAGE}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
trap 'rc=$?; echo "[$(date "+%F %T")] EXIT status=$rc log=$LOG"; exit "$rc"' EXIT
echo "[$(date '+%F %T')] START stage=$STAGE root=$ROOT gpu=$GPU_ID"

run_candidates() {
  for scale in 1 5; do
    name="scale${scale}"
    dir="$ROOT/$name"
    mkdir -p "$dir/models/latent_128"
    if [[ ! -s "$dir/models/latent_128/COMPLETE.json" ]]; then
      "$PYTHON" -u "$SCRIPT_DIR/train_sle_conditional_adversarial.py" \
        --parse-adata "$INPUT_ROOT/parse_response_retention.h5ad" \
        --sle-adata "$INPUT_ROOT/sle_query.h5ad" \
        --scvi-init-model "$SCVI_INIT" \
        --outdir "$dir/models/latent_128" \
        --cap-per-domain-celltype 9000 \
        --adversarial-scale "$scale" --scanvi-epochs 30 --batch-size 1024
    fi
    ln -sfn "$dir/models/latent_128/parse_latent_scanvi.npy" \
      "$dir/models/latent_128/latent_scanvi.npy"
    "$PYTHON" -u "$SCRIPT_DIR/evaluate_parse_scanvi_response_retention.py" \
      --adata "$INPUT_ROOT/parse_response_retention.h5ad" \
      --latent-root "$dir/models" --outdir "$dir/parse_evaluation" \
      --control PBS --min-group-cells 16 --seed 42
    "$PYTHON" -u "$SCRIPT_DIR/evaluate_sle_conditional_candidate.py" \
      --model-dir "$dir/models/latent_128" --parse-evaluation "$dir/parse_evaluation" \
      --baseline-evaluation "$BASELINE" --outdir "$dir/selection" --seed 42
  done
  "$PYTHON" -u "$SCRIPT_DIR/select_sle_conditional_candidate.py" --root "$ROOT"
}

run_frozen_test() {
  [[ -s "$ROOT/FROZEN_SELECTION.json" ]] || { echo 'Frozen selection missing' >&2; exit 2; }
  selected="$($PYTHON - "$ROOT/FROZEN_SELECTION.json" <<'PY'
import json,sys
print(json.load(open(sys.argv[1]))['selected'] or '')
PY
)"
  if [[ -z "$selected" ]]; then
    echo 'No candidate passed selection gate; Parse test/C4 correctly skipped'
    return
  fi
  echo "[$(date '+%F %T')] Frozen candidate=$selected; now inspect Parse test and C4"
  "$PYTHON" -u "$SCRIPT_DIR/evaluate_sle_joint_reference.py" \
    --model-dir "$ROOT/$selected/models/latent_128" \
    --parse-evaluation "$ROOT/$selected/parse_evaluation" \
    --outdir "$ROOT/$selected/frozen_validation" --qc-cap-per-celltype 2000 --seed 42
}

case "$STAGE" in
  candidates) run_candidates ;;
  frozen_test) run_frozen_test ;;
  all) run_candidates; run_frozen_test ;;
  *) echo "Invalid STAGE=$STAGE" >&2; exit 2 ;;
esac
