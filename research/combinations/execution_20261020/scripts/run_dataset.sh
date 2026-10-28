#!/usr/bin/env bash
set -Eeuo pipefail
E=$(cd "$(dirname "$0")/.." && pwd)
R=$(dirname "$E")
PY="$R/envs/modern_combo/bin/python"
DATASET=${1:?Norman or ComboSciPlex}; GPU=${2:?GPU index}
case "$DATASET" in Norman) MODEL=SAMS_VAE ;; ComboSciPlex) MODEL=CODEX ;; *) exit 2 ;; esac
export CUDA_VISIBLE_DEVICES=$GPU OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMBA_NUM_THREADS=4 PYTHONUNBUFFERED=1 WANDB_MODE=disabled
mkdir -p "$E/logs" "$E/$DATASET"
exec 8>"$E/$DATASET/formal_training.lock"
flock -n 8 || { echo "$DATASET already locked"; exit 1; }
trap 'rc=$?; echo "[$(date -Is)] dataset=$DATASET stage=${STAGE:-startup} EXIT=$rc"' EXIT
STAGE=environment_preflight
"$PY" -c 'import tabulate,torch; assert torch.cuda.is_available(); x=torch.ones((32,32),device="cuda"); assert (x@x).isfinite().all(); print("GPU",torch.cuda.get_device_name(0),"tabulate",tabulate.__version__,flush=True)'
STAGE=data_preflight
"$PY" -u "$E/scripts/prepare.py" --dataset "$DATASET"
"$PY" -u "$E/scripts/preflight_new.py" "$DATASET"
"$PY" -c "from pathlib import Path; p=Path('$E/$DATASET/engineering/$MODEL/singles'); assert all((p/(k+'_COMPLETE.json')).exists() for k in ['TRAIN','PREDICT','EVAL']), 'Engineering tests required'"
mapfile -t FOLDS < <("$PY" -c "import json; print('\n'.join(json.load(open('$E/$DATASET/shared/READY.json'))['folds']))")
for FOLD in "${FOLDS[@]}"; do
  "$PY" -c "import shutil; assert shutil.disk_usage('$E').free>20*2**30,'Below 20GiB disk floor'"
  RUN="$E/$DATASET/runs/$MODEL/$FOLD"
  STAGE="$FOLD/train_predict"
  if [[ ! -f "$RUN/PREDICT_COMPLETE.json" ]]; then
    "$PY" -u "$E/scripts/train.py" --dataset "$DATASET" --model "$MODEL" --fold "$FOLD" \
      2>&1 | tee "$E/logs/$DATASET.$MODEL.$FOLD.$(date +%Y%m%d_%H%M%S).log"
  fi
  STAGE="$FOLD/evaluate"
  if [[ ! -f "$RUN/EVAL_COMPLETE.json" ]]; then
    "$PY" -u "$E/scripts/evaluate.py" --dataset "$DATASET" --run "$RUN" \
      2>&1 | tee "$E/logs/$DATASET.$MODEL.$FOLD.eval.$(date +%Y%m%d_%H%M%S).log"
  fi
done
STAGE=summarize
"$PY" -u "$E/scripts/summarize.py" "$DATASET"
date -Is > "$E/$DATASET/PIPELINE_COMPLETE.txt"
