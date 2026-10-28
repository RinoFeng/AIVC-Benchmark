#!/usr/bin/env bash
set -Eeuo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
DATASET=${1:?Usage: run_codex.sh PBMC|ComboSciPlex}
case "$DATASET" in PBMC|ComboSciPlex) ;; *) exit 2 ;; esac
PY=/data/zyfeng/CellFlow/combination_resources_20261012/envs/modern_combo/bin/python
mkdir -p "$ROOT/logs"
exec 9>"$ROOT/$DATASET.CODEX.launch.lock"
flock -n 9 || { echo "Already running: $DATASET CODEX"; exit 3; }
exec > >(tee -a "$ROOT/logs/CODEX_${DATASET}.pipeline.log") 2>&1
trap 'code=$?; echo "[$(date -Is)] ERROR line=$LINENO exit=$code dataset=$DATASET fold=${fold:-preflight}"; exit "$code"' ERR
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
test -f "$ROOT/$DATASET/shared/READY.json"
test -f "$ROOT/$DATASET/engineering/CODEX/singles/SMOKE_PASS.json"
mapfile -t folds < <("$PY" -c 'import json,sys; print("\n".join(json.load(open(sys.argv[1]))["folds"]))' "$ROOT/$DATASET/shared/READY.json")
for fold in "${folds[@]}"; do
  echo "[$(date -Is)] START CODEX $DATASET/$fold GPU=${CUDA_VISIBLE_DEVICES:-unset}"
  "$PY" -u "$ROOT/scripts/train_codex.py" --dataset "$DATASET" --fold "$fold" \
    >> "$ROOT/logs/CODEX_${DATASET}_${fold}.train.log" 2>&1
  "$PY" -u "$ROOT/scripts/evaluate.py" --dataset "$DATASET" --fold "$fold" \
    --run "$ROOT/$DATASET/runs/CODEX/$fold" >> "$ROOT/logs/CODEX_${DATASET}_${fold}.eval.log" 2>&1
  "$PY" "$ROOT/scripts/summarize.py"
  echo "[$(date -Is)] COMPLETE CODEX $DATASET/$fold"
done
echo "[$(date -Is)] ALL_COMPLETE CODEX $DATASET"
