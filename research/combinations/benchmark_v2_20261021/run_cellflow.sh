#!/usr/bin/env bash
set -Eeuo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PY=/home/ziyao_feng/miniforge3/envs/cellflow/bin/python
EVALPY=/data/zyfeng/CellFlow/combination_resources_20261012/envs/modern_combo/bin/python
mkdir -p "$ROOT/logs"
exec 9>"$ROOT/PBMC.CellFlow.launch.lock"
flock -n 9 || { echo 'CellFlow already running'; exit 3; }
exec > >(tee -a "$ROOT/logs/CellFlow_PBMC.pipeline.log") 2>&1
trap 'code=$?; echo "[$(date -Is)] ERROR line=$LINENO exit=$code fold=${fold:-preflight}"; exit "$code"' ERR
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export PYTHONPATH=/data/zyfeng/CellFlow/git_clone/cellflow/src${PYTHONPATH:+:$PYTHONPATH}
test -f "$ROOT/PBMC/shared/READY.json"
test -f "$ROOT/PBMC/engineering/CellFlow/singles/SMOKE_PASS.json"
test -f "$ROOT/audit/pca_de_calibration/COMPLETE.json"
mapfile -t folds < <("$EVALPY" -c 'import json,sys; print("\n".join(json.load(open(sys.argv[1]))["folds"]))' "$ROOT/PBMC/shared/READY.json")
for fold in "${folds[@]}"; do
  echo "[$(date -Is)] START CellFlow PBMC/$fold GPU=${CUDA_VISIBLE_DEVICES:-unset}"
  "$PY" -u "$ROOT/scripts/train_cellflow.py" --fold "$fold" >> "$ROOT/logs/CellFlow_PBMC_${fold}.train.log" 2>&1
  for budget in budget100k selected500k; do
    "$EVALPY" -u "$ROOT/scripts/evaluate.py" --dataset PBMC --fold "$fold" \
      --run "$ROOT/PBMC/runs/CellFlow/$fold/$budget" >> "$ROOT/logs/CellFlow_PBMC_${fold}_${budget}.eval.log" 2>&1
  done
  "$EVALPY" "$ROOT/scripts/summarize.py"
  echo "[$(date -Is)] COMPLETE CellFlow PBMC/$fold"
done
echo "[$(date -Is)] ALL_COMPLETE CellFlow PBMC"
