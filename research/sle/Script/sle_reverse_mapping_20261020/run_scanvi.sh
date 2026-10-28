#!/usr/bin/env bash
set -Eeuo pipefail
HERE=/data/zyfeng/State/Script/sle_reverse_mapping_20261020
ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/parse_to_sle_scanvi_20261020
PY=/data/zyfeng/conda_envs/scvi_env/bin/python
mkdir -p "$ROOT/logs"
exec 9>"$ROOT/pipeline.lock"
flock -n 9 || { echo 'Another reverse mapping pipeline holds the lock'; exit 1; }
export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-2}
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMBA_NUM_THREADS=4 PYTHONUNBUFFERED=1
exec > >(tee -a "$ROOT/logs/pipeline.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 's=$?; echo "[$(date -Is)] ERROR line=$LINENO status=$s"; exit "$s"' ERR
cd "$HERE"
echo "[$(date -Is)] START GPU=$CUDA_VISIBLE_DEVICES"
"$PY" -u scanvi_reverse.py prepare
"$PY" -u scanvi_reverse.py train
"$PY" -u plot_scanvi_reverse.py
echo "[$(date -Is)] COMPLETE"
