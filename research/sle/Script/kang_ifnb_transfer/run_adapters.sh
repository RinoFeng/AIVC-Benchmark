#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/kang_ifnb_transfer
OUT=/data/zyfeng/State/results/kang_ifnb_transfer_20261008/adapter_lodo
mkdir -p "$OUT"
exec > >(tee -a "$OUT/run.$(date +%Y%m%d_%H%M%S).log") 2>&1
export CUDA_VISIBLE_DEVICES=${GPU_ID:-7} OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
PY=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
for stage in ST_HVG ST_SE evaluate; do
  echo "$(date -Is) START $stage"
  "$PY" -u adapter_pilot.py "$stage"
done
"$PY" -u report_adapters.py
