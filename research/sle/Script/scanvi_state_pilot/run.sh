#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/scanvi_state_pilot
ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_pilot_20261008
mkdir -p "$ROOT/logs"
exec > >(tee -a "$ROOT/logs/run.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 'rc=$?; echo "$(date -Is) EXIT status=$rc"' EXIT
export CUDA_VISIBLE_DEVICES=${GPU_ID:-7} OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8
PY=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
if [[ ! -s "$ROOT/ENCODING_COMPLETE.json" ]]; then /data/zyfeng/conda_envs/scvi_env/bin/python -u encode_sle.py; fi
if [[ ! -s "$ROOT/TRAIN_COMPLETE.json" ]]; then "$PY" -u pilot.py train; fi
if [[ ! -s "$ROOT/PREDICTION_COMPLETE.json" ]]; then "$PY" -u pilot.py predict; fi
if [[ ! -s "$ROOT/SENSITIVITY.json" ]]; then "$PY" -u sensitivity.py; fi
"$PY" -u report.py
