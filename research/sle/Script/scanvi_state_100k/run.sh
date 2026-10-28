#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/scanvi_state_100k
export STATE_RUN=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_100k_20261008
OLD=/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_pilot_20261008
mkdir -p "$STATE_RUN/logs"
exec > >(tee -a "$STATE_RUN/logs/pipeline.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 'rc=$?; echo "$(date -Is) PIPELINE_EXIT=$rc"' EXIT
exec 9>"$STATE_RUN/run.lock"
flock -n 9 || { echo 'Another pipeline holds the lock'; exit 1; }
export CUDA_VISIBLE_DEVICES=${GPU_ID:-7} OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8
PY=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
SCVI=/data/zyfeng/conda_envs/scvi_env/bin/python
EXT=/data/zyfeng/State/Script/scanvi_state_external
[[ -s "$STATE_RUN/PREFLIGHT_PASS.json" ]] || { echo 'Missing engineering audit'; exit 2; }
# Reuse immutable encoded SLE data rather than duplicate or re-encode it.
for name in sle_latent.npy sle_metadata.tsv.gz ENCODING_COMPLETE.json; do
  [[ -e "$STATE_RUN/$name" ]] || ln -s "$OLD/$name" "$STATE_RUN/$name"
done
"$PY" -u train.py
[[ -s "$STATE_RUN/PREDICTION_COMPLETE.json" ]] || "$PY" -u postprocess.py predict
[[ -s "$STATE_RUN/kang/PREDICTION_COMPLETE.json" ]] || "$PY" -u "$EXT/kang_predict.py"
[[ -s "$STATE_RUN/kang/DECODE_COMPLETE.json" ]] || "$SCVI" -u "$EXT/kang_decode.py"
[[ -s "$STATE_RUN/kang/MATCHED_BASELINE_COMPLETE.json" ]] || "$SCVI" -u "$EXT/decoder_matched_baseline.py"
[[ -s "$STATE_RUN/SENSITIVITY.json" ]] || "$PY" -u postprocess.py sensitivity
"$PY" -u report.py
