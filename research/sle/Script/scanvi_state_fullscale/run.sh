#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/scanvi_state_fullscale
export STATE_RUN=${STATE_RUN:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_fullscale_20261008}
mkdir -p "$STATE_RUN/logs"
exec > >(tee -a "$STATE_RUN/logs/pipeline.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 'rc=$?; echo "$(date -Is) PIPELINE_EXIT=$rc"' EXIT
exec 9>"$STATE_RUN/run.lock"
flock -n 9 || { echo 'Another run holds this output lock'; exit 1; }
export CUDA_VISIBLE_DEVICES=${GPU_ID:?Set GPU_ID to an available GPU}
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
export PYTHONPATH="$PWD:/data/zyfeng/State/Script/scanvi_state_external:${PYTHONPATH:-}"
PY=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
SCVI=/data/zyfeng/conda_envs/scvi_env/bin/python
printf 'START %s STATE_RUN=%s GPU_ID=%s\n' "$(date -Is)" "$STATE_RUN" "$GPU_ID"
if [[ ${RUN_ENCODE:-1} == 1 ]]; then "$SCVI" -u encode.py; fi
if [[ ${RUN_TRAIN:-1} == 1 ]]; then "$PY" -u train.py; fi
if [[ ${RUN_PARSE_TEST:-1} == 1 || ${RUN_KANG:-1} == 1 ]]; then [[ -f "$STATE_RUN/TRAIN_COMPLETE.json" ]] || { echo "Training incomplete; refusing final evaluation"; exit 2; }; fi
if [[ ${RUN_PARSE_TEST:-1} == 1 && ! -f "$STATE_RUN/PARSE_TEST_COMPLETE.json" ]]; then "$PY" -u predict_parse.py; fi
if [[ ${RUN_KANG:-1} == 1 ]]; then
  if [[ ! -f "$STATE_RUN/kang/PREDICTION_COMPLETE.json" ]]; then "$PY" -u kang_predict.py; fi
  if [[ ! -f "$STATE_RUN/kang/DECODE_COMPLETE.json" ]]; then "$SCVI" -u kang_decode.py; fi
  if [[ ! -f "$STATE_RUN/kang/MATCHED_BASELINE_COMPLETE.json" ]]; then "$SCVI" -u decoder_matched_baseline.py; fi
fi
echo "$(date -Is) requested stages complete"
