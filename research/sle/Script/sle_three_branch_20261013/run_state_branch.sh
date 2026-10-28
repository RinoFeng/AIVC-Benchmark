#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/sle_three_branch_20261013
ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013
export BRANCH=${BRANCH:?Set BRANCH} GPU_ID=${GPU_ID:?Set GPU_ID}
case "$BRANCH" in unadapted|mapping|joint) ;; *) exit 2 ;; esac
export ALLTYPE_ROOT="$ROOT/$BRANCH"
mkdir -p "$ALLTYPE_ROOT/logs"
exec 8>"$ALLTYPE_ROOT/state.lock"
flock -n 8 || { echo "Duplicate State worker: $BRANCH"; exit 1; }
LOG="$ALLTYPE_ROOT/logs/state_worker.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
STATUS="$ALLTYPE_ROOT/STATE_STATUS.log"
trap 'rc=$?; echo "$(date -Is) EXIT=$rc branch=$BRANCH GPU=$GPU_ID" | tee -a "$STATUS"' EXIT
export CUDA_VISIBLE_DEVICES="$GPU_ID" OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
export MICRO_BATCH=8 BF16=1 STEPS=150000 STATE_PRELOAD_LATENT=1
STATE=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
SCVI=/data/zyfeng/conda_envs/scvi_env/bin/python
run() {
 local name=$1; shift
 local free; free=$(df -PB1 "$ROOT" | awk 'NR==2{print $4}')
 (( free > 80*1024*1024*1024 )) || { echo 'Disk below 80GiB floor'; return 1; }
 echo "$(date -Is) START $name branch=$BRANCH GPU=$GPU_ID" | tee -a "$STATUS"
 "$@"
 echo "$(date -Is) DONE $name branch=$BRANCH GPU=$GPU_ID" | tee -a "$STATUS"
}
echo "$(date -Is) WORKER_STARTED branch=$BRANCH GPU=$GPU_ID" | tee -a "$STATUS"
wait_start=$SECONDS
if [[ "$BRANCH" != joint ]]; then
 until [[ -f "$ROOT/comparison/COMPLETE.json" ]]; do
  if (( SECONDS-wait_start > ${WAIT_LIMIT_SECONDS:-172800} )); then echo 'Reference wait timeout'; exit 1; fi
  if (( SECONDS-wait_start > 120 )) && flock -n "$ROOT/pipeline.lock" -c true; then echo 'Reference lock free but QC incomplete; inspect reference logs'; exit 1; fi
  if [[ -f "$ROOT/parallel_reference.failed" ]]; then echo 'Reference pipeline failed; stop waiting'; exit 1; fi
  echo "$(date -Is) WAIT reference/encoding/matched QC" | tee -a "$STATUS"
  sleep "${POLL_SECONDS:-60}"
 done
fi
run input_validation "$SCVI" -u state_ready.py
run setup "$STATE" -u state_common.py
run train "$STATE" -u state_train.py
if [[ ! -f "$ALLTYPE_ROOT/state/PARSE_TEST_COMPLETE.json" ]]; then run parse_eval "$STATE" -u predict_parse.py; fi
if [[ ! -f "$ALLTYPE_ROOT/state/sle/COMPLETE.json" ]]; then run sle90 "$STATE" -u predict_sle.py; fi
echo "$(date -Is) BRANCH_COMPLETE branch=$BRANCH" | tee -a "$STATUS"
