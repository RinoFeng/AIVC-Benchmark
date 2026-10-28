#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/sle_se_adapter_retrain_20261015
R=/data/zyfeng/State/results/sle_external_validation_20260831/se_adapter_retrain_20261015
: "${BRANCH:?}" "${GPU_ID:?}"
mkdir -p "$R/$BRANCH/logs"
exec 8>"$R/$BRANCH/worker.lock"; flock -n 8 || exit 2
LOG="$R/$BRANCH/logs/worker.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
trap 'rc=$?; echo "$(date -Is) EXIT=$rc" >> "$R/$BRANCH/STATUS.log"' EXIT
export CUDA_VISIBLE_DEVICES="$GPU_ID" OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
export MICRO_BATCH=8 STEPS=150000 BF16=1
P=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
for stage in state_train predict_parse; do
 echo "$(date -Is) START $stage" | tee -a "$R/$BRANCH/STATUS.log"
 "$P" -u "$stage.py"
 echo "$(date -Is) DONE $stage" | tee -a "$R/$BRANCH/STATUS.log"
done
while [[ ! -f "$R/flare/COMPLETE.json" ]]; do
 [[ ! -f "$R/flare.failed" ]] || { echo 'Flare encoding failed; training and Parse evaluation retained'; exit 1; }
 echo "$(date -Is) WAIT frozen Flare encoding"; sleep 60
done
"$P" -u predict_sle.py
echo "$(date -Is) ALL_COMPLETE" | tee -a "$R/$BRANCH/STATUS.log"
