#!/usr/bin/env bash
set -euo pipefail
if [[ "${STAGE:-}" == state ]]; then exec bash /data/zyfeng/State/Script/sle_three_branch_20261013/run_state_parallel.sh; fi
cd /data/zyfeng/State/Script/sle_three_branch_20261013
ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013
mkdir -p "$ROOT/logs"
exec 9>"$ROOT/pipeline.lock"
flock -n 9 || { echo 'Pipeline already running'; exit 1; }
LOG="$ROOT/logs/pipeline.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
trap 'rc=$?; echo "$(date -Is) EXIT=$rc" | tee -a "$ROOT/STAGE_STATUS.log"' EXIT
export CUDA_VISIBLE_DEVICES=${GPU_ID:-7} OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
export MICRO_BATCH=8 BF16=1 STEPS=150000 STATE_PRELOAD_LATENT=1
SCVI=/data/zyfeng/conda_envs/scvi_env/bin/python
STATE=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
run() { local label=$1; shift; local free; free=$(df -PB1 "$ROOT" | awk 'NR==2{print $4}'); (( free > 80*1024*1024*1024 )) || { echo "Disk below 80GiB floor"; return 1; }; echo "$(date -Is) START $label" | tee -a "$ROOT/STAGE_STATUS.log"; "$@"; echo "$(date -Is) DONE $label" | tee -a "$ROOT/STAGE_STATUS.log"; }
[[ -f "$ROOT/checks/ENGINEERING_PASS.json" ]] || { echo "Reference engineering check has not passed"; exit 1; }
run initialize "$SCVI" -u initialize.py
case "${STAGE:-reference}" in
 reference_qc) run reference "$SCVI" -u reference_branches.py; run encode "$SCVI" -u encode_branches.py; run qc "$SCVI" -u compare_qc.py ;;
 reference) run reference "$SCVI" -u reference_branches.py ;;
 encode) run encode "$SCVI" -u encode_branches.py ;;
 qc) run qc "$SCVI" -u compare_qc.py ;;
 state)
  for b in unadapted mapping joint; do
   export ALLTYPE_ROOT="$ROOT/$b"
   run "$b/setup" "$STATE" -u state_common.py
   run "$b/train" "$STATE" -u state_train.py
   if [[ ! -f "$ALLTYPE_ROOT/state/PARSE_TEST_COMPLETE.json" ]]; then run "$b/parse" "$STATE" -u predict_parse.py; fi
   if [[ ! -f "$ALLTYPE_ROOT/state/sle/COMPLETE.json" ]]; then run "$b/sle" "$STATE" -u predict_sle.py; fi
  done
  run flare_rank "$SCVI" -u rank_flare.py ;;
 *) echo 'Supported stages: reference_qc, reference, encode, qc, state. Stage boundaries require review.'; exit 2 ;;
esac
