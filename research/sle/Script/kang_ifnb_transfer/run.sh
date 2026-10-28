#!/usr/bin/env bash
set -euo pipefail
ROOT=/data/zyfeng/State/results/kang_ifnb_transfer_20261008
SCRIPT=/data/zyfeng/State/Script/kang_ifnb_transfer
export CUDA_VISIBLE_DEVICES="${GPU_ID:-7}"
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
export PYTHONPATH=/data/zyfeng/State/git_clone/state/src:/data/zyfeng/State/Script/sle_external_validation
mkdir -p "$ROOT/logs"
exec > >(tee -a "$ROOT/logs/run.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 'echo "FAILED stage=${stage:-download} line=$LINENO exit=$?"' ERR
for stage in ${STAGES:-prepare hvg encode se evaluate}; do
 echo "[$(date -Is)] START $stage"
 /home/ziyao_feng/miniforge3/envs/state_env/bin/python -u "$SCRIPT/analyze.py" "$stage"
 echo "[$(date -Is)] DONE $stage"
done
if [[ " ${STAGES:-prepare hvg encode se evaluate} " == *" evaluate "* ]]; then
 /home/ziyao_feng/miniforge3/envs/state_env/bin/python -u "$SCRIPT/supplement.py"
 if [[ -s "$ROOT/se_inference_positive_control.csv" && -s "$ROOT/inference_missing_feature_stress.csv" ]]; then
  /home/ziyao_feng/miniforge3/envs/state_env/bin/python -u "$SCRIPT/write_report.py"
 else
  echo 'Report waits for check_inference.py (normal and MASK_MISSING=1) and check_se_inference.py.'
 fi
fi
if [[ " ${STAGES:-prepare hvg encode se evaluate} " == *" evaluate "* && -s "$ROOT/Kang_IFNB_transfer_report_zh.md" ]]; then
 /home/ziyao_feng/miniforge3/envs/state_env/bin/python -u "$SCRIPT/validate.py"
fi
