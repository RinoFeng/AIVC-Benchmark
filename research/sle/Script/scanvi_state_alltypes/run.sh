#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/scanvi_state_alltypes
export ALLTYPE_ROOT=${ALLTYPE_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_alltypes_20261008}
mkdir -p "$ALLTYPE_ROOT/logs"
exec > >(tee -a "$ALLTYPE_ROOT/logs/pipeline.$(date +%Y%m%d_%H%M%S).log") 2>&1
exec 9>"$ALLTYPE_ROOT/pipeline.lock"
flock -n 9 || { echo 'Another pipeline holds this root'; exit 1; }
trap 'rc=$?; printf "%s EXIT=%s\n" "$(date -Is)" "$rc"; printf "%s EXIT=%s\n" "$(date -Is)" "$rc" >> "$ALLTYPE_ROOT/STAGE_STATUS.log"' EXIT
export CUDA_VISIBLE_DEVICES=${GPU_ID:-7}
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
export MICRO_BATCH=${MICRO_BATCH:-8} BF16=${BF16:-1} STEPS=${STEPS:-150000}
SCVI=/data/zyfeng/conda_envs/scvi_env/bin/python
STATE=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
stage=${STAGE:-all}
runstage() { echo "$(date -Is) START $1" | tee -a "$ALLTYPE_ROOT/STAGE_STATUS.log"; local name=$1; shift; "$@"; echo "$(date -Is) DONE $name" | tee -a "$ALLTYPE_ROOT/STAGE_STATUS.log"; }
if [[ ! -f "$ALLTYPE_ROOT/audit/contract.json" ]]; then runstage audit "$SCVI" -u audit.py; fi
case "$stage" in
 audit) ;;
 prepare) runstage prepare "$SCVI" -u prepare.py ;;
 reference) runstage reference "$SCVI" -u reference.py ;;
 encode) runstage encode "$SCVI" -u encode.py ;;
 qc) runstage qc "$SCVI" -u qc.py ;;
 state) runstage state_setup "$STATE" -u state_common.py; runstage state_train "$STATE" -u state_train.py ;;
 parse_test) runstage parse_test "$STATE" -u predict_parse.py ;;
 sle) runstage sle_exploratory "$STATE" -u predict_sle.py ;;
 all)
  runstage prepare "$SCVI" -u prepare.py
  runstage reference "$SCVI" -u reference.py
  runstage encode "$SCVI" -u encode.py
  runstage qc "$SCVI" -u qc.py
  runstage state_setup "$STATE" -u state_common.py
  runstage state_train "$STATE" -u state_train.py
  if [[ ! -f "$ALLTYPE_ROOT/state/PARSE_TEST_COMPLETE.json" ]]; then runstage parse_test "$STATE" -u predict_parse.py; fi
  echo 'Internal training/evaluation complete. SLE ranking is a separate explicit exploratory stage: STAGE=sle.'
  ;;
 *) echo "Unknown STAGE=$stage" >&2; exit 2 ;;
esac
