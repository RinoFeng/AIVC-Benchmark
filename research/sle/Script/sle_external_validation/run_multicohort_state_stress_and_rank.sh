#!/usr/bin/env bash
set -euo pipefail
SCRIPT=/data/zyfeng/State/Script/sle_external_validation
PYTHON=${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}
ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/multicohort_full_se_20260907
ARGS=()
if [[ ${ALL_90:-1} == 1 ]]; then
  ARGS+=(--all-90)
  OUT=$ROOT/state_output_stress_90_20260909
else
  OUT=$ROOT/state_output_stress_pilot_20260909
fi
mkdir -p "$OUT"
exec > >(tee -a "$OUT/pipeline.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 'rc=$?; echo "[$(date -Is)] exit_code=$rc"' EXIT
export MPLCONFIGDIR=${MPLCONFIGDIR:-/tmp/sle_state_stress_mpl}
echo "[$(date -Is)] frozen State stress and ranking; no training; output=$OUT"
"$PYTHON" -u "$SCRIPT/run_multicohort_state_stress.py" "${ARGS[@]}"
"$PYTHON" -u "$SCRIPT/analyze_multicohort_state_stress.py" "${ARGS[@]}"
echo "[$(date -Is)] completed"
