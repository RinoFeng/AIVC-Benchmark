#!/usr/bin/env bash
set -Eeuo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PY="$ROOT/../envs/modern_combo/bin/python"
mkdir -p "$ROOT/logs"
exec 9>"$ROOT/review.lock"
flock -n 9 || { echo "Review already running"; exit 1; }
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 PYTHONUNBUFFERED=1
export MPLCONFIGDIR="$ROOT/.mplconfig"
mkdir -p "$MPLCONFIGDIR"
stamp=$(TZ=Asia/Shanghai date +%Y%m%d_%H%M%S)
stage=audit
trap 'rc=$?; printf "%s stage=%s exit=%s\n" "$(TZ=Asia/Shanghai date -Is)" "$stage" "$rc" | tee "$ROOT/logs/last_exit.txt"' EXIT
"$PY" "$ROOT/scripts/audit_and_summarize.py" 2>&1 | tee "$ROOT/logs/audit.$stamp.log"
stage=oneil
if [[ ! -f "$ROOT/oneil/COMPLETE.json" ]]; then
  "$PY" "$ROOT/scripts/oneil_baselines.py" 2>&1 | tee "$ROOT/logs/oneil.$stamp.log"
else
  echo "Reuse completed frozen ONeil run; validation will check contract/code hashes"
fi
stage=report
"$PY" "$ROOT/scripts/build_report.py" 2>&1 | tee "$ROOT/logs/report.$stamp.log"
stage=validation
"$PY" "$ROOT/scripts/validate_review.py" 2>&1 | tee "$ROOT/logs/validate.$stamp.log"
stage=complete
