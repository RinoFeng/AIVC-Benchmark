#!/usr/bin/env bash
set -uo pipefail
O=$(cd "$(dirname "$0")/.." && pwd)
PY="$O/../envs/modern_combo/bin/python"
mkdir -p "$O/logs"
exec > >(tee "$O/logs/rerun.$(date +%Y%m%d_%H%M%S).log") 2>&1
failed=0
for model in SAMS_VAE scDisInFact CODEX; do
  echo "[$(date -Is)] engineering check: $model (not formal training)"
  "$PY" -u "$O/scripts/pbmc_engineering.py" "$model" || failed=1
done
"$PY" -u "$O/scripts/check_codex_fix.py" || failed=1
echo "[$(date -Is)] completed, failure_flag=$failed"
exit "$failed"
