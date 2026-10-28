#!/usr/bin/env bash
set -euo pipefail

MODE="${1:-}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_pilot}"

usage() {
  cat <<'EOF'
Usage:
  bash launch_sle_state_hvg_pilot.sh preflight  # Stage 0-2
  bash launch_sle_state_hvg_pilot.sh predict    # Stage 3-5
  bash launch_sle_state_hvg_pilot.sh all        # Stage 0-5, not recommended initially

The launcher creates OUT_ROOT/logs before nohup redirection and prints PID/log paths.
Environment overrides accepted by run_sle_state_hvg_pilot.sh remain available.
EOF
}

case "${MODE}" in
  preflight) start_stage=0; stop_stage=2 ;;
  predict) start_stage=3; stop_stage=5 ;;
  all) start_stage=0; stop_stage=5 ;;
  -h|--help|help|"") usage; exit 0 ;;
  *) echo "Unknown mode: ${MODE}" >&2; usage >&2; exit 2 ;;
esac

mkdir -p "${OUT_ROOT}/logs"
timestamp="$(date +%Y%m%d_%H%M%S)"
log="${OUT_ROOT}/logs/${MODE}.${timestamp}.nohup.log"
pid_file="${OUT_ROOT}/logs/${MODE}.${timestamp}.pid"

nohup env \
  START_STAGE="${start_stage}" \
  STOP_STAGE="${stop_stage}" \
  OUT_ROOT="${OUT_ROOT}" \
  bash "${SCRIPT_DIR}/run_sle_state_hvg_pilot.sh" \
  > "${log}" 2>&1 &
pid=$!
printf '%s\n' "${pid}" > "${pid_file}"

echo "started mode=${MODE} pid=${pid}"
echo "log=${log}"
echo "pid_file=${pid_file}"

