#!/usr/bin/env bash
set -euo pipefail

ACTION="${1:-}"
SCENARIOS_ARG="${2:-${SCENARIOS:-c2_managed_vs_healthy c4_managed_vs_healthy c3_flare_vs_managed}}"

case "${ACTION}" in
  prepare|qc|fit-anchor|apply-anchor|all-preflight)
    RUNNER="run_sle_state_hvg_cohort_preflight.sh"
    RUNNER_ACTION="${ACTION}"
    DOMAIN_MODE_VALUE=""
    ;;
  predict-mean-shift)
    RUNNER="run_sle_state_hvg_cohort_prediction.sh"
    RUNNER_ACTION=""
    DOMAIN_MODE_VALUE="mean_shift"
    ;;
  predict-unanchored)
    RUNNER="run_sle_state_hvg_cohort_prediction.sh"
    RUNNER_ACTION=""
    DOMAIN_MODE_VALUE="unanchored"
    ;;
  healthy-heterogeneity)
    RUNNER="run_sle_healthy_donor_heterogeneity.sh"
    RUNNER_ACTION=""
    DOMAIN_MODE_VALUE=""
    ;;
  *)
    cat >&2 <<'EOF'
Usage: bash launch_sle_state_hvg_cohort_step.sh ACTION ["SCENARIO ..."]

Actions:
  prepare
  qc
  fit-anchor
  apply-anchor
  all-preflight
  predict-mean-shift
  predict-unanchored
  healthy-heterogeneity
EOF
    exit 2
    ;;
esac

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm}"
LOG_DIR="${OUT_ROOT}/logs"
TIMESTAMP="$(date +%Y%m%d_%H%M%S)"
SCENARIO_TAG="$(printf '%s' "${SCENARIOS_ARG}" | tr ' /' '__' | tr -cd '[:alnum:]_.-')"
LOG="${LOG_DIR}/${ACTION}.${SCENARIO_TAG}.${TIMESTAMP}.nohup.log"
PID_FILE="${LOG_DIR}/${ACTION}.${SCENARIO_TAG}.${TIMESTAMP}.pid"
LAUNCH_MANIFEST="${LOG_DIR}/launch_manifest.tsv"

mkdir -p "${LOG_DIR}"

if [[ -n "${DOMAIN_MODE_VALUE}" ]]; then
  nohup env \
    PYTHONUNBUFFERED=1 \
    OUT_ROOT="${OUT_ROOT}" \
    SCENARIOS="${SCENARIOS_ARG}" \
    DOMAIN_MODE="${DOMAIN_MODE_VALUE}" \
    bash "${SCRIPT_DIR}/${RUNNER}" \
    > "${LOG}" 2>&1 &
else
  nohup env \
    PYTHONUNBUFFERED=1 \
    OUT_ROOT="${OUT_ROOT}" \
    SCENARIOS="${SCENARIOS_ARG}" \
    bash "${SCRIPT_DIR}/${RUNNER}" "${RUNNER_ACTION}" \
    > "${LOG}" 2>&1 &
fi

PID=$!
printf '%s\n' "${PID}" > "${PID_FILE}"

if [[ ! -e "${LAUNCH_MANIFEST}" ]]; then
  printf 'timestamp\taction\tscenarios\tpid\tnohup_log\tpid_file\n' > "${LAUNCH_MANIFEST}"
fi
printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
  "$(date '+%F %T')" "${ACTION}" "${SCENARIOS_ARG}" "${PID}" "${LOG}" "${PID_FILE}" \
  >> "${LAUNCH_MANIFEST}"

echo "started action=${ACTION}"
echo "scenarios=${SCENARIOS_ARG}"
echo "pid=${PID}"
echo "nohup_log=${LOG}"
echo "pid_file=${PID_FILE}"
echo "launch_manifest=${LAUNCH_MANIFEST}"
echo "follow_log: tail -f ${LOG}"
