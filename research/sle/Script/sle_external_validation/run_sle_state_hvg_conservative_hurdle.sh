#!/usr/bin/env bash
set -euo pipefail

ACTION="${1:-}"
case "${ACTION}" in fit|apply|predict|all) ;; *) echo "Usage: bash $0 {fit|apply|predict|all}" >&2; exit 2 ;; esac
PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm}"
SCENARIO="${SCENARIO:-c2_managed_vs_healthy}"
ROOT="${OUT_ROOT}/${SCENARIO}"
HURDLE_ROOT="${ROOT}/anchor_conservative_hurdle"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv}"
PARSE_PROFILE_CACHE="${PARSE_PROFILE_CACHE:-${OUT_ROOT}/cache/parse_pbs_train8_detection_aware_profiles.npz}"
FORCE_FIT="${FORCE_FIT:-0}"
FORCE_APPLY="${FORCE_APPLY:-0}"
STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-8}"
mkdir -p "${OUT_ROOT}/logs" "${HURDLE_ROOT}"
LOG="${OUT_ROOT}/logs/conservative_hurdle_${ACTION}.${SCENARIO}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
echo "canonical_log=${LOG} action=${ACTION} scenario=${SCENARIO} host=$(hostname) pid=$$"

require_gate() {
  "${PYTHON}" -c 'import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d["validation_pass"] else 3)' \
    "${HURDLE_ROOT}/anchor_summary.json"
}
fit_hurdle() {
  if [[ -s "${HURDLE_ROOT}/anchor_summary.json" && "${FORCE_FIT}" != "1" ]]; then
    echo "reuse hurdle fit=${HURDLE_ROOT}/anchor_summary.json"; return
  fi
  "${PYTHON}" "${SCRIPT_DIR}/fit_sle_parse_conservative_hurdle_anchor.py" \
    --sle-reference "${ROOT}/prepared/reference_real.h5ad" \
    --parse-profile-cache "${PARSE_PROFILE_CACHE}" \
    --gene-list "${GENE_LIST}" --gene-mapping "${ROOT}/prepared/gene_mapping.tsv" \
    --outdir "${HURDLE_ROOT}"
}
apply_hurdle() {
  require_gate
  mkdir -p "${HURDLE_ROOT}/state_input"
  if [[ "${FORCE_APPLY}" == "1" || ! -s "${HURDLE_ROOT}/state_input/train_data.h5ad" ]]; then
    "${PYTHON}" "${SCRIPT_DIR}/apply_sle_conservative_hurdle_mapping.py" \
      --input-h5ad "${ROOT}/prepared/state_input/train_data.h5ad" \
      --anchor "${HURDLE_ROOT}/healthy_parse_conservative_hurdle_anchor.npz" \
      --output-h5ad "${HURDLE_ROOT}/state_input/train_data.h5ad" \
      --audit-tsv "${HURDLE_ROOT}/state_input_application_audit.tsv"
    "${PYTHON}" "${SCRIPT_DIR}/apply_sle_conservative_hurdle_mapping.py" \
      --input-h5ad "${ROOT}/prepared/reference_real.h5ad" \
      --anchor "${HURDLE_ROOT}/healthy_parse_conservative_hurdle_anchor.npz" \
      --output-h5ad "${HURDLE_ROOT}/reference_real_mapped.h5ad" \
      --audit-tsv "${HURDLE_ROOT}/reference_application_audit.tsv"
  fi
  sed "s|${ROOT}/prepared/state_input|${HURDLE_ROOT}/state_input|g" \
    "${ROOT}/prepared/sle_state_external.toml" > "${HURDLE_ROOT}/sle_state_external.toml"
}
predict_hurdle() {
  require_gate
  OUT_ROOT="${OUT_ROOT}" SCENARIOS="${SCENARIO}" DOMAIN_MODE=conservative_hurdle \
    REQUIRE_GATE_PASS=1 STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS}" \
    bash "${SCRIPT_DIR}/run_sle_state_hvg_cohort_prediction.sh"
}
case "${ACTION}" in fit) fit_hurdle ;; apply) apply_hurdle ;; predict) predict_hurdle ;; all) fit_hurdle; apply_hurdle; predict_hurdle ;; esac
echo "[$(date '+%F %T')] COMPLETE log=${LOG}"
