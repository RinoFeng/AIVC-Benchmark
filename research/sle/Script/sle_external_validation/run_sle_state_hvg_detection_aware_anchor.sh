#!/usr/bin/env bash
set -euo pipefail

ACTION="${1:-}"
case "${ACTION}" in
  fit|apply|predict|all) ;;
  *) echo "Usage: bash $0 {fit|apply|predict|all}" >&2; exit 2 ;;
esac

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm}"
SCENARIO="${SCENARIO:-c2_managed_vs_healthy}"
ROOT="${OUT_ROOT}/${SCENARIO}"
ANCHOR_ROOT="${ROOT}/anchor_detection_aware"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv}"
PARSE_H5AD="${PARSE_H5AD:-/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad}"
CELL_TYPES="${CELL_TYPES:-CD14 Mono,CD16 Mono,CD4 Naive,CD4 Memory,B Naive,NK}"
PARSE_EXCLUDE_DONORS="${PARSE_EXCLUDE_DONORS:-Donor1,Donor3,Donor4,Donor6}"
PARSE_PROFILE_CACHE="${PARSE_PROFILE_CACHE:-${OUT_ROOT}/cache/parse_pbs_train8_detection_aware_profiles.npz}"
MAX_PARSE_CELLS_PER_DONOR_CELLTYPE="${MAX_PARSE_CELLS_PER_DONOR_CELLTYPE:-128}"
FORCE_FIT="${FORCE_FIT:-0}"
FORCE_APPLY="${FORCE_APPLY:-0}"
STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-8}"

mkdir -p "${OUT_ROOT}/logs" "${ANCHOR_ROOT}"
LOG="${OUT_ROOT}/logs/detection_aware_${ACTION}.${SCENARIO}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
echo "canonical_log=${LOG}"
echo "action=${ACTION} scenario=${SCENARIO} host=$(hostname) pid=$$"
echo "parse_profile_cache=${PARSE_PROFILE_CACHE}"

ensure_cache() {
  local rebuild=0
  if [[ ! -s "${PARSE_PROFILE_CACHE}" ]]; then
    rebuild=1
  elif ! "${PYTHON}" - "${PARSE_PROFILE_CACHE}" <<'PY'
import sys, numpy as np
z=np.load(sys.argv[1], allow_pickle=False)
raise SystemExit(0 if "detection_rate" in z.files else 1)
PY
  then
    rebuild=1
  fi
  if [[ "${rebuild}" == "1" ]]; then
    "${PYTHON}" "${SCRIPT_DIR}/build_parse_pbs_profile_cache.py" \
      --parse-h5ad "${PARSE_H5AD}" --gene-list "${GENE_LIST}" \
      --cell-types "${CELL_TYPES}" --exclude-donors "${PARSE_EXCLUDE_DONORS}" \
      --max-cells-per-donor-celltype "${MAX_PARSE_CELLS_PER_DONOR_CELLTYPE}" \
      --output "${PARSE_PROFILE_CACHE}"
  fi
}

fit_anchor() {
  ensure_cache
  if [[ -s "${ANCHOR_ROOT}/anchor_summary.json" && "${FORCE_FIT}" != "1" ]]; then
    echo "reuse fitted anchor=${ANCHOR_ROOT}/anchor_summary.json"
    return
  fi
  "${PYTHON}" "${SCRIPT_DIR}/fit_sle_parse_detection_aware_anchor.py" \
    --sle-reference "${ROOT}/prepared/reference_real.h5ad" \
    --parse-profile-cache "${PARSE_PROFILE_CACHE}" \
    --gene-list "${GENE_LIST}" \
    --gene-mapping "${ROOT}/prepared/gene_mapping.tsv" \
    --outdir "${ANCHOR_ROOT}"
}

require_gate() {
  "${PYTHON}" -c 'import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d["validation_pass"] else 3)' \
    "${ANCHOR_ROOT}/anchor_summary.json"
}

apply_anchor() {
  require_gate
  mkdir -p "${ANCHOR_ROOT}/state_input"
  if [[ -s "${ANCHOR_ROOT}/state_input/train_data.h5ad" && "${FORCE_APPLY}" != "1" ]]; then
    echo "reuse anchored input=${ANCHOR_ROOT}/state_input/train_data.h5ad"
  else
    "${PYTHON}" "${SCRIPT_DIR}/apply_sle_control_anchor.py" \
      --input-h5ad "${ROOT}/prepared/state_input/train_data.h5ad" \
      --anchor "${ANCHOR_ROOT}/healthy_parse_detection_aware_anchor.npz" \
      --output-h5ad "${ANCHOR_ROOT}/state_input/train_data.h5ad" \
      --audit-tsv "${ANCHOR_ROOT}/anchor_application_audit.tsv"
  fi
  sed "s|${ROOT}/prepared/state_input|${ANCHOR_ROOT}/state_input|g" \
    "${ROOT}/prepared/sle_state_external.toml" > "${ANCHOR_ROOT}/sle_state_external.toml"
}

predict_anchor() {
  require_gate
  OUT_ROOT="${OUT_ROOT}" SCENARIOS="${SCENARIO}" DOMAIN_MODE=detection_aware \
    REQUIRE_GATE_PASS=1 STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS}" \
    bash "${SCRIPT_DIR}/run_sle_state_hvg_cohort_prediction.sh"
}

case "${ACTION}" in
  fit) fit_anchor ;;
  apply) apply_anchor ;;
  predict) predict_anchor ;;
  all) fit_anchor; apply_anchor; predict_anchor ;;
esac
echo "[$(date '+%F %T')] COMPLETE log=${LOG}"
