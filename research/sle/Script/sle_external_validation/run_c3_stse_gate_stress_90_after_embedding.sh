#!/usr/bin/env bash
set -euo pipefail

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/c3_flare_screen_20260903}"
SOURCE_RUN="${SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k}"
PARSE_ROOT="${PARSE_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_20260902/st_se/parse_reference_split}"
GATES="${GATES:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_internal_reference_baseline_20260903/empirical_gate_reference.tsv}"
CONDITIONS_FILE="${CONDITIONS_FILE:-/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_90_20260902/design/conditions_pbs_plus_90.txt}"
EMBEDDED="${EMBEDDED:-${ROOT}/st_se/c3_all_states_se_embedded.h5ad}"
ADAPTER_ROOT="${ADAPTER_ROOT:-${ROOT}/st_se/c3_adapter_fit}"
PILOT_ROOT="${PILOT_ROOT:-${ROOT}/st_se/c3_pilot}"
PREDICT_DEVICE="${PREDICT_DEVICE:-cuda}"
FORCE_PREDICT="${FORCE_PREDICT:-0}"

[[ -s "${EMBEDDED}" ]] || { echo "missing embedded input: ${EMBEDDED}" >&2; exit 2; }
mkdir -p "${ROOT}/logs"
LOG="${ROOT}/logs/20_c3_stse_gate_stress_90.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
export PYTHONPATH="/data/zyfeng/State/git_clone/state/src:${SCRIPT_DIR}${PYTHONPATH:+:${PYTHONPATH}}"
export STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-0}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-16}"

echo "[$(date '+%F %T')] start; log=${LOG}"
echo "fit_contract=C3 Healthy plus Parse PBS only; no Flare/Managed/Treated labels"

echo "[$(date '+%F %T')] fit leakage-free latent adapters"
"${PYTHON}" "${SCRIPT_DIR}/fit_stse_advanced_latent_adapters.py" \
  --source-h5ad "${EMBEDDED}" \
  --target-fit "${PARSE_ROOT}/parse_fit_donors.h5ad" \
  --target-validation "${PARSE_ROOT}/parse_heldout_donors.h5ad" \
  --pilot-donors "HC-506,IGTB1921,IGTB195,IGTB256,IGTB826" \
  --cell-types "CD14 Mono,CD16 Mono,CD4 Naive,CD4 Memory,B Naive,NK" \
  --source-cohort 3.0 --n-tuning-donors 5 \
  --max-cells-per-donor-celltype 64 \
  --domain-auc-upper 0.8416666666666668 \
  --outdir "${ADAPTER_ROOT}"

echo "[$(date '+%F %T')] evaluate against Parse-derived empirical gates"
"${PYTHON}" "${SCRIPT_DIR}/evaluate_adapter_empirical_gate.py" \
  --empirical-gates "${GATES}" --representation ST_SE_X_state2058 \
  --adapter-root "${ADAPTER_ROOT}" --methods raw,dataset_only,diagonal,residual_mlp \
  --output "${ADAPTER_ROOT}/empirical_gate_evaluation.tsv"

echo "[$(date '+%F %T')] Parse in-domain stress test"
ROOT="${ROOT}" SOURCE_RUN="${SOURCE_RUN}" \
PARSE_REFERENCE="${PARSE_ROOT}/parse_heldout_donors.h5ad" \
ADAPTER_ROOT="${ADAPTER_ROOT}" OUT_ROOT="${ROOT}/st_se/parse_model_stress" \
PREDICT_DEVICE="${PREDICT_DEVICE}" \
bash "${SCRIPT_DIR}/run_stse_parse_model_stress.sh"

echo "[$(date '+%F %T')] frozen 90-cytokine C3 prediction and Flare-minus-Healthy ranking"
ROOT="${ROOT}" SOURCE_H5AD="${EMBEDDED}" SOURCE_RUN="${SOURCE_RUN}" \
ADAPTER_ROOT="${ADAPTER_ROOT}" PILOT_ROOT="${PILOT_ROOT}" \
DONORS="HC-506,IGTB1921,IGTB195,IGTB256,IGTB826" SOURCE_COHORT=3.0 \
REFERENCE_REAL="${EMBEDDED}" CONDITIONS_FILE="${CONDITIONS_FILE}" \
DISEASE_SIGNATURE_CACHE="${ROOT}/cache/stse_c3_flare_minus_healthy_signatures.npz" \
DISEASE_BASELINE_STATE=healthy DISEASE_TARGET_STATE=flare \
SUMMARY_ROOT="${ROOT}/st_se/summary_c3" \
VARIANTS="raw dataset_only diagonal residual_mlp" \
PREDICT_DEVICE="${PREDICT_DEVICE}" FORCE_PREDICT="${FORCE_PREDICT}" \
bash "${SCRIPT_DIR}/run_stse_p0_p1_p2_direct_screen.sh"

echo "[$(date '+%F %T')] COMPLETE"
