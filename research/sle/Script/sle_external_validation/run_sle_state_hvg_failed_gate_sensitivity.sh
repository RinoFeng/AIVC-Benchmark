#!/usr/bin/env bash
set -euo pipefail

if [[ "${ACKNOWLEDGE_FAILED_GATE_RISK:-0}" != "1" ]]; then
  cat >&2 <<'EOF'
This runner intentionally predicts with domain treatments that failed validation gates.
Set ACKNOWLEDGE_FAILED_GATE_RISK=1 to run the labeled sensitivity analysis.
These outputs must not be reported as validated external predictions.
EOF
  exit 2
fi

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm}"
SCENARIO="${SCENARIO:-c2_managed_vs_healthy}"
MODES="${MODES:-unanchored mean_shift detection_aware conservative_hurdle hurdle_quantile}"
ROOT="${OUT_ROOT}/${SCENARIO}"
PREPARED="${ROOT}/prepared"
SENS_ROOT="${ROOT}/failed_gate_sensitivity"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv}"
SOURCE_RUN="${SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k}"
CHECKPOINT="${CHECKPOINT:-best.ckpt}"
FORCE_APPLY="${FORCE_APPLY:-0}"
FORCE_PREDICT="${FORCE_PREDICT:-0}"
FORCE_EVALUATE="${FORCE_EVALUATE:-0}"
STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-0}"

mkdir -p "${SENS_ROOT}/logs"
LOG="${SENS_ROOT}/logs/failed_gate_sensitivity.${SCENARIO}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
export PYTHONPATH="/data/zyfeng/State/git_clone/state/src${PYTHONPATH:+:${PYTHONPATH}}"
export STATE_PREDICT_NUM_WORKERS
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib-zyfeng-sle-sensitivity}"

echo "canonical_log=${LOG}"
echo "host=$(hostname) pid=$$ scenario=${SCENARIO}"
echo "modes=${MODES}"
echo "failed_gate_risk_acknowledged=1"
echo "force_apply=${FORCE_APPLY} force_predict=${FORCE_PREDICT} force_evaluate=${FORCE_EVALUATE}"

require_file() {
  [[ -s "$1" ]] || { echo "required file missing or empty: $1" >&2; exit 3; }
}

replace_dataset_path() {
  local source_toml="$1" old_path="$2" new_path="$3" output_toml="$4"
  sed "s|${old_path}|${new_path}|g" "${source_toml}" > "${output_toml}"
}

materialize_mode() {
  local mode="$1" mode_root="${SENS_ROOT}/$1"
  local anchor="" canonical="" apply_script="" mapped_reference=0
  mkdir -p "${mode_root}"

  if [[ "${mode}" == "unanchored" ]]; then
    cp -f "${PREPARED}/sle_state_external.toml" "${mode_root}/sle_state_external.toml"
    printf '%s\n' "${PREPARED}/reference_real.h5ad" > "${mode_root}/evaluation_reference_path.txt"
    printf '%s\n' "SLE_original_unanchored" > "${mode_root}/evaluation_coordinate.txt"
    return
  fi

  case "${mode}" in
    mean_shift)
      canonical="${ROOT}/anchor_mean_shift"
      anchor="${canonical}/healthy_parse_anchor.npz"
      apply_script="${SCRIPT_DIR}/apply_sle_control_anchor.py"
      ;;
    detection_aware)
      canonical="${ROOT}/anchor_detection_aware"
      anchor="${canonical}/healthy_parse_detection_aware_anchor.npz"
      apply_script="${SCRIPT_DIR}/apply_sle_control_anchor.py"
      ;;
    conservative_hurdle)
      canonical="${ROOT}/anchor_conservative_hurdle"
      anchor="${canonical}/healthy_parse_conservative_hurdle_anchor.npz"
      apply_script="${SCRIPT_DIR}/apply_sle_conservative_hurdle_mapping.py"
      mapped_reference=1
      ;;
    hurdle_quantile)
      canonical="${ROOT}/anchor_hurdle_quantile"
      anchor="${canonical}/healthy_parse_hurdle_quantile_anchor.npz"
      apply_script="${SCRIPT_DIR}/apply_sle_hurdle_quantile_mapping.py"
      mapped_reference=1
      ;;
    *) echo "unsupported mode=${mode}" >&2; exit 2 ;;
  esac
  require_file "${anchor}"
  mkdir -p "${mode_root}/state_input"
  if [[ "${FORCE_APPLY}" == "1" || ! -s "${mode_root}/state_input/train_data.h5ad" ]]; then
    echo "[$(date '+%F %T')] apply mode=${mode} input=state_input"
    "${PYTHON}" -u "${apply_script}" \
      --input-h5ad "${PREPARED}/state_input/train_data.h5ad" \
      --anchor "${anchor}" \
      --output-h5ad "${mode_root}/state_input/train_data.h5ad" \
      --audit-tsv "${mode_root}/state_input_application_audit.tsv"
  else
    echo "reuse mapped input=${mode_root}/state_input/train_data.h5ad"
  fi
  replace_dataset_path \
    "${PREPARED}/sle_state_external.toml" \
    "${PREPARED}/state_input" \
    "${mode_root}/state_input" \
    "${mode_root}/sle_state_external.toml"

  if [[ "${mapped_reference}" == "1" ]]; then
    if [[ "${FORCE_APPLY}" == "1" || ! -s "${mode_root}/reference_real_mapped.h5ad" ]]; then
      echo "[$(date '+%F %T')] apply mode=${mode} input=reference_real"
      "${PYTHON}" -u "${apply_script}" \
        --input-h5ad "${PREPARED}/reference_real.h5ad" \
        --anchor "${anchor}" \
        --output-h5ad "${mode_root}/reference_real_mapped.h5ad" \
        --audit-tsv "${mode_root}/reference_application_audit.tsv"
    fi
    printf '%s\n' "${mode_root}/reference_real_mapped.h5ad" > "${mode_root}/evaluation_reference_path.txt"
    printf '%s\n' "Parse_like_mapped_no_inverse" > "${mode_root}/evaluation_coordinate.txt"
  else
    printf '%s\n' "${PREPARED}/reference_real.h5ad" > "${mode_root}/evaluation_reference_path.txt"
    printf '%s\n' "SLE_original_after_inverse" > "${mode_root}/evaluation_coordinate.txt"
  fi
}

predict_mode() {
  local mode="$1" mode_root="${SENS_ROOT}/$1"
  local run_dir="${mode_root}/state_external_run"
  local raw_pred="${run_dir}/eval_${CHECKPOINT}/adata_pred.h5ad"
  local eval_pred="${raw_pred}"
  if [[ "${FORCE_PREDICT}" == "1" || ! -s "${raw_pred}" ]]; then
    echo "[$(date '+%F %T')] predict mode=${mode}"
    "${PYTHON}" "${SCRIPT_DIR}/prepare_state_external_run_dir.py" \
      --source-run "${SOURCE_RUN}" --outdir "${run_dir}" --checkpoint "${CHECKPOINT}"
    "${PYTHON}" -m state tx predict \
      --output-dir "${run_dir}" \
      --toml "${mode_root}/sle_state_external.toml" \
      --checkpoint "${CHECKPOINT}" \
      --profile anndata \
      --predict-only \
      --pseudobulk
  else
    echo "reuse prediction=${raw_pred}"
  fi
  require_file "${raw_pred}"
  printf '%s\n' "${raw_pred}" > "${mode_root}/raw_prediction_path.txt"

  if [[ "${mode}" == "mean_shift" || "${mode}" == "detection_aware" ]]; then
    local anchor
    if [[ "${mode}" == "mean_shift" ]]; then
      anchor="${ROOT}/anchor_mean_shift/healthy_parse_anchor.npz"
    else
      anchor="${ROOT}/anchor_detection_aware/healthy_parse_detection_aware_anchor.npz"
    fi
    eval_pred="${mode_root}/predictions/adata_pred_sle_coordinates.h5ad"
    if [[ "${FORCE_PREDICT}" == "1" || ! -s "${eval_pred}" ]]; then
      "${PYTHON}" -u "${SCRIPT_DIR}/inverse_transform_sle_predictions.py" \
        --adata-pred "${raw_pred}" \
        --anchor "${anchor}" \
        --output-h5ad "${eval_pred}" \
        --audit-tsv "${mode_root}/predictions/inverse_transform_audit.tsv"
    fi
  fi
  printf '%s\n' "${eval_pred}" > "${mode_root}/evaluation_prediction_path.txt"
}

evaluate_mode() {
  local mode="$1" mode_root="${SENS_ROOT}/$1"
  local pred reference
  pred="$(cat "${mode_root}/evaluation_prediction_path.txt")"
  reference="$(cat "${mode_root}/evaluation_reference_path.txt")"
  if [[ "${FORCE_EVALUATE}" == "1" || ! -s "${mode_root}/disease_direction/evaluation_summary.json" ]]; then
    echo "[$(date '+%F %T')] evaluate mode=${mode} coordinate=$(cat "${mode_root}/evaluation_coordinate.txt")"
    "${PYTHON}" -u "${SCRIPT_DIR}/evaluate_sle_virtual_disease_direction.py" \
      --adata-pred "${pred}" \
      --reference-real "${reference}" \
      --gene-list "${GENE_LIST}" \
      --gene-mapping "${PREPARED}/gene_mapping.tsv" \
      --outdir "${mode_root}/disease_direction"
  else
    echo "reuse evaluation=${mode_root}/disease_direction/evaluation_summary.json"
  fi
}

for mode in ${MODES}; do
  echo "[$(date '+%F %T')] START mode=${mode}"
  materialize_mode "${mode}"
  predict_mode "${mode}"
  evaluate_mode "${mode}"
  echo "[$(date '+%F %T')] COMPLETE mode=${mode}"
done

"${PYTHON}" -u "${SCRIPT_DIR}/compare_sle_failed_gate_sensitivity_predictions.py" \
  --sensitivity-root "${SENS_ROOT}" \
  --gene-mapping "${PREPARED}/gene_mapping.tsv" \
  --outdir "${SENS_ROOT}/comparison"

echo "[$(date '+%F %T')] COMPLETE all modes; log=${LOG}"
