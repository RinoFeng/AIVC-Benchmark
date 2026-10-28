#!/usr/bin/env bash
set -euo pipefail

DOMAIN_MODE="${DOMAIN_MODE:-mean_shift}"
case "${DOMAIN_MODE}" in
  unanchored|mean_shift|detection_aware|conservative_hurdle|hurdle_quantile) ;;
  *) echo "unsupported DOMAIN_MODE=${DOMAIN_MODE}" >&2; exit 2 ;;
esac

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm}"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv}"
SOURCE_RUN="${SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k}"
CHECKPOINT="${CHECKPOINT:-best.ckpt}"
SCENARIOS="${SCENARIOS:-c2_managed_vs_healthy c4_managed_vs_healthy c3_flare_vs_managed}"
STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-8}"
REQUIRE_GATE_PASS="${REQUIRE_GATE_PASS:-1}"

mkdir -p "${OUT_ROOT}/logs"
SCENARIO_TAG="$(printf '%s' "${SCENARIOS}" | tr ' /' '__' | tr -cd '[:alnum:]_.-')"
LOG="${OUT_ROOT}/logs/predict_${DOMAIN_MODE}.${SCENARIO_TAG}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
export PYTHONPATH="/data/zyfeng/State/git_clone/state/src${PYTHONPATH:+:${PYTHONPATH}}"
export STATE_PREDICT_NUM_WORKERS

echo "canonical_log=${LOG}"
echo "host=$(hostname) pid=$$ cwd=$(pwd)"
echo "python=${PYTHON}"
echo "domain_mode=${DOMAIN_MODE} scenarios=${SCENARIOS}"
echo "source_run=${SOURCE_RUN} checkpoint=${CHECKPOINT}"
echo "gene_list=${GENE_LIST}"
echo "state_predict_num_workers=${STATE_PREDICT_NUM_WORKERS} require_gate_pass=${REQUIRE_GATE_PASS}"

gate() {
  local path="$1" key="$2"
  if [[ "${REQUIRE_GATE_PASS}" == "1" ]]; then
    "${PYTHON}" -c 'import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d[sys.argv[2]] else 3)' \
      "${path}" "${key}" || {
        echo "Required gate ${key} failed in ${path}" >&2
        exit 3
      }
  fi
}

for scenario in ${SCENARIOS}; do
  root="${OUT_ROOT}/${scenario}"
  prepared="${root}/prepared"
  if [[ "${DOMAIN_MODE}" == "mean_shift" ]]; then
    domain_root="${root}/anchor_mean_shift"
    gate "${domain_root}/anchor_summary.json" validation_pass
    toml="${domain_root}/sle_state_external.toml"
  elif [[ "${DOMAIN_MODE}" == "detection_aware" ]]; then
    domain_root="${root}/anchor_detection_aware"
    gate "${domain_root}/anchor_summary.json" validation_pass
    toml="${domain_root}/sle_state_external.toml"
  elif [[ "${DOMAIN_MODE}" == "conservative_hurdle" ]]; then
    domain_root="${root}/anchor_conservative_hurdle"
    gate "${domain_root}/anchor_summary.json" validation_pass
    toml="${domain_root}/sle_state_external.toml"
  elif [[ "${DOMAIN_MODE}" == "hurdle_quantile" ]]; then
    domain_root="${root}/anchor_hurdle_quantile"
    gate "${domain_root}/anchor_summary.json" validation_pass
    gate "${domain_root}/parse_in_domain_stress_test/stress_test_summary.json" stress_test_pass
    gate "${domain_root}/parse_in_domain_model_stress/comparison/model_stress_test_summary.json" model_stress_test_pass
    toml="${domain_root}/sle_state_external.toml"
  else
    domain_root="${root}/unanchored"
    mkdir -p "${domain_root}"
    gate "${root}/control_qc_unanchored/control_compatibility_summary.json" advisory_pass
    toml="${prepared}/sle_state_external.toml"
  fi
  run_dir="${domain_root}/state_external_run"
  echo "[$(date '+%F %T')] predict scenario=${scenario} domain=${DOMAIN_MODE}"
  "${PYTHON}" "${SCRIPT_DIR}/prepare_state_external_run_dir.py" \
    --source-run "${SOURCE_RUN}" --outdir "${run_dir}" --checkpoint "${CHECKPOINT}"
  "${PYTHON}" -m state tx predict \
    --output-dir "${run_dir}" \
    --toml "${toml}" \
    --checkpoint "${CHECKPOINT}" \
    --profile anndata \
    --predict-only \
    --pseudobulk

  raw_pred="${run_dir}/eval_${CHECKPOINT}/adata_pred.h5ad"
  if [[ "${DOMAIN_MODE}" == "mean_shift" ]]; then
    eval_pred="${domain_root}/predictions/adata_pred_sle_coordinates.h5ad"
    "${PYTHON}" "${SCRIPT_DIR}/inverse_transform_sle_predictions.py" \
      --adata-pred "${raw_pred}" \
      --anchor "${domain_root}/healthy_parse_anchor.npz" \
      --output-h5ad "${eval_pred}" \
      --audit-tsv "${domain_root}/predictions/inverse_transform_audit.tsv"
  elif [[ "${DOMAIN_MODE}" == "detection_aware" ]]; then
    eval_pred="${domain_root}/predictions/adata_pred_sle_coordinates.h5ad"
    "${PYTHON}" "${SCRIPT_DIR}/inverse_transform_sle_predictions.py" \
      --adata-pred "${raw_pred}" \
      --anchor "${domain_root}/healthy_parse_detection_aware_anchor.npz" \
      --output-h5ad "${eval_pred}" \
      --audit-tsv "${domain_root}/predictions/inverse_transform_audit.tsv"
  elif [[ "${DOMAIN_MODE}" == "conservative_hurdle" || "${DOMAIN_MODE}" == "hurdle_quantile" ]]; then
    eval_pred="${raw_pred}"
  else
    eval_pred="${raw_pred}"
  fi
  "${PYTHON}" "${SCRIPT_DIR}/evaluate_sle_virtual_disease_direction.py" \
    --adata-pred "${eval_pred}" \
    --reference-real "$([[ "${DOMAIN_MODE}" == "conservative_hurdle" || "${DOMAIN_MODE}" == "hurdle_quantile" ]] && echo "${domain_root}/reference_real_mapped.h5ad" || echo "${prepared}/reference_real.h5ad")" \
    --gene-list "${GENE_LIST}" \
    --gene-mapping "${prepared}/gene_mapping.tsv" \
    --outdir "${domain_root}/disease_direction"
done
echo "[$(date '+%F %T')] COMPLETE log=${LOG}"
