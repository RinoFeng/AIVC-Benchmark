#!/usr/bin/env bash
set -euo pipefail

ACTION="${1:-}"
case "${ACTION}" in cache|fit|stress|model-stress|apply|predict|all) ;;
  *) echo "Usage: bash $0 {cache|fit|stress|model-stress|apply|predict|all}" >&2; exit 2 ;;
esac
PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm}"
SCENARIO="${SCENARIO:-c2_managed_vs_healthy}"
ROOT="${OUT_ROOT}/${SCENARIO}"
MAP_ROOT="${ROOT}/anchor_hurdle_quantile"
PARSE_H5AD="${PARSE_H5AD:-/data/zyfeng/State/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad}"
GENE_LIST="${GENE_LIST:-/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/hvg2000_column_gene_map.tsv}"
CELL_TYPES="${CELL_TYPES:-B Naive,CD4 Memory,CD4 Naive,CD14 Mono,CD16 Mono,NK}"
CONDITIONS="${CONDITIONS:-PBS,IFN-alpha1,IFN-beta,IFN-omega,IFN-gamma,BAFF,APRIL,IL-6,IL-10,IL-21,TNF-alpha,GM-CSF,EGF}"
TRAIN_DONOR_CACHE="${OUT_ROOT}/cache/parse_pbs_train8_quantile_cells.npz"
STRESS_CACHE="${OUT_ROOT}/cache/parse_heldout_donor_cytokine_stress_cells.npz"
FORCE_CACHE="${FORCE_CACHE:-0}"
FORCE_FIT="${FORCE_FIT:-0}"
FORCE_STRESS="${FORCE_STRESS:-0}"
FORCE_MODEL_STRESS="${FORCE_MODEL_STRESS:-0}"
FORCE_APPLY="${FORCE_APPLY:-0}"
PARSE_CELL_TYPES_FILE="${PARSE_CELL_TYPES_FILE:-/data/zyfeng/State/results/summary/sle_external_validation_20260831/parse_pbmc_cell_types.txt}"
PARSE_CYTOKINES_FILE="${PARSE_CYTOKINES_FILE:-/data/zyfeng/State/results/summary/sle_external_validation_20260831/parse_pbmc_supported_cytokines.txt}"
SOURCE_RUN="${SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k}"
mkdir -p "${OUT_ROOT}/logs" "${OUT_ROOT}/cache" "${MAP_ROOT}"
LOG="${OUT_ROOT}/logs/hurdle_quantile_${ACTION}.${SCENARIO}.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
echo "canonical_log=${LOG} action=${ACTION} scenario=${SCENARIO} host=$(hostname) pid=$$"

build_caches() {
  if [[ "${FORCE_CACHE}" == "1" || ! -s "${TRAIN_DONOR_CACHE}" ]]; then
    "${PYTHON}" -u "${SCRIPT_DIR}/build_parse_pbs_quantile_cache.py" \
      --parse-h5ad "${PARSE_H5AD}" --gene-list "${GENE_LIST}" \
      --cell-types "${CELL_TYPES}" --conditions PBS \
      --exclude-donors Donor1,Donor3,Donor4,Donor6 \
      --max-cells-per-donor-celltype 256 --output "${TRAIN_DONOR_CACHE}"
  else
    echo "reuse train-donor cache=${TRAIN_DONOR_CACHE}"
  fi
  if [[ "${FORCE_CACHE}" == "1" || ! -s "${STRESS_CACHE}" ]]; then
    "${PYTHON}" -u "${SCRIPT_DIR}/build_parse_pbs_quantile_cache.py" \
      --parse-h5ad "${PARSE_H5AD}" --gene-list "${GENE_LIST}" \
      --cell-types "${CELL_TYPES}" --conditions "${CONDITIONS}" \
      --include-donors Donor1,Donor3,Donor4,Donor6 \
      --max-cells-per-donor-celltype 128 --output "${STRESS_CACHE}"
  else
    echo "reuse held-out stress cache=${STRESS_CACHE}"
  fi
}

fit_mapping() {
  if [[ "${FORCE_FIT}" != "1" && -s "${MAP_ROOT}/anchor_summary.json" ]]; then
    echo "reuse mapping fit=${MAP_ROOT}/anchor_summary.json"; return
  fi
  "${PYTHON}" -u "${SCRIPT_DIR}/fit_sle_parse_hurdle_quantile_anchor.py" \
    --sle-reference "${ROOT}/prepared/reference_real.h5ad" \
    --parse-cell-cache "${TRAIN_DONOR_CACHE}" \
    --hurdle-anchor "${ROOT}/anchor_conservative_hurdle/healthy_parse_conservative_hurdle_anchor.npz" \
    --donor-split "${ROOT}/anchor_conservative_hurdle/anchor_donor_split.tsv" \
    --gene-list "${GENE_LIST}" --gene-mapping "${ROOT}/prepared/gene_mapping.tsv" \
    --outdir "${MAP_ROOT}"
}

stress_mapping() {
  local out="${MAP_ROOT}/parse_in_domain_stress_test"
  if [[ "${FORCE_STRESS}" != "1" && -s "${out}/stress_test_summary.json" ]]; then
    echo "reuse stress test=${out}/stress_test_summary.json"; return
  fi
  mkdir -p "${out}"
  "${PYTHON}" -u "${SCRIPT_DIR}/stress_test_parse_hurdle_quantile_mapping.py" \
    --parse-stress-cache "${STRESS_CACHE}" \
    --anchor "${MAP_ROOT}/healthy_parse_hurdle_quantile_anchor.npz" \
    --outdir "${out}"
}

model_stress() {
  local out="${MAP_ROOT}/parse_in_domain_model_stress"
  local comparison="${out}/comparison/model_stress_test_summary.json"
  if [[ "${FORCE_MODEL_STRESS}" != "1" && -s "${comparison}" ]]; then
    echo "reuse frozen-model stress=${comparison}"; return
  fi
  mkdir -p "${out}/comparison"
  "${PYTHON}" -u "${SCRIPT_DIR}/build_parse_hurdle_quantile_model_stress_inputs.py" \
    --parse-stress-cache "${STRESS_CACHE}" \
    --anchor "${MAP_ROOT}/healthy_parse_hurdle_quantile_anchor.npz" --outdir "${out}" \
    --all-cytokines "${PARSE_CYTOKINES_FILE}" --all-cell-types "${PARSE_CELL_TYPES_FILE}"
  export PYTHONPATH="/data/zyfeng/State/git_clone/state/src${PYTHONPATH:+:${PYTHONPATH}}"
  export STATE_PREDICT_NUM_WORKERS=0
  export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib-zyfeng-state-stress}"
  for variant in original recovered; do
    local run="${out}/${variant}/state_external_run_runner"
    local pred="${run}/eval_best.ckpt/adata_pred.h5ad"
    if [[ "${FORCE_MODEL_STRESS}" == "1" || ! -s "${pred}" ]]; then
      "${PYTHON}" "${SCRIPT_DIR}/prepare_state_external_run_dir.py" \
        --source-run "${SOURCE_RUN}" --outdir "${run}" --checkpoint best.ckpt
      "${PYTHON}" -m state tx predict --output-dir "${run}" \
        --toml "${out}/${variant}/stress_state.toml" --checkpoint best.ckpt \
        --profile anndata --predict-only --pseudobulk
    fi
  done
  "${PYTHON}" -u "${SCRIPT_DIR}/compare_parse_hurdle_quantile_model_stress.py" \
    --original-pred "${out}/original/state_external_run_runner/eval_best.ckpt/adata_pred.h5ad" \
    --recovered-pred "${out}/recovered/state_external_run_runner/eval_best.ckpt/adata_pred.h5ad" \
    --outdir "${out}/comparison"
}

require_joint_gate() {
  "${PYTHON}" - "${MAP_ROOT}/anchor_summary.json" \
    "${MAP_ROOT}/parse_in_domain_stress_test/stress_test_summary.json" \
    "${MAP_ROOT}/parse_in_domain_model_stress/comparison/model_stress_test_summary.json" <<'PY'
import json, sys
external = json.load(open(sys.argv[1]))
stress = json.load(open(sys.argv[2]))
model = json.load(open(sys.argv[3]))
if (not external["validation_pass"] or not stress["stress_test_pass"]
        or not model["model_stress_test_pass"]):
    raise SystemExit(
        "joint gate failed: external_validation_pass="
        f"{external['validation_pass']} stress_test_pass={stress['stress_test_pass']} "
        f"model_stress_test_pass={model['model_stress_test_pass']}"
    )
PY
}

apply_mapping() {
  require_joint_gate
  mkdir -p "${MAP_ROOT}/state_input"
  if [[ "${FORCE_APPLY}" == "1" || ! -s "${MAP_ROOT}/state_input/train_data.h5ad" ]]; then
    "${PYTHON}" -u "${SCRIPT_DIR}/apply_sle_hurdle_quantile_mapping.py" \
      --input-h5ad "${ROOT}/prepared/state_input/train_data.h5ad" \
      --anchor "${MAP_ROOT}/healthy_parse_hurdle_quantile_anchor.npz" \
      --output-h5ad "${MAP_ROOT}/state_input/train_data.h5ad" \
      --audit-tsv "${MAP_ROOT}/state_input_application_audit.tsv"
    "${PYTHON}" -u "${SCRIPT_DIR}/apply_sle_hurdle_quantile_mapping.py" \
      --input-h5ad "${ROOT}/prepared/reference_real.h5ad" \
      --anchor "${MAP_ROOT}/healthy_parse_hurdle_quantile_anchor.npz" \
      --output-h5ad "${MAP_ROOT}/reference_real_mapped.h5ad" \
      --audit-tsv "${MAP_ROOT}/reference_application_audit.tsv"
  fi
  sed "s|${ROOT}/prepared/state_input|${MAP_ROOT}/state_input|g" \
    "${ROOT}/prepared/sle_state_external.toml" > "${MAP_ROOT}/sle_state_external.toml"
}

predict_mapping() {
  require_joint_gate
  OUT_ROOT="${OUT_ROOT}" SCENARIOS="${SCENARIO}" DOMAIN_MODE=hurdle_quantile \
    REQUIRE_GATE_PASS=1 bash "${SCRIPT_DIR}/run_sle_state_hvg_cohort_prediction.sh"
}

case "${ACTION}" in
  cache) build_caches ;;
  fit) fit_mapping ;;
  stress) stress_mapping ;;
  model-stress) model_stress ;;
  apply) apply_mapping ;;
  predict) predict_mapping ;;
  all) build_caches; fit_mapping; stress_mapping; model_stress; apply_mapping; predict_mapping ;;
esac
echo "[$(date '+%F %T')] COMPLETE log=${LOG}"
