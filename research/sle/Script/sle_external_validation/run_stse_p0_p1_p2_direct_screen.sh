#!/usr/bin/env bash
set -euo pipefail

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_20260902}"
SOURCE_H5AD="${SOURCE_H5AD:-/data/zyfeng/State/results/sle_external_validation_20260831/p0_delta_se_audit_20260901/st_se_raw_audit/sle_balanced_se_embedded.h5ad}"
SOURCE_RUN="${SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k}"
ADAPTER_ROOT="${ADAPTER_ROOT:-${ROOT}/st_se/c2_advanced_latent_adapter_fit}"
PILOT_ROOT="${PILOT_ROOT:-${ROOT}/st_se/c2_pilot}"
DONORS="${DONORS:-IGTB1542,IGTB1650,IGTB256,IGTB498,IGTB508}"
CELL_TYPES="${CELL_TYPES:-CD14 Mono,CD16 Mono,CD4 Naive,CD4 Memory,B Naive,NK}"
MAX_CELLS_PER_CONTEXT="${MAX_CELLS_PER_CONTEXT:-64}"
STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-0}"
PREDICT_DEVICE="${PREDICT_DEVICE:-cpu}"
FORCE_PREPARE="${FORCE_PREPARE:-0}"
FORCE_PREDICT="${FORCE_PREDICT:-0}"
CHECKPOINT="${CHECKPOINT:-best.ckpt}"
REFERENCE_REAL="${REFERENCE_REAL:-${SOURCE_H5AD}}"
VARIANTS="${VARIANTS:-raw dataset_only diagonal residual_mlp}"
SOURCE_COHORT="${SOURCE_COHORT:-2.0}"
SUMMARY_ROOT="${SUMMARY_ROOT:-${ROOT}/st_se/summary_c${SOURCE_COHORT%.0}}"
CONDITIONS_FILE="${CONDITIONS_FILE:-}"
DISEASE_SIGNATURE_CACHE="${DISEASE_SIGNATURE_CACHE:-${ROOT}/cache/stse_disease_signatures.npz}"
SELECTED_BASE_CACHE="${SELECTED_BASE_CACHE:-${ROOT}/cache/stse_selected_base_c${SOURCE_COHORT%.0}.h5ad}"
DISEASE_BASELINE_STATE="${DISEASE_BASELINE_STATE:-healthy}"
DISEASE_TARGET_STATE="${DISEASE_TARGET_STATE:-managed}"
RUN_RANKING="${RUN_RANKING:-1}"
RUN_SUMMARY="${RUN_SUMMARY:-1}"

mkdir -p "${ROOT}/logs"
LOG="${ROOT}/logs/09_st_se_p0_p1_p2_screen.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
export PYTHONPATH="/data/zyfeng/State/git_clone/state/src:${SCRIPT_DIR}${PYTHONPATH:+:${PYTHONPATH}}"
export STATE_PREDICT_NUM_WORKERS
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-16}"

echo "canonical_log=${LOG}"
echo "host=$(hostname) pid=$$ start=$(date '+%F %T')"
echo "variants=${VARIANTS} donors=${DONORS} cell_types=${CELL_TYPES}"
echo "source_cohort=${SOURCE_COHORT} pilot_root=${PILOT_ROOT}"
echo "conditions_file=${CONDITIONS_FILE:-<builder-default>}"
echo "disease_signature_cache=${DISEASE_SIGNATURE_CACHE}"
echo "selected_base_cache=${SELECTED_BASE_CACHE}"
echo "disease_contrast=${DISEASE_TARGET_STATE}-minus-${DISEASE_BASELINE_STATE}"
echo "comparison_contract=same basal rows, donors, cell types, cytokines, seed, checkpoint"
echo "adapter_selection_contract=C${SOURCE_COHORT%.0} healthy plus Parse PBS only; no SLE disease labels"

for variant in ${VARIANTS}; do
  adapter="${ADAPTER_ROOT}/${variant}/adapter.npz"
  prepared="${PILOT_ROOT}/${variant}/prepared"
  run_dir="${PILOT_ROOT}/${variant}/state_external_run"
  ranking="${PILOT_ROOT}/${variant}/ranking"
  [[ -s "${adapter}" ]] || { echo "missing adapter=${adapter}" >&2; exit 2; }

  force_prepare=()
  [[ "${FORCE_PREPARE}" == "1" ]] && force_prepare+=(--force)
  if [[ ! -s "${prepared}/state_input/train_data.h5ad" || "${FORCE_PREPARE}" == "1" ]]; then
    echo "[$(date '+%F %T')] build variant=${variant}"
    conditions_args=()
    if [[ -n "${CONDITIONS_FILE}" ]]; then
      [[ -s "${CONDITIONS_FILE}" ]] || { echo "missing conditions file=${CONDITIONS_FILE}" >&2; exit 2; }
      conditions_csv="$(awk 'NF { gsub(/^[[:space:]]+|[[:space:]]+$/, ""); values[++n]=$0 } END { for (i=1; i<=n; i++) printf "%s%s", (i>1 ? "," : ""), values[i] }' "${CONDITIONS_FILE}")"
      conditions_args+=(--conditions "${conditions_csv}")
    fi
    "${PYTHON}" "${SCRIPT_DIR}/build_stse_direct_cytokine_pilot.py" \
      --source-h5ad "${SOURCE_H5AD}" --source-run "${SOURCE_RUN}" \
      --adapter "${adapter}" --outdir "${prepared}" \
      --donors "${DONORS}" --cell-types "${CELL_TYPES}" \
      --source-cohort "${SOURCE_COHORT}" \
      --max-cells-per-context "${MAX_CELLS_PER_CONTEXT}" --seed 42 \
      --selected-base-cache "${SELECTED_BASE_CACHE}" \
      "${conditions_args[@]}" \
      "${force_prepare[@]}"
  else
    echo "reuse prepared variant=${variant}"
  fi

  pred="${run_dir}/eval_${CHECKPOINT}/adata_pred.h5ad"
  if [[ ! -s "${pred}" || "${FORCE_PREDICT}" == "1" ]]; then
    echo "[$(date '+%F %T')] predict variant=${variant}"
    "${PYTHON}" "${SCRIPT_DIR}/prepare_state_external_run_dir.py" \
      --source-run "${SOURCE_RUN}" --outdir "${run_dir}" --checkpoint "${CHECKPOINT}"
    "${PYTHON}" - "${run_dir}/config.yaml" "${PREDICT_DEVICE}" <<'PY'
import sys, yaml
path=sys.argv[1]
config=yaml.safe_load(open(path))
device=sys.argv[2]
config.setdefault("model", {})["device"]=device
config.setdefault("trainer", {})["accelerator"]=("gpu" if device.startswith("cuda") else "cpu")
config["trainer"]["devices"]=1
config.setdefault("data", {}).setdefault("kwargs", {})["num_workers"]=0
open(path,"w").write(yaml.safe_dump(config,sort_keys=False))
PY
    "${PYTHON}" -m state tx predict --output-dir "${run_dir}" \
      --toml "${prepared}/sle_state_external.toml" --checkpoint "${CHECKPOINT}" \
      --profile anndata --predict-only --pseudobulk
  else
    echo "reuse prediction variant=${variant} pred=${pred}"
  fi

  if [[ "${RUN_RANKING}" == "1" ]]; then
    echo "[$(date '+%F %T')] rank variant=${variant}"
    "${PYTHON}" "${SCRIPT_DIR}/rank_sle_direct_cytokine_predictions.py" \
      --adata-pred "${pred}" --reference-real "${REFERENCE_REAL}" \
      --outdir "${ranking}" --analysis-label "ST+SE_${variant}" --seed 42 \
      --disease-signature-cache "${DISEASE_SIGNATURE_CACHE}" \
      --disease-baseline-state "${DISEASE_BASELINE_STATE}" \
      --disease-target-state "${DISEASE_TARGET_STATE}"
  fi
done

if [[ "${RUN_SUMMARY}" == "1" ]]; then
  echo "[$(date '+%F %T')] summarize"
  "${PYTHON}" "${SCRIPT_DIR}/summarize_stse_p0_p1_p2_screen.py" \
    --adapter-root "${ADAPTER_ROOT}" --pilot-root "${PILOT_ROOT}" \
      --output-root "${SUMMARY_ROOT}" --cohort-label "C${SOURCE_COHORT%.0}"
fi
echo "[$(date '+%F %T')] COMPLETE"
