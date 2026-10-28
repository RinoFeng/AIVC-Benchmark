#!/usr/bin/env bash
set -euo pipefail

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_90_20260902}"
OLD_ROOT="${OLD_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_20260902}"
CYTOKINE_SOURCE="${CYTOKINE_SOURCE:-/data/zyfeng/State/results/summary/sle_external_validation_20260831/parse_pbmc_supported_cytokines.txt}"
HVG_SOURCE_PREPARED="${HVG_SOURCE_PREPARED:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm/c2_managed_vs_healthy/prepared}"
HVG_SOURCE_RUN="${HVG_SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k}"
HVG_DONORS="${HVG_DONORS:-IGTB1542,IGTB1650,IGTB256,IGTB498,IGTB508}"
STSE_C2_DONORS="${STSE_C2_DONORS:-IGTB1542,IGTB1650,IGTB256,IGTB498,IGTB508}"
STSE_C4_DONORS="${STSE_C4_DONORS:-HC-006,HC-009,HC-011,HC-014,HC-019}"
CELL_TYPES="${CELL_TYPES:-CD14 Mono,CD16 Mono,CD4 Naive,CD4 Memory,B Naive,NK}"
MAX_CELLS_PER_CONTEXT="${MAX_CELLS_PER_CONTEXT:-64}"
FORCE_PREPARE="${FORCE_PREPARE:-0}"
FORCE_PREDICT="${FORCE_PREDICT:-0}"
RUN_HVG="${RUN_HVG:-1}"
HVG_VARIANTS="${HVG_VARIANTS:-unanchored pca_shift pca_coral}"
RUN_STSE_C2="${RUN_STSE_C2:-1}"
RUN_STSE_C4="${RUN_STSE_C4:-1}"
CHECKPOINT="${CHECKPOINT:-best.ckpt}"

mkdir -p "${ROOT}/logs" "${ROOT}/design" "${ROOT}/cache"
LOG="${ROOT}/logs/run_90_cytokine_screen.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
export PYTHONPATH="/data/zyfeng/State/git_clone/state/src:${SCRIPT_DIR}${PYTHONPATH:+:${PYTHONPATH}}"
export STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-0}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-16}"

CONDITIONS_FILE="${ROOT}/design/conditions_pbs_plus_90.txt"
CYTOKINES_90_FILE="${ROOT}/design/cytokines_90.txt"
ORIGINAL_12_FILE="${ROOT}/design/original_12_cytokines.txt"
{
  echo PBS
  awk 'NF && $0 != "PBS" {print}' "${CYTOKINE_SOURCE}"
} > "${CONDITIONS_FILE}"
awk 'NF && $0 != "PBS" {print}' "${CYTOKINE_SOURCE}" > "${CYTOKINES_90_FILE}"
cat > "${ORIGINAL_12_FILE}" <<'EOF'
IFN-alpha1
IFN-beta
IFN-omega
IFN-gamma
BAFF
APRIL
IL-6
IL-10
IL-21
TNF-alpha
GM-CSF
EGF
EOF

condition_count="$(awk 'NF {n++} END {print n+0}' "${CONDITIONS_FILE}")"
cytokine_count="$(awk 'NF {n++} END {print n+0}' "${CYTOKINES_90_FILE}")"
[[ "${condition_count}" == "91" && "${cytokine_count}" == "90" ]] || {
  echo "condition contract failed: conditions=${condition_count} cytokines=${cytokine_count}" >&2
  exit 2
}

echo "canonical_log=${LOG}"
echo "host=$(hostname) pid=$$ start=$(date '+%F %T')"
echo "root=${ROOT} old_root=${OLD_ROOT}"
echo "conditions=${condition_count} non_control_cytokines=${cytokine_count}"
echo "contract=C2 discovery; frozen C4 ST+SE replication; no disease-label adapter selection"

configure_cpu_run() {
  local run_dir="$1"
  "${PYTHON}" "${SCRIPT_DIR}/prepare_state_external_run_dir.py" \
    --source-run "${HVG_SOURCE_RUN}" --outdir "${run_dir}" --checkpoint "${CHECKPOINT}"
  "${PYTHON}" - "${run_dir}/config.yaml" <<'PY'
import sys, yaml
path=sys.argv[1]
config=yaml.safe_load(open(path))
config.setdefault("model", {})["device"]="cpu"
config.setdefault("trainer", {})["accelerator"]="cpu"
config["trainer"]["devices"]=1
config.setdefault("data", {}).setdefault("kwargs", {})["num_workers"]=0
open(path,"w").write(yaml.safe_dump(config,sort_keys=False))
PY
}

run_hvg_screen() {
  local base="${ROOT}/st_hvg/c2_pilot/unanchored/prepared"
  mkdir -p "${base}"
  if [[ ! -s "${base}/state_input/train_data.h5ad" || "${FORCE_PREPARE}" == "1" ]]; then
    force=(); [[ "${FORCE_PREPARE}" == "1" ]] && force+=(--force)
    "${PYTHON}" "${SCRIPT_DIR}/build_sle_state_hvg_delta_pilot.py" \
      --source-prepared "${HVG_SOURCE_PREPARED}" --outdir "${base}" \
      --donors "${HVG_DONORS}" --max-cells-per-context "${MAX_CELLS_PER_CONTEXT}" \
      --conditions-file "${CONDITIONS_FILE}" --seed 42 "${force[@]}"
  fi

  for variant in ${HVG_VARIANTS}; do
    case "${variant}" in
      unanchored|pca_shift|pca_coral) ;;
      *) echo "unsupported HVG variant: ${variant}" >&2; exit 2 ;;
    esac
    prepared="${ROOT}/st_hvg/c2_pilot/${variant}/prepared"
    if [[ "${variant}" != "unanchored" ]]; then
      mkdir -p "${prepared}/state_input"
      if [[ ! -s "${prepared}/state_input/train_data.h5ad" || "${FORCE_PREPARE}" == "1" ]]; then
        force=(); [[ "${FORCE_PREPARE}" == "1" ]] && force+=(--force)
        "${PYTHON}" "${SCRIPT_DIR}/apply_lowdim_adapter_h5ad.py" \
          --input-h5ad "${base}/state_input/train_data.h5ad" \
          --adapter "${OLD_ROOT}/st_hvg/c2_adapter_fit/${variant}/adapter.npz" \
          --output-h5ad "${prepared}/state_input/train_data.h5ad" \
          --matrix-key X --celltype-col cell_type --compression lzf "${force[@]}"
      fi
      ln -sfn "${base}/reference_real.h5ad" "${prepared}/reference_real.h5ad"
      ln -sfn "${base}/gene_mapping.tsv" "${prepared}/gene_mapping.tsv"
      cp "${base}/sle_state_external.toml" "${prepared}/sle_state_external.toml"
      "${PYTHON}" - "${prepared}/sle_state_external.toml" \
        "${base}/state_input" "${prepared}/state_input" <<'PY'
from pathlib import Path
import sys
path, old, new = map(Path, sys.argv[1:])
text = path.read_text()
old_text = str(old.resolve())
new_text = str(new.resolve())
if old_text not in text:
    raise RuntimeError(f"expected dataset path not found in TOML: {old_text}")
path.write_text(text.replace(old_text, new_text))
PY
    fi

    run_dir="${ROOT}/st_hvg/c2_pilot/${variant}/state_external_run"
    pred="${run_dir}/eval_${CHECKPOINT}/adata_pred.h5ad"
    if [[ ! -s "${pred}" || "${FORCE_PREDICT}" == "1" ]]; then
      configure_cpu_run "${run_dir}"
      "${PYTHON}" -m state tx predict --output-dir "${run_dir}" \
        --toml "${prepared}/sle_state_external.toml" --checkpoint "${CHECKPOINT}" \
        --profile anndata --predict-only --pseudobulk
    fi
    "${PYTHON}" "${SCRIPT_DIR}/rank_sle_direct_cytokine_predictions.py" \
      --adata-pred "${pred}" --reference-real "${base}/reference_real.h5ad" \
      --observed-mask-tsv "${base}/gene_mapping.tsv" \
      --disease-signature-cache "${ROOT}/cache/st_hvg_c2_disease_signatures.npz" \
      --outdir "${ROOT}/st_hvg/c2_pilot/${variant}/ranking" \
      --analysis-label "ST_HVG_${variant}_C2_90" --seed 42
  done
}

run_stse_cohort() {
  local cohort="$1" donors="$2" tag
  tag="c${cohort%.0}"
  ROOT="${ROOT}" \
  ADAPTER_ROOT="${OLD_ROOT}/st_se/c2_advanced_latent_adapter_fit" \
  PILOT_ROOT="${ROOT}/st_se/${tag}_pilot" \
  SUMMARY_ROOT="${ROOT}/st_se/summary_${tag}" \
  DONORS="${donors}" CELL_TYPES="${CELL_TYPES}" SOURCE_COHORT="${cohort}" \
  MAX_CELLS_PER_CONTEXT="${MAX_CELLS_PER_CONTEXT}" \
  CONDITIONS_FILE="${CONDITIONS_FILE}" \
  DISEASE_SIGNATURE_CACHE="${ROOT}/cache/stse_disease_signatures.npz" \
  FORCE_PREPARE="${FORCE_PREPARE}" FORCE_PREDICT="${FORCE_PREDICT}" \
  bash "${SCRIPT_DIR}/run_stse_p0_p1_p2_direct_screen.sh"
}

[[ "${RUN_HVG}" == "1" ]] && run_hvg_screen
[[ "${RUN_STSE_C2}" == "1" ]] && run_stse_cohort 2.0 "${STSE_C2_DONORS}"
[[ "${RUN_STSE_C4}" == "1" ]] && run_stse_cohort 4.0 "${STSE_C4_DONORS}"

"${PYTHON}" "${SCRIPT_DIR}/summarize_90_cytokine_screen.py" \
  --root "${ROOT}" --original-12 "${ORIGINAL_12_FILE}" --outdir "${ROOT}/summary"

cat > "${ROOT}/execution_contract.json" <<EOF
{
  "status": "complete",
  "n_conditions": 91,
  "n_cytokines": 90,
  "c2_role": "discovery",
  "c4_role": "frozen ST+SE replication sensitivity",
  "adapter_root": "${OLD_ROOT}",
  "disease_labels_used_for_adapter_selection": false,
  "input_domain_gate_pass": false,
  "interpretation": "sensitivity_only"
}
EOF
echo "[$(date '+%F %T')] COMPLETE summary=${ROOT}/summary/SLE_90_cytokine_screen_report_zh.md"
