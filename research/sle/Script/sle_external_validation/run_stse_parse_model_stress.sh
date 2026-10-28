#!/usr/bin/env bash
set -euo pipefail

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/direct_cytokine_screen_20260902}"
SOURCE_RUN="${SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_se_protein_sorted_consecutive_150k}"
PARSE_REFERENCE="${PARSE_REFERENCE:-${ROOT}/st_se/parse_reference_split/parse_heldout_donors.h5ad}"
ADAPTER_ROOT="${ADAPTER_ROOT:-${ROOT}/st_se/c2_advanced_latent_adapter_fit}"
OUT_ROOT="${OUT_ROOT:-${ROOT}/st_se/parse_model_stress}"
CHECKPOINT="${CHECKPOINT:-best.ckpt}"
PREDICT_DEVICE="${PREDICT_DEVICE:-cpu}"
export PYTHONPATH="/data/zyfeng/State/git_clone/state/src:${SCRIPT_DIR}${PYTHONPATH:+:${PYTHONPATH}}"
export STATE_PREDICT_NUM_WORKERS=0 OMP_NUM_THREADS="${OMP_NUM_THREADS:-24}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-24}"
mkdir -p "${ROOT}/logs" "${OUT_ROOT}"
LOG="${ROOT}/logs/11_st_se_parse_model_stress.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1
echo "canonical_log=${LOG} start=$(date '+%F %T')"

predict_variant() {
  local input_root="$1" variant="$2" run_dir="$3"
  "${PYTHON}" "${SCRIPT_DIR}/prepare_state_external_run_dir.py" \
    --source-run "${SOURCE_RUN}" --outdir "${run_dir}" --checkpoint "${CHECKPOINT}"
  "${PYTHON}" - "${run_dir}/config.yaml" "${PREDICT_DEVICE}" <<'PY'
import sys,yaml
p=sys.argv[1]; c=yaml.safe_load(open(p)); device=sys.argv[2]
c.setdefault("model",{})["device"]=device
c.setdefault("trainer",{})["accelerator"]=("gpu" if device.startswith("cuda") else "cpu"); c["trainer"]["devices"]=1
c.setdefault("data",{}).setdefault("kwargs",{})["num_workers"]=0
open(p,"w").write(yaml.safe_dump(c,sort_keys=False))
PY
  "${PYTHON}" -m state tx predict --output-dir "${run_dir}" \
    --toml "${input_root}/${variant}/stress_state.toml" --checkpoint "${CHECKPOINT}" \
    --profile anndata --predict-only --pseudobulk
}

for method in diagonal residual_mlp; do
  method_root="${OUT_ROOT}/${method}"
  echo "[$(date '+%F %T')] build stress method=${method}"
  "${PYTHON}" "${SCRIPT_DIR}/build_stse_parse_model_stress.py" \
    --parse-reference "${PARSE_REFERENCE}" --source-run "${SOURCE_RUN}" \
    --adapter "${ADAPTER_ROOT}/${method}/adapter.npz" --outdir "${method_root}" --seed 42
done

ORIGINAL_RUN="${OUT_ROOT}/shared_original_run"
predict_variant "${OUT_ROOT}/diagonal" original "${ORIGINAL_RUN}"
for method in diagonal residual_mlp; do
  recovered_run="${OUT_ROOT}/${method}/recovered_run"
  predict_variant "${OUT_ROOT}/${method}" recovered "${recovered_run}"
  "${PYTHON}" "${SCRIPT_DIR}/compare_parse_hurdle_quantile_model_stress.py" \
    --original-pred "${ORIGINAL_RUN}/eval_${CHECKPOINT}/adata_pred.h5ad" \
    --recovered-pred "${recovered_run}/eval_${CHECKPOINT}/adata_pred.h5ad" \
    --outdir "${OUT_ROOT}/${method}/comparison"
done
echo "[$(date '+%F %T')] COMPLETE"
