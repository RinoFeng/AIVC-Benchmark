#!/usr/bin/env bash
set -euo pipefail

PYTHON="${PYTHON:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SOURCE_PREPARED="${SOURCE_PREPARED:-/data/zyfeng/State/results/sle_external_validation_20260831/state_st_hvg_cohort_specific_se_protein_norm/c2_managed_vs_healthy/prepared}"
SOURCE_RUN="${SOURCE_RUN:-/data/zyfeng/State/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg/donor8_train1_val3_test_zeroshot/seed_42/donor8train_valDonor1_test3_seed42_st_hvg_protein_hvg2000_sorted_consecutive_150k}"
OUT_ROOT="${OUT_ROOT:-/data/zyfeng/State/results/sle_external_validation_20260901/state_st_hvg_delta_pilot}"
N_DONORS="${N_DONORS:-3}"
MAX_CELLS_PER_CONTEXT="${MAX_CELLS_PER_CONTEXT:-64}"
STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS:-8}"
FORCE_PREPARE="${FORCE_PREPARE:-0}"

SCENARIO="c2_managed_vs_healthy"
PREPARED="${OUT_ROOT}/${SCENARIO}/prepared"
mkdir -p "${OUT_ROOT}/logs"
LOG="${OUT_ROOT}/logs/st_hvg_delta_pilot.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1

echo "canonical_log=${LOG}"
echo "host=$(hostname) pid=$$ cwd=$(pwd)"
echo "source_prepared=${SOURCE_PREPARED}"
echo "out_root=${OUT_ROOT} n_donors=${N_DONORS} max_cells_per_context=${MAX_CELLS_PER_CONTEXT}"
echo "design=unanchored healthy basal -> frozen ST+HVG -> predicted cytokine minus predicted PBS"

force_args=()
[[ "${FORCE_PREPARE}" == "1" ]] && force_args+=(--force)
INPUT_H5AD="${PREPARED}/state_input/train_data.h5ad"
INPUT_COMPATIBLE=0
if [[ -s "${INPUT_H5AD}" ]]; then
  if "${PYTHON}" - "${INPUT_H5AD}" "${SOURCE_RUN}/var_dims.pkl" <<'PY'
import sys
import h5py
import pickle
import anndata as ad

with h5py.File(sys.argv[1], "r") as handle:
    var_keys = set(handle["var"].keys())
    gene_layout_ok = bool(var_keys & {"gene_name", "gene_name_index", "_index", "feature"})
with open(sys.argv[2], "rb") as handle:
    expected = pickle.load(handle)
adata = ad.read_h5ad(sys.argv[1], backed="r")
pert_dim = len(adata.obs["cytokine"].cat.categories)
batch_dim = len(adata.obs["cell_type"].cat.categories)
keys = list(zip(adata.obs["donor"].astype(str), adata.obs["cytokine"].astype(str)))
closed = set()
previous = None
consecutive = True
for key in keys:
    if key != previous:
        if key in closed:
            consecutive = False
            break
        if previous is not None:
            closed.add(previous)
        previous = key
compatible = (
    gene_layout_ok
    and pert_dim == int(expected["pert_dim"])
    and batch_dim == int(expected["batch_dim"])
    and consecutive
)
print(
    f"input_contract gene_layout_ok={gene_layout_ok} "
    f"pert_dim={pert_dim}/{expected['pert_dim']} batch_dim={batch_dim}/{expected['batch_dim']} "
    f"consecutive={consecutive}"
)
raise SystemExit(0 if compatible else 1)
PY
  then
    INPUT_COMPATIBLE=1
  else
    echo "prepared pilot uses a var layout unsupported by cell_load; rebuilding"
    force_args=(--force)
  fi
fi
if [[ ! -s "${INPUT_H5AD}" || "${FORCE_PREPARE}" == "1" || "${INPUT_COMPATIBLE}" != "1" ]]; then
  "${PYTHON}" "${SCRIPT_DIR}/build_sle_state_hvg_delta_pilot.py" \
    --source-prepared "${SOURCE_PREPARED}" \
    --outdir "${PREPARED}" \
    --n-donors "${N_DONORS}" \
    --max-cells-per-context "${MAX_CELLS_PER_CONTEXT}" \
    "${force_args[@]}"
else
  echo "reuse prepared pilot=${INPUT_H5AD}"
fi

echo "[$(date '+%F %T')] start frozen ST+HVG prediction and disease-delta ranking"
OUT_ROOT="${OUT_ROOT}" \
SCENARIOS="${SCENARIO}" \
DOMAIN_MODE=unanchored \
REQUIRE_GATE_PASS=0 \
SOURCE_RUN="${SOURCE_RUN}" \
STATE_PREDICT_NUM_WORKERS="${STATE_PREDICT_NUM_WORKERS}" \
bash "${SCRIPT_DIR}/run_sle_state_hvg_cohort_prediction.sh"

echo "[$(date '+%F %T')] COMPLETE"
echo "ranking=${OUT_ROOT}/${SCENARIO}/unanchored/disease_direction/cytokine_rank_summary.tsv"
echo "summary=${OUT_ROOT}/${SCENARIO}/unanchored/disease_direction/evaluation_summary.json"
