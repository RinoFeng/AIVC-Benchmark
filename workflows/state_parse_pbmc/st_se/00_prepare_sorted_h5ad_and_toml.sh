#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/State"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SORTER="${ROOT}/Script/sort_h5ad_by_obs_columns.py"
VALIDATOR="${ROOT}/Script/validate_h5ad_group_contiguity.py"
SRC_DONOR_SORTED="${SRC_DONOR_SORTED:-${ROOT}/Parse_PBMC/data/processed_data_se_protein_sorted/train_data.h5ad}"
DATA_ROOT="${DATA_ROOT:-${ROOT}/Parse_PBMC/data/context_zeroshot_protein_hvg2000_20260804/st_se_sorted}"
SPLIT_ROOT="${SPLIT_ROOT:-${ROOT}/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se}"
SEED="${SEED:-42}"
ROW_CHUNK="${ROW_CHUNK:-10000}"
CSR_ROW_CHUNK="${CSR_ROW_CHUNK:-50000}"
OVERWRITE_SORT="${OVERWRITE_SORT:-0}"

mkdir -p "${DATA_ROOT}" "${SPLIT_ROOT}" "${ROOT}/tmp" "${ROOT}/tmp/matplotlib_cache" "${ROOT}/tmp/numba_cache"
export TMPDIR="${ROOT}/tmp"
export MPLCONFIGDIR="${ROOT}/tmp/matplotlib_cache"
export NUMBA_CACHE_DIR="${ROOT}/tmp/numba_cache"

require_file() { [[ -f "$1" ]] || { echo "[error] missing file: $1" >&2; exit 1; }; }
require_file "${SRC_DONOR_SORTED}"
require_file "${SORTER}"
require_file "${VALIDATOR}"

write_toml_and_manifest() {
  local task="$1" dataset_name="$2" dataset_dir="$3" context_col="$4" batch_col="$5" val_contexts="$6" test_contexts="$7" train_contexts="$8" sorted_note="$9"
  local split_dir="${SPLIT_ROOT}/${task}/seed_${SEED}"
  local toml="${split_dir}/${dataset_name}_seed${SEED}.toml"
  local manifest="${split_dir}/${dataset_name}_seed${SEED}_manifest.json"
  mkdir -p "${split_dir}"
  cat > "${toml}" <<TOML
[datasets]
${dataset_name} = "${dataset_dir}"

[training]
${dataset_name} = "train"

[zeroshot]
TOML
  IFS=',' read -ra VALS <<< "${val_contexts}"
  for ctx in "${VALS[@]}"; do
    [[ -n "${ctx}" ]] && printf '"%s.%s" = "val"\n' "${dataset_name}" "${ctx}" >> "${toml}"
  done
  IFS=',' read -ra TESTS <<< "${test_contexts}"
  for ctx in "${TESTS[@]}"; do
    [[ -n "${ctx}" ]] && printf '"%s.%s" = "test"\n' "${dataset_name}" "${ctx}" >> "${toml}"
  done
  cat >> "${toml}" <<'TOML'

[fewshot]
TOML
  python - <<PY
import json
from pathlib import Path
manifest = {
  'manifest_version': 1,
  'dataset_name': '${dataset_name}',
  'protocol': 'zeroshot_control_visible_multi_context',
  'task_name': '${task}',
  'seed': ${SEED},
  'source_h5ad': '${SRC_DONOR_SORTED}',
  'dataset_dir': '${dataset_dir}',
  'toml_path': '${toml}',
  'columns': {'context_col': '${context_col}', 'batch_col': '${batch_col}', 'pert_col': 'cytokine', 'control_pert': 'PBS'},
  'splits': {
    'train_contexts': [x for x in '${train_contexts}'.split(',') if x],
    'val_contexts': [x for x in '${val_contexts}'.split(',') if x],
    'test_contexts': [x for x in '${test_contexts}'.split(',') if x],
    'rule': 'control-visible zero-shot: held-out context PBS/control cells are visible; perturbed cells are withheld for val/test.'
  },
  'preprocessing': {'gene_space': 'SE protein gene-space with X_state', 'embed_key': 'X_state', 'output_space': 'all', 'sorted_note': '${sorted_note}'}
}
Path('${manifest}').write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + '\n')
PY
  echo "[toml] ${toml}"
  echo "[manifest] ${manifest}"
}

prepare_donor() {
  local task="donor8_train1_val3_test_zeroshot"
  local dataset_name="parse_pbmc_st_se_protein_donor8_train1_val3_test_zeroshot"
  local dst_dir="${DATA_ROOT}/${task}"
  mkdir -p "${dst_dir}"
  if [[ ! -e "${dst_dir}/train_data.h5ad" ]]; then
    ln -s "${SRC_DONOR_SORTED}" "${dst_dir}/train_data.h5ad"
  fi
  "${PY}" "${VALIDATOR}" \
    --adata "${dst_dir}/train_data.h5ad" \
    --group-cols donor,cytokine \
    --output-json "${dst_dir}/contiguity_validation_donor_cytokine.json"
  write_toml_and_manifest \
    "${task}" "${dataset_name}" "${dst_dir}" "donor" "cell_type" \
    "Donor1" "Donor6,Donor3,Donor4" \
    "Donor2,Donor5,Donor7,Donor8,Donor10,Donor11,Donor12,Donor9" \
    "Reuses existing donor,cytokine-sorted ST+SE h5ad via symlink."
}

prepare_celltype() {
  local task="celltype13_train1_val4_test_zeroshot"
  local dataset_name="parse_pbmc_st_se_protein_celltype13_train1_val4_test_zeroshot"
  local dst_dir="${DATA_ROOT}/${task}"
  local dst_h5ad="${dst_dir}/train_data.h5ad"
  mkdir -p "${dst_dir}"
  if [[ -f "${dst_h5ad}" && "${OVERWRITE_SORT}" != "1" ]]; then
    echo "[skip sort] exists: ${dst_h5ad}"
  else
    local overwrite_arg=()
    [[ "${OVERWRITE_SORT}" == "1" ]] && overwrite_arg=(--overwrite)
    "${PY}" "${SORTER}" \
      --input "${SRC_DONOR_SORTED}" \
      --output "${dst_h5ad}" \
      --sort-cols cell_type,cytokine,donor \
      --obsm-keys X_state \
      --row-chunk "${ROW_CHUNK}" \
      --csr-row-chunk "${CSR_ROW_CHUNK}" \
      "${overwrite_arg[@]}"
  fi
  "${PY}" "${VALIDATOR}" \
    --adata "${dst_h5ad}" \
    --group-cols cell_type,cytokine \
    --output-json "${dst_dir}/contiguity_validation_celltype_cytokine.json"
  write_toml_and_manifest \
    "${task}" "${dataset_name}" "${dst_dir}" "cell_type" "donor" \
    "cDC" "B Intermediate/Memory,CD4 Memory,CD14 Mono,pDC" \
    "B Naive,CD16 Mono,CD4 Naive,CD8 Memory,CD8 Naive,HSPC,MAIT,NK,NK CD56bright,NKT,Treg,Plasmablast,ILC" \
    "Newly sorted by cell_type,cytokine,donor for consecutive loading."
}

prepare_donor
prepare_celltype

echo "[done] ST+SE sorted h5ad/TOML prepared under:"
echo "  ${DATA_ROOT}"
echo "  ${SPLIT_ROOT}"
