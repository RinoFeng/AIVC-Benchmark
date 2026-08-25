#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/State"
BASE="${ROOT}/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_hvg"
SRC_H5AD="${SRC_H5AD:-${ROOT}/Parse_PBMC/data/processed_data_se_protein_hvg2000_only/train_data.h5ad}"
SORTER="${ROOT}/Script/sort_h5ad_by_obs_columns_highmem_dense.py"
VALIDATOR="${ROOT}/Script/validate_h5ad_group_contiguity.py"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"

DATA_ROOT="${DATA_ROOT:-${ROOT}/Parse_PBMC/data/context_zeroshot_protein_hvg2000_20260804/st_hvg_sorted}"
SPLIT_ROOT="${SPLIT_ROOT:-${ROOT}/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg}"
SEED="${SEED:-42}"
WRITE_ROW_CHUNK="${WRITE_ROW_CHUNK:-65536}"
OVERWRITE_SORT="${OVERWRITE_SORT:-0}"

mkdir -p "${DATA_ROOT}" "${SPLIT_ROOT}" "${ROOT}/tmp" "${ROOT}/tmp/matplotlib_cache" "${ROOT}/tmp/numba_cache"
export TMPDIR="${ROOT}/tmp"
export MPLCONFIGDIR="${ROOT}/tmp/matplotlib_cache"
export NUMBA_CACHE_DIR="${ROOT}/tmp/numba_cache"

require_file() { [[ -f "$1" ]] || { echo "[error] missing file: $1" >&2; exit 1; }; }
require_file "${SRC_H5AD}"
require_file "${SORTER}"
require_file "${VALIDATOR}"

write_toml_and_manifest() {
  local task="$1" dataset_name="$2" dataset_dir="$3" context_col="$4" batch_col="$5" val_contexts="$6" test_contexts="$7" train_contexts="$8"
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
  'source_h5ad': '${SRC_H5AD}',
  'dataset_dir': '${dataset_dir}',
  'toml_path': '${toml}',
  'columns': {'context_col': '${context_col}', 'batch_col': '${batch_col}', 'pert_col': 'cytokine', 'control_pert': 'PBS'},
  'splits': {
    'train_contexts': [x for x in '${train_contexts}'.split(',') if x],
    'val_contexts': [x for x in '${val_contexts}'.split(',') if x],
    'test_contexts': [x for x in '${test_contexts}'.split(',') if x],
    'rule': 'control-visible zero-shot: held-out context PBS/control cells are visible; perturbed cells are withheld for val/test.'
  },
  'preprocessing': {'gene_space': 'SE protein-space HVG2000', 'input_h5ad': '${SRC_H5AD}', 'sorted': True}
}
Path('${manifest}').write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + '\n')
PY
  echo "[toml] ${toml}"
  echo "[manifest] ${manifest}"
}

sort_one() {
  local task="$1" dataset_name="$2" sort_cols="$3" group_cols="$4" context_col="$5" batch_col="$6" val_contexts="$7" test_contexts="$8" train_contexts="$9"
  local dst_dir="${DATA_ROOT}/${task}"
  local dst_h5ad="${dst_dir}/train_data.h5ad"
  mkdir -p "${dst_dir}"
  echo "[prepare] task=${task}"
  echo "[source] ${SRC_H5AD}"
  echo "[sorted] ${dst_h5ad}"
  if [[ -f "${dst_h5ad}" && "${OVERWRITE_SORT}" != "1" ]]; then
    echo "[skip sort] exists: ${dst_h5ad}"
  else
    local overwrite_arg=()
    [[ "${OVERWRITE_SORT}" == "1" ]] && overwrite_arg=(--overwrite)
    "${PY}" "${SORTER}" \
      --input "${SRC_H5AD}" \
      --output "${dst_h5ad}" \
      --sort-cols "${sort_cols}" \
      --obsm-keys X_hvg \
      --write-row-chunk "${WRITE_ROW_CHUNK}" \
      "${overwrite_arg[@]}"
  fi
  "${PY}" "${VALIDATOR}" \
    --adata "${dst_h5ad}" \
    --group-cols "${group_cols}" \
    --output-json "${dst_dir}/contiguity_validation_${group_cols//,/_}.json"
  write_toml_and_manifest "${task}" "${dataset_name}" "${dst_dir}" "${context_col}" "${batch_col}" "${val_contexts}" "${test_contexts}" "${train_contexts}"
}

# 20260803 recommended split.
sort_one \
  "donor8_train1_val3_test_zeroshot" \
  "parse_pbmc_protein_hvg2000_donor8_train1_val3_test_zeroshot" \
  "donor,cytokine,cell_type" \
  "donor,cytokine" \
  "donor" \
  "cell_type" \
  "Donor1" \
  "Donor6,Donor3,Donor4" \
  "Donor2,Donor5,Donor7,Donor8,Donor10,Donor11,Donor12,Donor9"

sort_one \
  "celltype13_train1_val4_test_zeroshot" \
  "parse_pbmc_protein_hvg2000_celltype13_train1_val4_test_zeroshot" \
  "cell_type,cytokine,donor" \
  "cell_type,cytokine" \
  "cell_type" \
  "donor" \
  "cDC" \
  "B Intermediate/Memory,CD4 Memory,CD14 Mono,pDC" \
  "B Naive,CD16 Mono,CD4 Naive,CD8 Memory,CD8 Naive,HSPC,MAIT,NK,NK CD56bright,NKT,Treg,Plasmablast,ILC"

echo "[done] ST+HVG sorted h5ad and TOML prepared under:"
echo "  ${DATA_ROOT}"
echo "  ${SPLIT_ROOT}"
