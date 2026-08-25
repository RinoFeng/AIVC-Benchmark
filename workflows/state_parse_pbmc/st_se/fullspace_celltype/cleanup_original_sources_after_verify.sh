#!/usr/bin/env bash
set -euo pipefail
BASE_DIR="${BASE_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
SPLIT_ROOT="${SPLIT_ROOT:-${BASE_DIR}/split_by_cell_type_full_space_for_cell_eval}"
REAL_SRC="${REAL_SRC:-${BASE_DIR}/adata_real.h5ad}"
PRED_SRC="${PRED_SRC:-${BASE_DIR}/adata_pred.h5ad}"
CONFIRM_DELETE="${CONFIRM_DELETE:-0}"
DELETE_REAL="${DELETE_REAL:-0}"
DELETE_PRED="${DELETE_PRED:-0}"
labels=(B_Intermediate_Memory CD4_Memory CD14_Mono pDC)

for label in "${labels[@]}"; do
  [[ -s "${SPLIT_ROOT}/${label}/adata_real.h5ad" ]] || { echo "[error] missing real split for ${label}" >&2; exit 1; }
  if [[ "${DELETE_PRED}" == "1" ]]; then
    [[ -s "${SPLIT_ROOT}/${label}/adata_pred.h5ad" ]] || { echo "[error] missing pred split for ${label}" >&2; exit 1; }
  fi
done

echo "[verify] split files present under ${SPLIT_ROOT}"
find "${SPLIT_ROOT}" -maxdepth 2 -type f -name 'adata_*.h5ad' -printf '%s %p\n' | sort -nr

delete_one(){
  local p="$1"
  [[ -f "${p}" ]] || { echo "[skip missing] ${p}"; return 0; }
  if [[ "${CONFIRM_DELETE}" == "1" ]]; then
    echo "[delete] ${p}"
    rm -f "${p}"
  else
    echo "[dry-run] would delete ${p}"
  fi
}

[[ "${DELETE_REAL}" == "1" ]] && delete_one "${REAL_SRC}"
[[ "${DELETE_PRED}" == "1" ]] && delete_one "${PRED_SRC}"

df -h /data_fast /data || true
