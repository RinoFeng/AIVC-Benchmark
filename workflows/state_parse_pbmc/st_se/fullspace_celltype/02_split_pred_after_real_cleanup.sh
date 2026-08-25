#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/State"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SCRIPT_ROOT="${SCRIPT_ROOT:-${ROOT}/Script}"
BASE_DIR="${BASE_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
PRED_SRC="${PRED_SRC:-${BASE_DIR}/adata_pred.h5ad}"
SPLIT_ROOT="${SPLIT_ROOT:-${BASE_DIR}/split_by_cell_type_full_space_for_cell_eval}"
CELLTYPE_VALUES=("B Intermediate/Memory" "CD4 Memory" "CD14 Mono" "pDC")
X_CHUNK_ROWS="${X_CHUNK_ROWS:-8192}"
log(){ echo "[$(date '+%F %T')] $*"; }

[[ -f "${PRED_SRC}" ]] || { echo "[error] missing PRED_SRC=${PRED_SRC}" >&2; exit 1; }
mkdir -p "${SPLIT_ROOT}"
log "ST+SE celltype full-space pred split"
log "PRED_SRC=${PRED_SRC}"
log "SPLIT_ROOT=${SPLIT_ROOT}"
df -h /data_fast /data || true
ls -lh "${PRED_SRC}"

labels=(B_Intermediate_Memory CD4_Memory CD14_Mono pDC)
for label in "${labels[@]}"; do
  [[ -s "${SPLIT_ROOT}/${label}/adata_real.h5ad" ]] || {
    echo "[error] verified real split is missing for ${label}: ${SPLIT_ROOT}/${label}/adata_real.h5ad" >&2
    exit 1
  }
done

existing_pred=0
for label in "${labels[@]}"; do
  [[ -s "${SPLIT_ROOT}/${label}/adata_pred.h5ad" ]] && existing_pred=$((existing_pred + 1))
done

if [[ "${existing_pred}" == "${#labels[@]}" && "${FORCE_SPLIT:-0}" != "1" ]]; then
  log "skip: all four pred splits already exist under ${SPLIT_ROOT}"
elif [[ "${existing_pred}" != "0" && "${FORCE_SPLIT:-0}" != "1" ]]; then
  echo "[error] partial pred outputs detected (${existing_pred}/${#labels[@]}). Inspect them, then rerun with FORCE_SPLIT=1 to overwrite." >&2
  exit 1
else
  pred_bytes=$(stat -c '%s' "${PRED_SRC}")
  avail_bytes=$(df -PB1 "${SPLIT_ROOT}" | awk 'NR==2 {print $4}')
  # Dense split output is approximately source-sized. Keep 16 GiB free for metadata/temp overhead.
  required_bytes=$((pred_bytes + 16 * 1024 * 1024 * 1024))
  log "space preflight pred_bytes=${pred_bytes} avail_bytes=${avail_bytes} required_bytes=${required_bytes}"
  if (( avail_bytes < required_bytes )); then
    echo "[error] insufficient free space. Delete only the verified original adata_real.h5ad first; keep the four real splits." >&2
    exit 1
  fi
  split_args=(
    "${SCRIPT_ROOT}/split_dense_h5ad_by_categorical_obs_stream.py"
    --input "${PRED_SRC}"
    --out-root "${SPLIT_ROOT}"
    --split-col cell_type
    --output-name adata_pred.h5ad
    --x-chunk-rows "${X_CHUNK_ROWS}"
    --manifest-name split_dense_pred_manifest.json
    --values "${CELLTYPE_VALUES[@]}"
  )
  [[ "${FORCE_SPLIT:-0}" == "1" ]] && split_args+=(--overwrite)
  "${PYTHON_BIN}" "${split_args[@]}"
fi

log "pred split done; list pair outputs"
for label in "${labels[@]}"; do
  echo "--- ${label}"
  ls -lh "${SPLIT_ROOT}/${label}/adata_real.h5ad" "${SPLIT_ROOT}/${label}/adata_pred.h5ad"
done

log "verify pred/real pair shape, obs_names, var_names, and cell_type in chunks"
"${PYTHON_BIN}" - "${SPLIT_ROOT}" <<'PY'
from pathlib import Path
import sys

import h5py
import numpy as np

root = Path(sys.argv[1])
expected = {
    "B_Intermediate_Memory": "B Intermediate/Memory",
    "CD4_Memory": "CD4 Memory",
    "CD14_Mono": "CD14 Mono",
    "pDC": "pDC",
}

def decode(values):
    return np.asarray([x.decode() if isinstance(x, bytes) else str(x) for x in values])

ok = True
for label, value in expected.items():
    pred_path = root / label / "adata_pred.h5ad"
    real_path = root / label / "adata_real.h5ad"
    with h5py.File(pred_path, "r") as pred, h5py.File(real_path, "r") as real:
        shape_ok = tuple(pred["X"].shape) == tuple(real["X"].shape)
        var_ok = np.array_equal(decode(pred["var/_index"][:]), decode(real["var/_index"][:]))
        pred_categories = decode(pred["obs/cell_type/categories"][:]).tolist()
        pred_codes = pred["obs/cell_type/codes"][:]
        celltype_ok = value in pred_categories and np.all(pred_codes == pred_categories.index(value))
        obs_ok = True
        chunk = 131072
        for start in range(0, pred["X"].shape[0], chunk):
            end = min(start + chunk, pred["X"].shape[0])
            if not np.array_equal(
                decode(pred["obs/_index"][start:end]),
                decode(real["obs/_index"][start:end]),
            ):
                obs_ok = False
                break
        pair_ok = bool(shape_ok and var_ok and celltype_ok and obs_ok)
        ok = ok and pair_ok
        print(
            f"[pair-verify] {label} shape={pred['X'].shape} "
            f"shape_ok={shape_ok} obs_names_ok={obs_ok} var_names_ok={var_ok} "
            f"cell_type_ok={celltype_ok} ok={pair_ok}",
            flush=True,
        )
raise SystemExit(0 if ok else 1)
PY

df -h /data_fast /data || true
log "If verification looks correct and you need space, run cleanup script with CONFIRM_DELETE=1 DELETE_PRED=1."
