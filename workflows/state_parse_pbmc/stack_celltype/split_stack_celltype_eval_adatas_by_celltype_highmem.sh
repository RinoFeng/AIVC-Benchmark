#!/usr/bin/env bash
set -euo pipefail

# High-memory Stack celltype h5ad splitter.
# It preloads sparse CSR arrays into RAM for faster splitting, but never densifies X.

STATE_ENV="${STATE_ENV:-state_env}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/python}"
SPLITTER="${SPLITTER:-/data/zyfeng/State/Script/split_sparse_h5ad_by_categorical_obs.py}"

RUN_DIR="${RUN_DIR:-/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/stack_generation/eval}"
OUT_ROOT="${OUT_ROOT:-${RUN_DIR}/split_by_cell_type_for_cell_eval}"
SPLIT_COL="${SPLIT_COL:-cell_type}"

PRED="${PRED:-${RUN_DIR}/prediction_all_4celltypes_91cytokines.h5ad}"
REAL="${REAL:-${RUN_DIR}/real_all_4celltypes_91cytokines.h5ad}"

RUN_PRED="${RUN_PRED:-1}"
RUN_REAL="${RUN_REAL:-1}"

VALUES=(
  "B Intermediate/Memory"
  "CD4 Memory"
  "CD14 Mono"
  "pDC"
)

log() {
  printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

require_file() {
  local path="$1"
  [[ -f "${path}" ]] || { log "ERROR missing file: ${path}"; exit 1; }
  [[ ! -f "${path}.part" ]] || { log "ERROR incomplete copy still exists: ${path}.part"; exit 1; }
}

require_file "${PRED}"
require_file "${REAL}"
mkdir -p "${OUT_ROOT}"

log "HIGHMEM split start"
log "run_dir=${RUN_DIR}"
log "out_root=${OUT_ROOT}"
log "split_col=${SPLIT_COL}"
log "run_pred=${RUN_PRED} run_real=${RUN_REAL}"
log "expected RAM: pred roughly 150-220GB peak, real roughly 60-100GB peak; X is not densified"
ls -lh "${PRED}" "${REAL}"
df -h "${OUT_ROOT}"

if [[ "${RUN_PRED}" == "1" ]]; then
  log "split prediction highmem start"
  "${PYTHON_BIN}" "${SPLITTER}" \
    --input "${PRED}" \
    --out-root "${OUT_ROOT}" \
    --split-col "${SPLIT_COL}" \
    --output-name adata_pred.h5ad \
    --manifest-name adata_pred_split_manifest.json \
    --preload-csr \
    --values "${VALUES[@]}"
  log "split prediction highmem done"
fi

if [[ "${RUN_REAL}" == "1" ]]; then
  log "split real highmem start"
  "${PYTHON_BIN}" "${SPLITTER}" \
    --input "${REAL}" \
    --out-root "${OUT_ROOT}" \
    --split-col "${SPLIT_COL}" \
    --output-name adata_real.h5ad \
    --manifest-name adata_real_split_manifest.json \
    --preload-csr \
    --values "${VALUES[@]}"
  log "split real highmem done"
fi

log "validate split pairs"
"${PYTHON_BIN}" - "${OUT_ROOT}" "${VALUES[@]}" <<'PY'
import sys
from pathlib import Path
import re
import anndata as ad

out_root = Path(sys.argv[1])
values = sys.argv[2:]

def safe_name(value: str) -> str:
    value = value.strip().replace("/", "_")
    value = re.sub(r"[^A-Za-z0-9._+-]+", "_", value)
    value = re.sub(r"_+", "_", value).strip("_")
    return value or "empty"

print("cell_type_safe\tpred_shape\treal_shape\tpred_size_gib\treal_size_gib\tpred_path\treal_path", flush=True)
for value in values:
    d = out_root / safe_name(value)
    pred = d / "adata_pred.h5ad"
    real = d / "adata_real.h5ad"
    pred_shape = real_shape = "MISSING"
    pred_size = real_size = "NA"
    if pred.exists():
        ap = ad.read_h5ad(pred, backed="r")
        pred_shape = str(ap.shape)
        pred_size = f"{pred.stat().st_size / (1024**3):.2f}"
        ap.file.close()
    if real.exists():
        ar = ad.read_h5ad(real, backed="r")
        real_shape = str(ar.shape)
        real_size = f"{real.stat().st_size / (1024**3):.2f}"
        ar.file.close()
    print(f"{safe_name(value)}\t{pred_shape}\t{real_shape}\t{pred_size}\t{real_size}\t{pred}\t{real}", flush=True)
PY

log "HIGHMEM split done"
