#!/usr/bin/env bash
set -euo pipefail

# Split archived Parse-PBMC State ST+SE celltype prediction AnnData files by held-out cell_type.
# Space-safe workflow:
#   1) split adata_pred.h5ad into four celltype files
#   2) optionally delete original adata_pred.h5ad after verification
#   3) split adata_real.h5ad into four celltype files
#   4) optionally delete original adata_real.h5ad after verification
#
# Recommended first run:
#   DRY_RUN=1 bash split_celltype_st_se_eval_adatas_by_celltype.sh
# Actual space-saving run:
#   DELETE_ORIGINALS=1 bash split_celltype_st_se_eval_adatas_by_celltype.sh

ROOT="/data/zyfeng/State"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/state_env/bin/python}"
SPLIT_PY="${SPLIT_PY:-${ROOT}/Script/split_h5ad_by_obs_values.py}"
export PYTHONUNBUFFERED=1
export TMPDIR="${TMPDIR:-${ROOT}/tmp_split_st_se_celltype}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
mkdir -p "${TMPDIR}" "${MPLCONFIGDIR}" "${NUMBA_CACHE_DIR}"

BASE_DIR="${BASE_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/celltype13_train1_val4_test_zeroshot/seed_42/celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k/eval_best.ckpt}"
OUT_ROOT="${OUT_ROOT:-${BASE_DIR}/split_by_cell_type_for_cell_eval}"
SPLIT_COL="${SPLIT_COL:-cell_type}"
COMPRESSION="${COMPRESSION:-}"
DELETE_ORIGINALS="${DELETE_ORIGINALS:-0}"
DRY_RUN="${DRY_RUN:-0}"
OVERWRITE="${OVERWRITE:-0}"
DROP_LAYERS="${DROP_LAYERS:-0}"
MAX_MEMORY_GB="${MAX_MEMORY_GB:-600}"
REQUIRE_CONTIGUOUS="${REQUIRE_CONTIGUOUS:-1}"
NO_FAST_CONTIGUOUS="${NO_FAST_CONTIGUOUS:-0}"

# cDC is validation in this split; the four test celltypes are below.
VALUES=(
  "B Intermediate/Memory"
  "CD4 Memory"
  "CD14 Mono"
  "pDC"
)

common_flags=(
  --out-root "${OUT_ROOT}"
  --split-col "${SPLIT_COL}"
  --values "${VALUES[@]}"
)
if [[ -n "${COMPRESSION}" ]]; then
  common_flags+=(--compression "${COMPRESSION}")
fi
if [[ "${DELETE_ORIGINALS}" == "1" ]]; then
  common_flags+=(--delete-source-after-verify)
fi
if [[ "${DRY_RUN}" == "1" ]]; then
  common_flags+=(--dry-run)
fi
if [[ "${OVERWRITE}" == "1" ]]; then
  common_flags+=(--overwrite)
fi
if [[ "${DROP_LAYERS}" == "1" ]]; then
  common_flags+=(--drop-layers)
fi
common_flags+=(--max-memory-gb "${MAX_MEMORY_GB}")
if [[ "${REQUIRE_CONTIGUOUS}" == "1" ]]; then
  common_flags+=(--require-contiguous)
fi
if [[ "${NO_FAST_CONTIGUOUS}" == "1" ]]; then
  common_flags+=(--no-fast-contiguous)
fi

log() { echo "[$(date '+%F %T')] $*"; }

log "split State ST+SE celltype eval adatas"
log "base_dir=${BASE_DIR}"
log "out_root=${OUT_ROOT}"
log "split_col=${SPLIT_COL}"
log "values=${VALUES[*]}"
log "delete_originals=${DELETE_ORIGINALS} dry_run=${DRY_RUN} overwrite=${OVERWRITE} drop_layers=${DROP_LAYERS} compression=${COMPRESSION:-none}"
log "max_memory_gb=${MAX_MEMORY_GB} require_contiguous=${REQUIRE_CONTIGUOUS} no_fast_contiguous=${NO_FAST_CONTIGUOUS}"
df -h /data /data_fast || true
ls -lh "${BASE_DIR}"/adata_*.h5ad 2>/dev/null || true

if [[ -f "${BASE_DIR}/adata_pred.h5ad" ]]; then
  log "step 1/4 split pred"
  "${PYTHON_BIN}" "${SPLIT_PY}" \
    --input "${BASE_DIR}/adata_pred.h5ad" \
    --output-name "adata_pred.h5ad" \
    "${common_flags[@]}"
else
  log "skip pred: source missing ${BASE_DIR}/adata_pred.h5ad"
fi

df -h /data /data_fast || true

if [[ -f "${BASE_DIR}/adata_real.h5ad" ]]; then
  log "step 2/4 split real"
  "${PYTHON_BIN}" "${SPLIT_PY}" \
    --input "${BASE_DIR}/adata_real.h5ad" \
    --output-name "adata_real.h5ad" \
    "${common_flags[@]}"
else
  log "skip real: source missing ${BASE_DIR}/adata_real.h5ad"
fi

if [[ "${DRY_RUN}" == "1" ]]; then
  log "dry-run: skip pair verification and README writing"
  exit 0
fi

log "step 3/4 verify split pairs"
"${PYTHON_BIN}" - <<PY
from pathlib import Path
import anndata as ad
root=Path(${OUT_ROOT@Q})
labels=['B_Intermediate_Memory','CD4_Memory','CD14_Mono','pDC']
ok=True
for label in labels:
    pred=root/label/'adata_pred.h5ad'
    real=root/label/'adata_real.h5ad'
    if not pred.exists() or not real.exists():
        print(f'[verify] {label} missing pred_or_real pred={pred.exists()} real={real.exists()}', flush=True)
        ok=False
        continue
    p=ad.read_h5ad(pred, backed='r')
    r=ad.read_h5ad(real, backed='r')
    try:
        same_shape=p.shape==r.shape
        same_obs=(p.obs_names.to_numpy()==r.obs_names.to_numpy()).all()
        same_var=(p.var_names.to_numpy()==r.var_names.to_numpy()).all()
        print(f'[verify] {label} pred={p.shape} real={r.shape} same_shape={same_shape} same_obs={same_obs} same_var={same_var}', flush=True)
        ok = ok and same_shape and same_obs and same_var
    finally:
        p.file.close(); r.file.close()
raise SystemExit(0 if ok else 1)
PY

log "step 4/4 write README"
cat > "${OUT_ROOT}/README.md" <<EOF
# State ST+SE celltype prediction AnnData split by cell_type

Source directory:

\`\`\`text
${BASE_DIR}
\`\`\`

Split column:

\`\`\`text
${SPLIT_COL}
\`\`\`

Test celltypes:

\`\`\`text
B Intermediate/Memory -> B_Intermediate_Memory
CD4 Memory -> CD4_Memory
CD14 Mono -> CD14_Mono
pDC -> pDC
\`\`\`

Each subdirectory contains:

\`\`\`text
adata_pred.h5ad
adata_real.h5ad
\`\`\`

For cell-eval, run \`run_cell_eval_st_se_celltype_split_full.sh\`.
EOF

log "done split: ${OUT_ROOT}"
find "${OUT_ROOT}" -maxdepth 2 -type f -printf '%TY-%Tm-%Td %TH:%TM %12s %p\n' | sort | tail -80
