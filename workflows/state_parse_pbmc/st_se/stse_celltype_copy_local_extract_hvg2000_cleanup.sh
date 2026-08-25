#!/usr/bin/env bash
set -euo pipefail

# Stage State ST+SE celltype full-space h5ads from /data_fast to /data one-by-one,
# extract clean 2000-HVG h5ads from local disk, then optionally delete only the
# local staged full-space copies. Source files under /data_fast are never removed.

ROOT="${ROOT:-/data/zyfeng/State}"
STATE_ENV="${STATE_ENV:-state_env}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/python}"
EXTRACT_SINGLE="${EXTRACT_SINGLE:-${ROOT}/Script/extract_single_h5ad_to_gene_list_clean.py}"

TASK_NAME="${TASK_NAME:-celltype13_train1_val4_test_zeroshot}"
RUN_TAG="${RUN_TAG:-celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k}"
SRC_DIR="${SRC_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt}"
LOCAL_FULL_DIR="${LOCAL_FULL_DIR:-${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_local_full_cache_20260818/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt}"
OUT_DIR="${OUT_DIR:-${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_hvg2000_clean/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt/hvg2000_clean_pair}"
LOG_DIR="${LOG_DIR:-${ROOT}/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/st_se/logs}"

TEMPLATE_ROOT="${TEMPLATE_ROOT:-${ROOT}/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates}"
GENE_LIST="${GENE_LIST:-${TEMPLATE_ROOT}/celltype/pca_eval_genes.txt}"
VAR_GENE_LIST="${VAR_GENE_LIST:-${ROOT}/Parse_PBMC/data/raw_se_protein_gene_space/matched_se_protein_genes.txt}"

COMPRESSION="${COMPRESSION:-lzf}"
READ_MODE="${READ_MODE:-full_x_then_subset}"
MAX_MEMORY_GB="${MAX_MEMORY_GB:-800}"
FORCE_COPY="${FORCE_COPY:-0}"
FORCE_EXTRACT="${FORCE_EXTRACT:-0}"
DELETE_LOCAL_FULL_AFTER_EXTRACT="${DELETE_LOCAL_FULL_AFTER_EXTRACT:-0}"
VERIFY_N_VARS="${VERIFY_N_VARS:-2000}"

export PYTHONUNBUFFERED=1
export HDF5_USE_FILE_LOCKING="${HDF5_USE_FILE_LOCKING:-FALSE}"
export TMPDIR="${TMPDIR:-${ROOT}/tmp/stse_celltype_hvg_local_extract}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${ROOT}/tmp/numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/tmp/matplotlib_cache}"
mkdir -p "${LOCAL_FULL_DIR}" "${OUT_DIR}" "${LOG_DIR}" "${TMPDIR}" "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"

log() { printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"; }
size_bytes() { stat -c '%s' "$1"; }
size_human() { du -h "$1" | awk '{print $1}'; }

copy_to_local() {
  local src="$1" dst="$2"
  [[ -s "${src}" ]] || { log "ERROR missing source ${src}"; exit 1; }
  local src_size dst_size
  src_size="$(size_bytes "${src}")"
  if [[ -s "${dst}" ]]; then
    dst_size="$(size_bytes "${dst}")"
    if [[ "${FORCE_COPY}" != "1" && "${src_size}" == "${dst_size}" ]]; then
      log "reuse local full copy: ${dst} ($(size_human "${dst}"))"
      return 0
    fi
    log "remove incomplete/stale local copy: ${dst}"
    rm -f "${dst}" "${dst}.tmp"
  fi
  log "copy start: ${src} -> ${dst} ($(size_human "${src}"))"
  cp -av "${src}" "${dst}.tmp"
  mv -f "${dst}.tmp" "${dst}"
  dst_size="$(size_bytes "${dst}")"
  if [[ "${src_size}" != "${dst_size}" ]]; then
    log "ERROR copy size mismatch: src=${src_size} dst=${dst_size} path=${dst}"
    exit 1
  fi
  log "copy done: ${dst} ($(size_human "${dst}"))"
}

verify_hvg() {
  local out="$1" label="$2"
  "${PYTHON_BIN}" - "${out}" "${VERIFY_N_VARS}" "${label}" <<'PY'
import sys
import anndata as ad
path, expected, label = sys.argv[1], int(sys.argv[2]), sys.argv[3]
a = ad.read_h5ad(path, backed='r')
try:
    print(f"verify {label}: shape={a.shape} n_vars={a.n_vars} path={path}", flush=True)
    if a.n_vars != expected:
        raise SystemExit(f"ERROR {label}: expected n_vars={expected}, got {a.n_vars}")
finally:
    a.file.close()
PY
}

extract_one_kind() {
  local kind="$1" label="$2"
  local src="${SRC_DIR}/adata_${kind}.h5ad"
  local local_full="${LOCAL_FULL_DIR}/adata_${kind}.h5ad"
  local out="${OUT_DIR}/adata_${kind}.h5ad"
  local force_arg=()
  [[ "${FORCE_EXTRACT}" == "1" ]] && force_arg=(--force)

  copy_to_local "${src}" "${local_full}"

  if [[ -s "${out}" && "${FORCE_EXTRACT}" != "1" ]]; then
    log "reuse extracted ${label}: ${out} ($(size_human "${out}"))"
    verify_hvg "${out}" "${label}"
  else
    log "extract ${label} HVG2000 start from local full file"
    "${PYTHON_BIN}" "${EXTRACT_SINGLE}" \
      --input "${local_full}" \
      --output "${out}" \
      --gene-list "${GENE_LIST}" \
      --var-gene-list "${VAR_GENE_LIST}" \
      --label "${label}" \
      --compression "${COMPRESSION}" \
      --read-mode "${READ_MODE}" \
      --max-memory-gb "${MAX_MEMORY_GB}" \
      "${force_arg[@]}"
    verify_hvg "${out}" "${label}"
    log "extract ${label} done: ${out} ($(size_human "${out}"))"
  fi

  if [[ "${DELETE_LOCAL_FULL_AFTER_EXTRACT}" == "1" ]]; then
    log "delete local staged full file only: ${local_full}"
    rm -f "${local_full}" "${local_full}.tmp"
  else
    log "keep local staged full file: ${local_full}"
  fi
}

log "ST+SE celltype local-copy HVG2000 extraction start"
log "src_dir=${SRC_DIR}"
log "local_full_dir=${LOCAL_FULL_DIR}"
log "out_dir=${OUT_DIR}"
log "read_mode=${READ_MODE} max_memory_gb=${MAX_MEMORY_GB} compression=${COMPRESSION} delete_local_full_after_extract=${DELETE_LOCAL_FULL_AFTER_EXTRACT}"
df -h /data /data_fast || true
[[ -s "${GENE_LIST}" ]] || { log "ERROR missing gene list ${GENE_LIST}"; exit 1; }
[[ -s "${VAR_GENE_LIST}" ]] || { log "ERROR missing var gene list ${VAR_GENE_LIST}"; exit 1; }

extract_one_kind pred pred
extract_one_kind real real

cat > "${OUT_DIR}/local_copy_extract_manifest.json" <<JSON
{
  "source_dir": "${SRC_DIR}",
  "local_full_dir": "${LOCAL_FULL_DIR}",
  "out_dir": "${OUT_DIR}",
  "gene_list": "${GENE_LIST}",
  "var_gene_list": "${VAR_GENE_LIST}",
  "read_mode": "${READ_MODE}",
  "max_memory_gb": "${MAX_MEMORY_GB}",
  "compression": "${COMPRESSION}",
  "delete_local_full_after_extract": "${DELETE_LOCAL_FULL_AFTER_EXTRACT}"
}
JSON
ls -lh "${OUT_DIR}/adata_pred.h5ad" "${OUT_DIR}/adata_real.h5ad"
df -h /data /data_fast || true
log "ST+SE celltype local-copy HVG2000 extraction done"
