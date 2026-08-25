#!/usr/bin/env bash
set -euo pipefail

# Fast ST+SE celltype full-protein -> HVG2000 extraction using sequential row streaming.
#
# This avoids both slow random column reads and full-X-in-memory extraction:
#   read row block across all native genes -> subset HVG columns in memory -> write output block.
#
# Space-aware default is non-destructive. For the current /data space situation,
# run with DELETE_LOCAL_PRED_AFTER_EXTRACT=1 and DELETE_LOCAL_REAL_AFTER_EXTRACT=1
# after you are comfortable with deleting the local full-file cache copies.

ROOT="${ROOT:-/data/zyfeng/State}"
STATE_ENV="${STATE_ENV:-state_env}"
PYTHON_BIN="${PYTHON_BIN:-/home/ziyao_feng/miniforge3/envs/${STATE_ENV}/bin/python}"
STREAM_SCRIPT="${STREAM_SCRIPT:-${ROOT}/Script/extract_h5ad_to_gene_list_stream_rows.py}"

TASK_NAME="celltype13_train1_val4_test_zeroshot"
RUN_TAG="celltype_val_cDC_test4_seed42_st_se_protein_sorted_safeconsecutive_150k"
SRC_DIR="${SRC_DIR:-/data_fast/zyfeng/State_prediction_adatas_archive_20260810/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt}"
LOCAL_FULL_DIR="${LOCAL_FULL_DIR:-${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_local_full_cache_20260818/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt}"
OUT_DIR="${OUT_DIR:-${ROOT}/results/state/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_se_hvg2000_clean/${TASK_NAME}/seed_42/${RUN_TAG}/eval_best.ckpt/hvg2000_clean_pair}"

GENE_LIST="${GENE_LIST:-${ROOT}/results/summary/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/celltype/pca_eval_genes.txt}"
VAR_GENE_LIST="${VAR_GENE_LIST:-${ROOT}/Parse_PBMC/data/raw_se_protein_gene_space/matched_se_protein_genes.txt}"

ROW_BLOCK_SIZE="${ROW_BLOCK_SIZE:-32768}"
WRITE_CHUNK_ROWS="${WRITE_CHUNK_ROWS:-2048}"
COMPRESSION="${COMPRESSION:-none}"
FORCE_EXTRACT="${FORCE_EXTRACT:-0}"
COPY_PRED_TO_LOCAL="${COPY_PRED_TO_LOCAL:-1}"
COPY_REAL_TO_LOCAL="${COPY_REAL_TO_LOCAL:-1}"
DELETE_LOCAL_PRED_AFTER_EXTRACT="${DELETE_LOCAL_PRED_AFTER_EXTRACT:-0}"
DELETE_LOCAL_REAL_AFTER_EXTRACT="${DELETE_LOCAL_REAL_AFTER_EXTRACT:-0}"
VALIDATE="${VALIDATE:-1}"

export PYTHONUNBUFFERED=1
export HDF5_USE_FILE_LOCKING="${HDF5_USE_FILE_LOCKING:-FALSE}"
export TMPDIR="${TMPDIR:-${ROOT}/tmp/stse_celltype_stream_hvg2000}"
mkdir -p "${LOCAL_FULL_DIR}" "${OUT_DIR}" "${TMPDIR}"

log() { printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"; }

copy_to_local() {
  local label="$1" src="$2" dst="$3" enabled="$4"
  if [[ -s "${dst}" ]]; then
    log "${label}: reuse local full file ${dst} ($(du -h "${dst}" | awk '{print $1}'))"
    return 0
  fi
  if [[ "${enabled}" != "1" ]]; then
    log "ERROR ${label}: local full file missing and copy disabled: ${dst}"
    exit 1
  fi
  [[ -s "${src}" ]] || { log "ERROR missing source ${src}"; exit 1; }
  log "${label}: copy source to local start $(du -h "${src}" | awk '{print $1}')"
  df -h /data /data_fast || true
  local tmp="${dst}.tmp"
  rm -f "${tmp}"
  cp -av "${src}" "${tmp}"
  mv -f "${tmp}" "${dst}"
  log "${label}: copy done ${dst} ($(du -h "${dst}" | awk '{print $1}'))"
}

extract_one() {
  local label="$1" input="$2" output="$3"
  local force_arg=()
  local validate_arg=()
  [[ "${FORCE_EXTRACT}" == "1" ]] && force_arg=(--force)
  [[ "${VALIDATE}" == "1" ]] && validate_arg=(--validate)
  if [[ "${FORCE_EXTRACT}" != "1" && -s "${output}" ]]; then
    log "${label}: reuse output ${output} ($(du -h "${output}" | awk '{print $1}'))"
    return 0
  fi
  log "${label}: stream extract start input=$(du -h "${input}" | awk '{print $1}') output=${output}"
  "${PYTHON_BIN}" "${STREAM_SCRIPT}" \
    --input "${input}" \
    --output "${output}" \
    --gene-list "${GENE_LIST}" \
    --var-gene-list "${VAR_GENE_LIST}" \
    --row-block-size "${ROW_BLOCK_SIZE}" \
    --write-chunk-rows "${WRITE_CHUNK_ROWS}" \
    --compression "${COMPRESSION}" \
    "${force_arg[@]}" \
    "${validate_arg[@]}"
  log "${label}: stream extract done output=$(du -h "${output}" | awk '{print $1}')"
}

delete_local_if_requested() {
  local label="$1" path="$2" enabled="$3"
  if [[ "${enabled}" == "1" ]]; then
    [[ -s "${path}" ]] || { log "${label}: no local full file to delete: ${path}"; return 0; }
    log "${label}: delete local full file after validated extract: ${path}"
    rm -f "${path}"
    df -h /data /data_fast || true
  else
    log "${label}: keep local full file ${path}"
  fi
}

PRED_SRC="${SRC_DIR}/adata_pred.h5ad"
REAL_SRC="${SRC_DIR}/adata_real.h5ad"
PRED_LOCAL="${LOCAL_FULL_DIR}/adata_pred.h5ad"
REAL_LOCAL="${LOCAL_FULL_DIR}/adata_real.h5ad"
PRED_OUT="${OUT_DIR}/adata_pred.h5ad"
REAL_OUT="${OUT_DIR}/adata_real.h5ad"

log "ST+SE celltype stream-row HVG2000 extraction start"
log "src_dir=${SRC_DIR}"
log "local_full_dir=${LOCAL_FULL_DIR}"
log "out_dir=${OUT_DIR}"
log "row_block_size=${ROW_BLOCK_SIZE} compression=${COMPRESSION} force=${FORCE_EXTRACT} validate=${VALIDATE}"
df -h /data /data_fast || true

copy_to_local "pred" "${PRED_SRC}" "${PRED_LOCAL}" "${COPY_PRED_TO_LOCAL}"
extract_one "pred" "${PRED_LOCAL}" "${PRED_OUT}"
delete_local_if_requested "pred" "${PRED_LOCAL}" "${DELETE_LOCAL_PRED_AFTER_EXTRACT}"

copy_to_local "real" "${REAL_SRC}" "${REAL_LOCAL}" "${COPY_REAL_TO_LOCAL}"
extract_one "real" "${REAL_LOCAL}" "${REAL_OUT}"
delete_local_if_requested "real" "${REAL_LOCAL}" "${DELETE_LOCAL_REAL_AFTER_EXTRACT}"

cat > "${OUT_DIR}/stream_extract_pair_manifest.json" <<JSON
{
  "adata_pred": "${PRED_OUT}",
  "adata_real": "${REAL_OUT}",
  "source_pred": "${PRED_SRC}",
  "source_real": "${REAL_SRC}",
  "local_pred": "${PRED_LOCAL}",
  "local_real": "${REAL_LOCAL}",
  "gene_list": "${GENE_LIST}",
  "var_gene_list": "${VAR_GENE_LIST}",
  "row_block_size": ${ROW_BLOCK_SIZE},
  "compression": "${COMPRESSION}"
}
JSON

ls -lh "${PRED_OUT}" "${REAL_OUT}"
log "ST+SE celltype stream-row HVG2000 extraction done"
