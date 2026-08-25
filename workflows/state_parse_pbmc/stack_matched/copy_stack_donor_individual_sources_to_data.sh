#!/usr/bin/env bash
set -euo pipefail

SRC_DIR="${SRC_DIR:-/data_fast/xue_li4/stack_model/stack_parse_pbmc_fine_tuning/stack_generation/eval}"
DST_DIR="${DST_DIR:-/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/local_sources_20260818/donor}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/stack_matched/logs}"
DONORS="${DONORS:-Donor3 Donor4 Donor6}"

mkdir -p "${DST_DIR}" "${LOG_DIR}"
MANIFEST="${DST_DIR}/copy_manifest.tsv"
TMP_MANIFEST="${MANIFEST}.tmp"

log() { printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"; }
size_bytes() { stat -c '%s' "$1"; }
size_human() { du -h "$1" | awk '{print $1}'; }
copy_one() {
  local src="$1" dst="$2"
  [[ -s "${src}" ]] || { log "ERROR missing source: ${src}"; exit 1; }
  mkdir -p "$(dirname "${dst}")"
  local src_size dst_size
  src_size="$(size_bytes "${src}")"
  if [[ -s "${dst}" ]]; then
    dst_size="$(size_bytes "${dst}")"
    if [[ "${src_size}" == "${dst_size}" ]]; then
      log "reuse verified local copy: ${dst} ($(size_human "${dst}"))"
      return 0
    fi
    log "local file exists but size mismatch; recopy: ${dst} src=${src_size} dst=${dst_size}"
    rm -f "${dst}.tmp"
  fi
  log "copy start: ${src} -> ${dst} ($(size_human "${src}"))"
  cp -av "${src}" "${dst}.tmp"
  mv -f "${dst}.tmp" "${dst}"
  dst_size="$(size_bytes "${dst}")"
  if [[ "${src_size}" != "${dst_size}" ]]; then
    log "ERROR size mismatch after copy: ${dst} src=${src_size} dst=${dst_size}"
    exit 1
  fi
  log "copy done: ${dst} ($(size_human "${dst}"))"
}

log "Stack donor individual source copy start"
df -h /data /data_fast || true
printf 'donor\tkind\tsource\tdestination\tsize_bytes\n' > "${TMP_MANIFEST}"
for donor in ${DONORS}; do
  for kind in prediction real; do
    src="${SRC_DIR}/${kind}_${donor}_91cytokines.h5ad"
    dst="${DST_DIR}/${kind}_${donor}_91cytokines.h5ad"
    copy_one "${src}" "${dst}"
    printf '%s\t%s\t%s\t%s\t%s\n' "${donor}" "${kind}" "${src}" "${dst}" "$(size_bytes "${dst}")" >> "${TMP_MANIFEST}"
  done
done
mv -f "${TMP_MANIFEST}" "${MANIFEST}"
log "manifest=${MANIFEST}"
du -h "${DST_DIR}"/*.h5ad | sort -h
log "Stack donor individual source copy done"
