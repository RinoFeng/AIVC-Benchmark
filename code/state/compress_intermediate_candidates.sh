#!/usr/bin/env bash
set -euo pipefail

# Non-destructive compressor for large intermediate files under /data/zyfeng.
# Default is DRY_RUN=1. Set DRY_RUN=0 to actually create .zst files next to originals.

GROUP="${GROUP:-all}"
DRY_RUN="${DRY_RUN:-1}"
ZSTD_LEVEL="${ZSTD_LEVEL:-10}"
ZSTD_THREADS="${ZSTD_THREADS:-0}"
MIN_SIZE="${MIN_SIZE:-100M}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/logs}"
mkdir -p "${LOG_DIR}"
LOG_PATH="${LOG_PATH:-${LOG_DIR}/compress_intermediates.$(date +%Y%m%d_%H%M%S).log}"

log() {
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${LOG_PATH}"
}

need_cmd() {
  command -v "$1" >/dev/null 2>&1 || { echo "Missing command: $1" >&2; exit 1; }
}

emit_files() {
  case "${GROUP}" in
    cellflow_tmp)
      find /data/zyfeng/CellFlow/tmp/state_matched/parse_pbmc -type f -size +"${MIN_SIZE}" \( -name '*.h5ad' -o -name '*.pkl' \) 2>/dev/null
      ;;
    cellflow_models)
      find /data/zyfeng/State/results/cellflow/parse_pbmc -type f -size +"${MIN_SIZE}" -name 'trained_CellFlow.pkl' 2>/dev/null
      ;;
    cellflow_eval_h5ad)
      find /data/zyfeng/State/results/cellflow/parse_pbmc -type f -size +"${MIN_SIZE}" \( -name 'adata_pred_cell_eval.h5ad' -o -name 'adata_pred.h5ad' -o -name 'adata_real.h5ad' \) 2>/dev/null
      ;;
    baseline_h5ad)
      find /data/zyfeng/State/results/baselines/parse_pbmc -type f -size +"${MIN_SIZE}" \( -name 'adata_pred.h5ad' -o -name 'adata_real.h5ad' \) 2>/dev/null
      ;;
    state_eval_h5ad)
      find /data/zyfeng/State/results/state -type f -size +"${MIN_SIZE}" \( -name 'adata_pred.h5ad' -o -name 'adata_real.h5ad' \) 2>/dev/null
      ;;
    all)
      GROUP=cellflow_tmp emit_files
      GROUP=cellflow_models emit_files
      GROUP=cellflow_eval_h5ad emit_files
      GROUP=baseline_h5ad emit_files
      ;;
    *)
      echo "Unsupported GROUP=${GROUP}" >&2
      echo "Allowed: all, cellflow_tmp, cellflow_models, cellflow_eval_h5ad, baseline_h5ad, state_eval_h5ad" >&2
      exit 1
      ;;
  esac
}

compress_one() {
  local src="$1"
  local dst="${src}.zst"

  if [[ -f "${dst}" ]]; then
    log "SKIP existing compressed file: ${dst}"
    return 0
  fi

  local size
  size=$(du -h "${src}" | awk '{print $1}')
  if [[ "${DRY_RUN}" == "1" ]]; then
    log "DRY_RUN would compress (${size}): ${src} -> ${dst}"
    return 0
  fi

  log "Compressing (${size}): ${src} -> ${dst}"
  zstd -T"${ZSTD_THREADS}" -"${ZSTD_LEVEL}" --long=31 -k "${src}" -o "${dst}" | tee -a "${LOG_PATH}"

  if [[ ! -s "${dst}" ]]; then
    log "ERROR compressed file missing/empty: ${dst}"
    return 1
  fi

  log "Testing compressed file: ${dst}"
  zstd -t "${dst}" | tee -a "${LOG_PATH}"

  local csize
  csize=$(du -h "${dst}" | awk '{print $1}')
  log "DONE original=${size} compressed=${csize} path=${dst}"
}

main() {
  need_cmd zstd
  need_cmd find
  need_cmd du

  log "GROUP=${GROUP} DRY_RUN=${DRY_RUN} ZSTD_LEVEL=${ZSTD_LEVEL} ZSTD_THREADS=${ZSTD_THREADS} MIN_SIZE=${MIN_SIZE}"
  log "LOG_PATH=${LOG_PATH}"
  log "Important: DRY_RUN=0 keeps originals and creates .zst files, so disk usage increases until originals are manually removed."

  mapfile -t files < <(emit_files | sort -u)
  log "Candidate file count: ${#files[@]}"

  local total_bytes=0
  for f in "${files[@]}"; do
    [[ -f "${f}" ]] || continue
    total_bytes=$((total_bytes + $(stat -c '%s' "${f}")))
  done
  log "Candidate total bytes: ${total_bytes}"

  for f in "${files[@]}"; do
    [[ -f "${f}" ]] || continue
    compress_one "${f}"
  done

  log "Finished."
}

main "$@"
