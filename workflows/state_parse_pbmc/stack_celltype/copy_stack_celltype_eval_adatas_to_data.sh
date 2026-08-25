#!/usr/bin/env bash
set -euo pipefail

SRC_DIR="${SRC_DIR:-/data_fast/xue_li4/stack_model/stack_parse_pbmc_celltype_fine_tuning/generation/eval}"
DST_DIR="${DST_DIR:-/data/zyfeng/State/results/stack/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/celltype13_train1_val4_test_zeroshot/seed_42/stack_generation/eval}"
LOG_DIR="${LOG_DIR:-/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/stack_celltype/logs}"

FILES=(
  "prediction_all_4celltypes_91cytokines.h5ad"
  "real_all_4celltypes_91cytokines.h5ad"
)

mkdir -p "$DST_DIR" "$LOG_DIR"

log() {
  printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

bytes_to_gib() {
  python - "$1" <<'PY'
import sys
print(f"{int(sys.argv[1]) / (1024**3):.2f}")
PY
}

log "source: $SRC_DIR"
log "dest:   $DST_DIR"

needed_bytes=0
for name in "${FILES[@]}"; do
  src="$SRC_DIR/$name"
  if [[ ! -f "$src" ]]; then
    log "ERROR: missing source file: $src"
    exit 1
  fi
  size=$(stat -c '%s' "$src")
  needed_bytes=$((needed_bytes + size))
  log "source_file $name size_gib=$(bytes_to_gib "$size")"
done

avail_kb=$(df -Pk "$DST_DIR" | awk 'NR==2 {print $4}')
avail_bytes=$((avail_kb * 1024))
log "required_gib=$(bytes_to_gib "$needed_bytes") available_gib=$(bytes_to_gib "$avail_bytes")"

if (( avail_bytes < needed_bytes )); then
  log "ERROR: destination free space is smaller than source files."
  exit 1
fi

for name in "${FILES[@]}"; do
  src="$SRC_DIR/$name"
  dst="$DST_DIR/$name"
  part="$DST_DIR/$name.part"
  src_size=$(stat -c '%s' "$src")

  if [[ -f "$dst" ]]; then
    dst_size=$(stat -c '%s' "$dst")
    if [[ "$dst_size" == "$src_size" ]]; then
      log "skip existing complete file: $dst"
      continue
    fi
    log "ERROR: destination exists but size differs: $dst src_size=$src_size dst_size=$dst_size"
    exit 1
  fi

  log "copy start: $name"
  if command -v rsync >/dev/null 2>&1; then
    rsync -ah --info=progress2 --partial --append-verify "$src" "$part"
  else
    cp -av "$src" "$part"
  fi

  part_size=$(stat -c '%s' "$part")
  if [[ "$part_size" != "$src_size" ]]; then
    log "ERROR: copied file size mismatch: $part src_size=$src_size copied_size=$part_size"
    exit 1
  fi

  mv "$part" "$dst"
  log "copy done: $dst size_gib=$(bytes_to_gib "$src_size")"
done

manifest="$DST_DIR/STACK_CELLTYPE_ADATA_TRANSFER_MANIFEST_$(date +%Y%m%d_%H%M%S).tsv"
{
  printf 'role\tpath\tsize_bytes\tsize_gib\tsource_path\n'
  for name in "${FILES[@]}"; do
    dst="$DST_DIR/$name"
    src="$SRC_DIR/$name"
    size=$(stat -c '%s' "$dst")
    role="real"
    [[ "$name" == prediction_* ]] && role="pred"
    printf '%s\t%s\t%s\t%s\t%s\n' "$role" "$dst" "$size" "$(bytes_to_gib "$size")" "$src"
  done
} > "$manifest"

log "manifest: $manifest"
log "done"
