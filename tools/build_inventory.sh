#!/usr/bin/env bash
set -Eeuo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="$ROOT/manifests/file_inventory.tsv"

printf 'repository_path\tsize_bytes\tsha256\n' > "$OUT"
find "$ROOT" -type f -not -path "$ROOT/.git/*" -not -path "$OUT" -print0 \
  | sort -z \
  | while IFS= read -r -d '' file; do
      rel=${file#"$ROOT/"}
      size=$(stat -c '%s' "$file")
      digest=$(sha256sum "$file" | awk '{print $1}')
      printf '%s\t%s\t%s\n' "$rel" "$size" "$digest"
    done >> "$OUT"

echo "Wrote $OUT"
