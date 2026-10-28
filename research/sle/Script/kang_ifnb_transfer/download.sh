#!/usr/bin/env bash
set -euo pipefail
ROOT=/data/zyfeng/State/results/kang_ifnb_transfer_20261008
mkdir -p "$ROOT/raw" "$ROOT/logs"
exec > >(tee -a "$ROOT/logs/download.log") 2>&1
cd "$ROOT/raw"
for f in GSE96583_RAW.tar GSE96583_batch2.genes.tsv.gz GSE96583_batch2.total.tsne.df.tsv.gz; do
  if [[ ! -s "$f" ]]; then
    curl -L --fail --retry 3 --connect-timeout 30 --max-time 600 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/$f" -o "$f.partial"
    mv "$f.partial" "$f"
  fi
done
curl -L --fail --max-time 60 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583&targ=self&form=text&view=full' -o GSE96583.soft.txt
tar -tf GSE96583_RAW.tar > archive_members.txt
sha256sum GSE96583* > SHA256SUMS.txt
date -Is
cat archive_members.txt
