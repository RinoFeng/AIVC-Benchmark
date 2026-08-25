#!/usr/bin/env bash
set -euo pipefail

export TMPDIR="/data/zyfeng/State/tmp"
mkdir -p "$TMPDIR"

INPUT_H5AD="/data_fast/zyfeng/Parse_PBMC/processed_data/train_data.h5ad"
OUTPUT_DIR="/data/zyfeng/State/Parse_PBMC/data/processed_data"
OUTPUT_H5AD="${OUTPUT_DIR}/train_data.h5ad"
LOG_DIR="/data/zyfeng/State/Script/logs"
mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

/home/ziyao_feng/miniforge3/envs/state_env/bin/python \
  /data/zyfeng/State/Script/extract_hvg_only_h5ad.py \
  --input "$INPUT_H5AD" \
  --output "$OUTPUT_H5AD" \
  --hvg-key highly_variable \
  --hvg-obsm-key X_hvg \
  --obs-columns all \
  --chunk-rows 8192 \
  --overwrite
