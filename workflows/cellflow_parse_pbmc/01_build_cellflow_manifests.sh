#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804"
PY="${PY:-/home/ziyao_feng/miniforge3/envs/cellflow/bin/python}"
STATE_SPLIT_ROOT="/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/st_hvg"
OUT_ROOT="/data/zyfeng/State/splits/parse_pbmc_context_zeroshot_protein_hvg2000_20260804/cellflow_protein_hvg2000"

mkdir -p "${OUT_ROOT}/donor8_train1_val3_test_zeroshot/seed_42" "${OUT_ROOT}/celltype13_train1_val4_test_zeroshot/seed_42"

"${PY}" "${ROOT}/make_cellflow_compatible_manifest.py" \
  --input-manifest "${STATE_SPLIT_ROOT}/donor8_train1_val3_test_zeroshot/seed_42/parse_pbmc_protein_hvg2000_donor8_train1_val3_test_zeroshot_seed42_manifest.json" \
  --output-manifest "${OUT_ROOT}/donor8_train1_val3_test_zeroshot/seed_42/parse_pbmc_protein_hvg2000_donor8_train1_val3_test_zeroshot_seed42_cellflow_manifest.json"

"${PY}" "${ROOT}/make_cellflow_compatible_manifest.py" \
  --input-manifest "${STATE_SPLIT_ROOT}/celltype13_train1_val4_test_zeroshot/seed_42/parse_pbmc_protein_hvg2000_celltype13_train1_val4_test_zeroshot_seed42_manifest.json" \
  --output-manifest "${OUT_ROOT}/celltype13_train1_val4_test_zeroshot/seed_42/parse_pbmc_protein_hvg2000_celltype13_train1_val4_test_zeroshot_seed42_cellflow_manifest.json"
