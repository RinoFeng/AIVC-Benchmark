#!/usr/bin/env bash
set -euo pipefail

ROOT="/data/zyfeng/CellFlow/Script/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804"
cd "${ROOT}"

bash run_one.sh donor.env 0
bash run_one.sh celltype.env 2
