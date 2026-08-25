#!/usr/bin/env bash
set -euo pipefail
ROOT="/data/zyfeng/State/Script/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804/baselines_st_hvg"
bash "${ROOT}/run_one_baseline_cell_eval.sh" donor
bash "${ROOT}/run_one_baseline_cell_eval.sh" celltype
