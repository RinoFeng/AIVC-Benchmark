#!/usr/bin/env bash
set -euo pipefail

# Convenience entrypoint:
#   1) split the archived State ST+SE donor prediction/real AnnData files by donor
#   2) run per-donor cell-eval in parallel
#
# Override examples:
#   PROFILE=minimal THREADS=16 PARALLEL_JOBS=2 bash run_split_then_cell_eval_donor_st_se.sh
#   PROFILE=full THREADS=8 PARALLEL_JOBS=1 bash run_split_then_cell_eval_donor_st_se.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG_DIR="${LOG_DIR:-${SCRIPT_DIR}/logs}"
mkdir -p "${LOG_DIR}"

TS="$(date +%Y%m%d_%H%M%S)"
SPLIT_LOG="${LOG_DIR}/split_donor_adatas_for_cell_eval.${TS}.log"
EVAL_LOG="${LOG_DIR}/cell_eval_split_donors_parallel.${TS}.log"

echo "[$(date '+%F %T')] step 1/2: split donor adatas"
echo "[split_log] ${SPLIT_LOG}"
bash "${SCRIPT_DIR}/split_donor_adatas_for_cell_eval.sh" > "${SPLIT_LOG}" 2>&1

echo "[$(date '+%F %T')] step 2/2: per-donor cell-eval"
echo "[eval_log] ${EVAL_LOG}"
bash "${SCRIPT_DIR}/cell_eval_split_donors_parallel.sh" > "${EVAL_LOG}" 2>&1

echo "[$(date '+%F %T')] done"
echo "[split_log] ${SPLIT_LOG}"
echo "[eval_log] ${EVAL_LOG}"
