#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="$(cd "$(dirname "$0")" && pwd)"
COMPLETED_RUNNER="${COMPLETED_RUNNER:-/data/zyfeng/State/Script/env_files/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus/run_from_manifest_sequential.sh}"
MANIFEST="${MANIFEST:-${BASE_DIR}/parse_pbmc_pending_all_metrics_pairs.tsv}"
TASK_FILTER="${TASK_FILTER:-all}"
MODEL_FILTER="${MODEL_FILTER:-all}"
FORCE="${FORCE:-0}"

mkdir -p "${BASE_DIR}/logs"
log="${BASE_DIR}/logs/pending_all_metrics.$(date +%Y%m%d_%H%M%S).log"

echo "[$(date '+%F %T')] manifest=${MANIFEST} task_filter=${TASK_FILTER} model_filter=${MODEL_FILTER}" | tee -a "${log}"
echo "[$(date '+%F %T')] runner=${COMPLETED_RUNNER}" | tee -a "${log}"

MANIFEST="${MANIFEST}" \
TASK_FILTER="${TASK_FILTER}" \
MODEL_FILTER="${MODEL_FILTER}" \
FORCE="${FORCE}" \
RUN_DELTA="${RUN_DELTA:-1}" \
RUN_DISTRIBUTION="${RUN_DISTRIBUTION:-1}" \
RUN_DE_RECOVERY="${RUN_DE_RECOVERY:-1}" \
PRELOAD_X_IN_MEMORY="${PRELOAD_X_IN_MEMORY:-0}" \
MAX_CELLS_PER_GROUP_DELTA="${MAX_CELLS_PER_GROUP_DELTA:-5000}" \
MAX_CELLS_PER_GROUP_DIST="${MAX_CELLS_PER_GROUP_DIST:-500}" \
MMD_SUBSAMPLE="${MMD_SUBSAMPLE:-500}" \
N_SLICED_PROJECTIONS="${N_SLICED_PROJECTIONS:-64}" \
MIN_CELLS_PER_GROUP="${MIN_CELLS_PER_GROUP:-20}" \
MERGE_DE_CONTEXT_REGEX="${MERGE_DE_CONTEXT_REGEX:-}" \
bash "${COMPLETED_RUNNER}" 2>&1 | tee -a "${log}"
