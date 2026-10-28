#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/sle_three_branch_20261013
ROOT=/data/zyfeng/State/results/sle_external_validation_20260831/sle_three_branch_20261013
mkdir -p "$ROOT/logs"
exec 9>"$ROOT/state_parallel.lock"
flock -n 9 || { echo 'Parallel scheduler already running'; exit 1; }
LOG="$ROOT/logs/state_parallel.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1
export GPU_JOINT=${GPU_JOINT:-0} GPU_UNADAPTED=${GPU_UNADAPTED:-1} GPU_MAPPING=${GPU_MAPPING:-2} GPU_REFERENCE=${GPU_REFERENCE:-7}
[[ $(printf '%s\n' "$GPU_JOINT" "$GPU_UNADAPTED" "$GPU_MAPPING" "$GPU_REFERENCE" | sort -u | wc -l) -eq 4 ]] || { echo 'Require distinct GPUs'; exit 2; }
[[ -f "$ROOT/experiment_contract.json" ]] || { echo 'Run initialize.py first'; exit 2; }
echo "$(date -Is) reference=$GPU_REFERENCE joint=$GPU_JOINT unadapted=$GPU_UNADAPTED mapping=$GPU_MAPPING" | tee -a "$ROOT/PARALLEL_STATUS.log"
if [[ ${DRY_RUN:-0} == 1 ]]; then echo 'DRY RUN: no tasks started'; exit 0; fi
pids=()
# Children close the scheduler FD; branch-specific locks prevent duplicate workers.
if [[ ! -f "$ROOT/comparison/COMPLETE.json" ]]; then
 if flock -n "$ROOT/pipeline.lock" -c true; then
  if [[ -f "$ROOT/parallel_reference.failed" ]]; then mv "$ROOT/parallel_reference.failed" "$ROOT/parallel_reference.failed.$(date +%s)"; fi
  (exec 9>&-; GPU_ID="$GPU_REFERENCE" STAGE=reference_qc bash run.sh || { rc=$?; printf '%s exit=%s\n' "$(date -Is)" "$rc" > "$ROOT/parallel_reference.failed"; exit "$rc"; }) &
  pids+=("$!")
 else
  echo 'Existing reference pipeline lock held; do not duplicate it'
 fi
fi
for b in joint unadapted mapping; do
 case "$b" in joint) gpu=$GPU_JOINT ;; unadapted) gpu=$GPU_UNADAPTED ;; mapping) gpu=$GPU_MAPPING ;; esac
 (exec 9>&-; BRANCH="$b" GPU_ID="$gpu" bash run_state_branch.sh) &
 pids+=("$!")
 echo "$(date -Is) worker=$b gpu=$gpu pid=$!" | tee -a "$ROOT/PARALLEL_STATUS.log"
done
failed=0
for pid in "${pids[@]}"; do if wait "$pid"; then :; else failed=1; fi; done
if [[ "$failed" -ne 0 ]]; then echo "$(date -Is) SOME_JOBS_FAILED: completed branches retained" | tee -a "$ROOT/PARALLEL_STATUS.log"; exit 1; fi
/data/zyfeng/conda_envs/scvi_env/bin/python -u rank_flare.py
echo "$(date -Is) ALL_BRANCHES_AND_RANKINGS_COMPLETE" | tee -a "$ROOT/PARALLEL_STATUS.log"
