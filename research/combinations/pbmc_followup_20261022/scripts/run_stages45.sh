#!/usr/bin/env bash
set -Eeuo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$ROOT"
mkdir -p logs
RUN_ID=${RUN_ID:-$(date +%Y%m%d_%H%M%S)}
export RUN_ID
exec 9>"$ROOT/pipeline.lock"
flock -n 9 || { echo 'Another follow-up pipeline holds the lock'; exit 1; }
exec > >(tee -a "$ROOT/logs/pipeline.$RUN_ID.log") 2>&1
trap 'rc=$?; echo "[$(date -Is)] FAILED line=$LINENO rc=$rc; inspect per-job logs"; exit "$rc"' ERR
MODERN=/data/zyfeng/CellFlow/combination_resources_20261012/envs/modern_combo/bin/python
CF=/home/ziyao_feng/miniforge3/envs/cellflow/bin/python
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
export XLA_PYTHON_CLIENT_PREALLOCATE=false MPLCONFIGDIR=/tmp/aivc-followup-mpl
export PYTHONPATH=/data/zyfeng/CellFlow/git_clone/cellflow/src
test -f STEPS123_COMPLETE.json
test -f audit/CONTRACT_AUDIT_PASS.json
for study in early donor_H1; do
  for model in CODEX CellFlow; do
    test -f "engineering/$study/$model/seed_42/singles/SMOKE_PASS.json"
  done
done
"$MODERN" scripts/audit_followup.py
run_job() {
  local study=$1 model=$2 seed=$3 fold=$4
  local log="$ROOT/logs/${study}.${model}.seed${seed}.${fold}.${RUN_ID}.log"
  local script python
  if [[ $model == CellFlow ]]; then script=train_cellflow.py; python=$CF; else script=train_codex.py; python=$MODERN; fi
  echo "[$(date -Is)] START GPU=$CUDA_VISIBLE_DEVICES $study $model seed=$seed $fold log=$log"
  "$python" -u "scripts/$script" --study "$study" --fold "$fold" --seed "$seed" >> "$log" 2>&1
  "$MODERN" -u scripts/evaluate_followup.py --study "$study" --fold "$fold" --seed "$seed" --model "$model" >> "$log" 2>&1
  echo "[$(date -Is)] COMPLETE $study $model seed=$seed $fold"
}
run_queue() {
  local study=$1 seed=$2 gpu=$3
  export CUDA_VISIBLE_DEVICES=$gpu
  for fold in singles IFNb+IL-6 IFNb+TNFa IFNb+IFNg; do
    run_job "$study" CellFlow "$seed" "$fold"
    [[ $study == known_type_day ]] || run_job "$study" CODEX "$seed" "$fold"
  done
}
wait_queues() {
  local fail=0 pid
  for pid in "$@"; do wait "$pid" || fail=1; done
  [[ $fail == 0 ]]
}
preflight() {
  local gpu mem
  nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader
  for gpu in 0 1 2; do
    mem=$(nvidia-smi -i "$gpu" --query-gpu=memory.used --format=csv,noheader,nounits)
    [[ $mem -lt 2048 ]] || { echo "GPU $gpu is occupied; not launching"; return 1; }
  done
}
echo "[$(date -Is)] Begin: early checkpoints + multiseed, then leave-one-donor-out"
if [[ ! -f STAGE4_COMPLETE.json ]]; then
  preflight
  run_queue early 42 0 & p0=$!
  run_queue early 123 1 & p1=$!
  run_queue early 2026 2 & p2=$!
  wait_queues "$p0" "$p1" "$p2"
  "$MODERN" scripts/check_stage.py --stage 4
  "$MODERN" scripts/report_followup.py
fi
if [[ ! -f STAGE5_COMPLETE.json ]]; then
  preflight
  (run_queue donor_H1 42 0; run_queue known_type_day 42 0) & p0=$!
  run_queue donor_H2 42 1 & p1=$!
  run_queue donor_H3 42 2 & p2=$!
  wait_queues "$p0" "$p1" "$p2"
  "$MODERN" scripts/check_stage.py --stage 5
  "$MODERN" scripts/report_followup.py
fi
echo "[$(date -Is)] ALL COMPLETE"
