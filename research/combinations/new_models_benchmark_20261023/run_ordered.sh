#!/usr/bin/env bash
set -Eeuo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
R=$(dirname "$ROOT")
D="$R/acquisition_20261022/deployment_20261023"
mkdir -p "$ROOT/logs"
exec 9>"$ROOT/ordered.lock"
flock -n 9 || { echo 'Another ordered runner holds the lock'; exit 1; }
read -r -a devices <<< "${GPUS:-${GPU:-0}}"
[[ ${#devices[@]} -gt 0 ]]
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
PN="$D/envs/perturbnet_gpu310/bin/python"
SB="$D/envs/scbalflow/bin/python"
EV="$R/envs/modern_combo/bin/python"
stage=preflight
trap 'rc=$?; printf "%s EXIT=%s stage=%s\n" "$(date -Is)" "$rc" "$stage" | tee "$ROOT/logs/last_exit.txt"' EXIT
cd "$ROOT"
test -f engineering/PerturbNet/singles/SMOKE_COMPLETE.json
test -f engineering_bf16/scBalFlow/singles/SMOKE_COMPLETE.json
test -f audit/drug_features/COMPLETE.json
test -f audit/FROZEN_INPUTS_VERIFIED.json
stamp=$(date +%Y%m%d_%H%M%S)
run_stage() {
  local model=$1 dataset=$2 python=$3 trainer=$4 shared=$5
  shift 5
  local folds=("$@") pids=() rc=0 worker
  for ((worker=0;worker<${#devices[@]};worker++)); do
    (
      export CUDA_VISIBLE_DEVICES=${devices[$worker]}
      for ((i=worker;i<${#folds[@]};i+=${#devices[@]})); do
        fold=${folds[$i]}
        echo "$(date -Is) START $model/$dataset/$fold GPU=$CUDA_VISIBLE_DEVICES"
        "$python" -u "scripts/$trainer" --fold "$fold" 2>&1 | tee "logs/$model.$fold.$stamp.log"
        "$EV" -u scripts/evaluate.py --dataset "$dataset" --fold "$fold" --run "runs/$model/$fold" \
          --shared "$shared" 2>&1 | tee "logs/$model.$fold.eval.$stamp.log"
      done
    ) &
    pids+=("$!")
  done
  for pid in "${pids[@]}"; do
    wait "$pid" || rc=1
  done
  [[ $rc == 0 ]]
}
stage=PerturbNet_Norman
run_stage PerturbNet Norman "$PN" train_perturbnet.py "$R/execution_20261020/Norman/shared" \
  singles pair_fold_1 pair_fold_2 pair_fold_3 pair_fold_4 pair_fold_5
stage=Norman_summary
"$EV" -u scripts/summarize.py --dataset Norman
echo "$(date -Is) ALL_NORMAN_COMPLETE"
stage=scBalFlow_ComboSciPlex
run_stage scBalFlow ComboSciPlex "$SB" train_scbalflow.py "$R/benchmark_v2_20261021/ComboSciPlex/shared" \
  singles loco_1 loco_2 loco_3 loco_4 loco_5 loco_6 loco_7
stage=ComboSciPlex_summary
"$EV" -u scripts/summarize.py --dataset ComboSciPlex
echo "$(date -Is) ALL_COMBOSCIPLEX_COMPLETE"
stage=MAP_OFFICIAL_COMPONENTS_PENDING
echo 'MAP is NOT trained: missing official combination modules/resources. See audit/MAP/status.json.'
exit 42
