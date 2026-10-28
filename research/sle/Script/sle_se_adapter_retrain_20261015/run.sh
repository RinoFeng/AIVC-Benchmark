#!/usr/bin/env bash
set -euo pipefail
cd /data/zyfeng/State/Script/sle_se_adapter_retrain_20261015
R=/data/zyfeng/State/results/sle_external_validation_20260831/se_adapter_retrain_20261015
mkdir -p "$R/logs"
exec 9>"$R/run.lock";flock -n 9 || { echo 'Already running'; exit 2; }
exec > >(tee -a "$R/logs/pipeline.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 'rc=$?; echo "$(date -Is) EXIT=$rc" >> "$R/STATUS.log"' EXIT
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1
P=/home/ziyao_feng/miniforge3/envs/state_env/bin/python
GPU_ADAPTER=${GPU_ADAPTER:-5};GPU_CONTROL=${GPU_CONTROL:-6};GPU_ENCODING=${GPU_ENCODING:-7}
[[ $(printf '%s\n' "$GPU_ADAPTER" "$GPU_CONTROL" "$GPU_ENCODING" | sort -u | wc -l) -eq 3 ]] || exit 2
FREE=$(df -PB1 "$R" | awk 'NR==2{print $4}');((FREE>80*1024**3)) || { echo 'Disk floor 80GiB'; exit 2; }
"$P" -u prepare.py
[[ -f "$R/checks/ENGINEERING_PASS.json" ]] || CUDA_VISIBLE_DEVICES="$GPU_ADAPTER" "$P" -u engineering_check.py
if [[ -f "$R/flare.failed" ]]; then mv "$R/flare.failed" "$R/flare.failed.$(date +%s)"; fi
(exec 9>&-; CUDA_VISIBLE_DEVICES="$GPU_ENCODING" "$P" -u encode_flare.py > "$R/logs/flare.$(date +%Y%m%d_%H%M%S).log" 2>&1 || { touch "$R/flare.failed"; exit 1; }) & pf=$!
(exec 9>&-; BRANCH=diagonal GPU_ID="$GPU_ADAPTER" bash run_branch.sh) & pa=$!
(exec 9>&-; BRANCH=unadapted GPU_ID="$GPU_CONTROL" bash run_branch.sh) & pc=$!
failed=0
for pid in "$pf" "$pa" "$pc"; do wait "$pid" || failed=1; done
(( failed==0 )) || exit 1
"$P" -u report_results.py
echo "$(date -Is) ALL_BRANCHES_COMPLETE" | tee -a "$R/STATUS.log"
