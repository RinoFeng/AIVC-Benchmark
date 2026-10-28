#!/usr/bin/env bash
set -Eeuo pipefail
E=$(cd "$(dirname "$0")/.." && pwd)
R=$(dirname "$E")
PY="$R/envs/modern_combo/bin/python"
mkdir -p "$E/logs"
exec 9>"$E/pipeline.lock"
flock -n 9 || { echo 'Another pipeline holds the global lock'; exit 1; }
"$PY" -c 'import tabulate; print("tabulate",tabulate.__version__,flush=True)'
( flock -x 7; "$PY" -u "$R/pbmc_main_v1_20261019/scripts/finalize.py" ) 7>"$R/pbmc_main_v1_20261019/report.lock"
STAMP=$(date +%Y%m%d_%H%M%S)
echo "[$(date -Is)] Launch Norman GPU=${NORMAN_GPU:-1}, ComboSciPlex GPU=${COMBO_GPU:-2}"
bash "$E/scripts/run_dataset.sh" Norman "${NORMAN_GPU:-1}" > "$E/logs/Norman.pipeline.$STAMP.log" 2>&1 &
P1=$!
bash "$E/scripts/run_dataset.sh" ComboSciPlex "${COMBO_GPU:-2}" > "$E/logs/ComboSciPlex.pipeline.$STAMP.log" 2>&1 &
P2=$!
printf 'Norman PID=%s log=%s\nComboSciPlex PID=%s log=%s\n' "$P1" "$E/logs/Norman.pipeline.$STAMP.log" "$P2" "$E/logs/ComboSciPlex.pipeline.$STAMP.log"
S1=0; S2=0
wait "$P1" || S1=$?
wait "$P2" || S2=$?
printf '[%s] Norman EXIT=%s ComboSciPlex EXIT=%s\n' "$(date -Is)" "$S1" "$S2"
"$PY" "$E/scripts/status.py"
if [[ "$S1" == 0 && "$S2" == 0 ]]; then date -Is > "$E/PIPELINE_COMPLETE.txt"; else exit 1; fi
