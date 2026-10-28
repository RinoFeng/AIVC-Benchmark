#!/usr/bin/env bash
set -Eeuo pipefail
E=$(cd "$(dirname "$0")/.." && pwd)
R=$(dirname "$E")
PY="$R/envs/modern_combo/bin/python"
GPU=${GPU:-2}
export CUDA_VISIBLE_DEVICES=$GPU OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMBA_NUM_THREADS=4 PYTHONUNBUFFERED=1
export WANDB_MODE=disabled XLA_PYTHON_CLIENT_PREALLOCATE=false
mkdir -p "$E/logs"
exec 9>"$E/pipeline.lock"
flock -n 9 || { echo 'An execution pipeline already holds this lock'; exit 1; }
exec > >(tee -a "$E/logs/pipeline.$(date +%Y%m%d_%H%M%S).log") 2>&1
trap 'rc=$?; echo "[$(date -Is)] EXIT=$rc stage=${STAGE:-startup}"; if [[ $rc -ne 0 ]]; then printf "%s\t%s\t%s\n" "$(date -Is)" "${STAGE:-startup}" "$rc" >> "$E/logs/failures.tsv"; fi' EXIT
space() { "$PY" -c "import shutil; f=shutil.disk_usage('$E').free/2**30; print('Free disk GiB:',round(f,2),flush=True); assert f>=8,'Below 8GiB safety floor; no source files deleted'"; }
STAGE=gpu_preflight
"$PY" -c 'import tabulate; print("Report dependency tabulate:", tabulate.__version__, flush=True)'
"$PY" -c 'import torch; assert torch.cuda.is_available(), "GPU unavailable; refuse CPU fallback"; print(torch.cuda.get_device_name(0),flush=True)'
STAGE=PBMC_preflight
"$PY" -u "$R/pbmc_main_v1_20261019/scripts/preflight.py"
for MODEL in CODEX CellFlow; do
 STAGE="PBMC_$MODEL";space
 bash "$R/pbmc_main_v1_20261019/scripts/run_model.sh" "$MODEL" "$GPU"
done
for DATASET in Norman ComboSciPlex; do
 STAGE="${DATASET}_prepare";space
 "$PY" -u "$E/scripts/prepare.py" --dataset "$DATASET"
 "$PY" -u "$E/scripts/preflight_new.py" "$DATASET"
 if [[ "$DATASET" == Norman ]]; then MODEL=SAMS_VAE; else MODEL=CODEX; fi
 STAGE="${DATASET}_${MODEL}_engineering"
 "$PY" -u "$E/scripts/train.py" --dataset "$DATASET" --model "$MODEL" --fold singles --smoke
 "$PY" -u "$E/scripts/evaluate.py" --dataset "$DATASET" --run "$E/$DATASET/engineering/$MODEL/singles"
 mapfile -t FOLDS < <("$PY" -c "import json; print('\n'.join(json.load(open('$E/$DATASET/shared/READY.json'))['folds']))")
 for FOLD in "${FOLDS[@]}"; do
  STAGE="${DATASET}_${MODEL}_${FOLD}";space
  RUN="$E/$DATASET/runs/$MODEL/$FOLD"
  if [[ ! -f "$RUN/PREDICT_COMPLETE.json" ]]; then
   "$PY" -u "$E/scripts/train.py" --dataset "$DATASET" --model "$MODEL" --fold "$FOLD" 2>&1 | tee "$E/logs/${DATASET}.${MODEL}.${FOLD}.$(date +%Y%m%d_%H%M%S).log"
  fi
  if [[ ! -f "$RUN/EVAL_COMPLETE.json" ]]; then "$PY" -u "$E/scripts/evaluate.py" --dataset "$DATASET" --run "$RUN"; fi
 done
 "$PY" -u "$E/scripts/summarize.py" "$DATASET"
done
STAGE=complete
echo "[$(date -Is)] ALL STAGES COMPLETE"
printf '%s\n' "$(date -Is)" > "$E/PIPELINE_COMPLETE.txt"
