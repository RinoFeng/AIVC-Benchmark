#!/usr/bin/env bash
set -euo pipefail

BLAS_THREADS="${BLAS_THREADS:-16}"
export OMP_NUM_THREADS="$BLAS_THREADS"
export OPENBLAS_NUM_THREADS="$BLAS_THREADS"
export MKL_NUM_THREADS="$BLAS_THREADS"
export NUMEXPR_NUM_THREADS="$BLAS_THREADS"

SCRIPT_DIR="/data/zyfeng/State/Script/sle_external_validation"
PYTHON="${SCVI_PYTHON:-/data/zyfeng/conda_envs/scvi_env/bin/python}"
ROOT="${ROOT:-/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_gene_space_ablation_20260924}"
PARSE_FULL="${PARSE_FULL:-/data/zyfeng/State/Parse_PBMC/data/raw_se_protein_gene_space/train_data.h5ad}"
PARSE_BASE="${PARSE_BASE:-/data/zyfeng/State/results/sle_external_validation_20260831/parse_scanvi_response_retention_20260922/data/parse_response_retention_balanced.h5ad}"
SLE_H5AD="${SLE_H5AD:-/data_fast/jony/AIVC/clinical/PMID35389781_scRNA_SLE/4118e166-34f5-4c1f-9eed-c64b90a3dace.h5ad}"
STAGE="${STAGE:-all}"
GPU_ID="${GPU_ID:-0}"
SEED="${SEED:-42}"
SCVI_EPOCHS="${SCVI_EPOCHS:-100}"
SCANVI_EPOCHS="${SCANVI_EPOCHS:-30}"
QUERY_EPOCHS="${QUERY_EPOCHS:-15}"
FORCE_PREPARE="${FORCE_PREPARE:-0}"
FORCE_TRAIN="${FORCE_TRAIN:-0}"
FORCE_MAPPING="${FORCE_MAPPING:-0}"

mkdir -p "$ROOT/logs" "$ROOT/.mplconfig"
STAMP="$(date +%Y%m%d_%H%M%S)"
RUN_LOG="$ROOT/logs/${STAGE}.${STAMP}.log"
exec > >(tee -a "$RUN_LOG") 2>&1
trap 'rc=$?; echo "[$(date "+%F %T")] EXIT status=$rc stage=$STAGE log=$RUN_LOG"; exit $rc' EXIT

echo "[$(date '+%F %T')] START stage=$STAGE"
echo "root=$ROOT"
echo "parse_full=$PARSE_FULL"
echo "parse_base=$PARSE_BASE"
echo "sle_h5ad=$SLE_H5AD"

run_prepare() {
  local force=()
  [[ "$FORCE_PREPARE" == "1" ]] && force=(--force)
  "$PYTHON" -u "$SCRIPT_DIR/prepare_scanvi_gene_space_ablation.py" \
    --parse-full "$PARSE_FULL" --parse-base-sample "$PARSE_BASE" \
    --sle-h5ad "$SLE_H5AD" --outdir "$ROOT/data" \
    --balanced-n-genes 6000 --sle-cap-per-donor-state-celltype 500 \
    --min-detection-fraction 0.005 --seed "$SEED" "${force[@]}"
}

branches() {
  "$PYTHON" - "$ROOT/data/PREPARATION_COMPLETE.json" <<'PY'
import json, sys
payload=json.load(open(sys.argv[1]))
for name in payload["branches"]:
    print(name)
PY
}

batch_size_for() {
  case "$1" in
    observed_hvg*) echo 2048 ;;
    balanced*) echo 1024 ;;
    full_overlap*) echo 1024 ;;
    *) echo 512 ;;
  esac
}

run_train() {
  [[ -s "$ROOT/data/PREPARATION_COMPLETE.json" ]] || { echo "ERROR: preparation missing" >&2; exit 2; }
  while read -r branch; do
    local data="$ROOT/data/$branch/parse_response_retention.h5ad"
    local out="$ROOT/$branch/models"
    local batch
    batch="$(batch_size_for "$branch")"
    local force=()
    [[ "$FORCE_TRAIN" == "1" ]] && force=(--force)
    echo "[$(date '+%F %T')] TRAIN branch=$branch batch_size=$batch"
    CUDA_VISIBLE_DEVICES="$GPU_ID" MPLCONFIGDIR="$ROOT/.mplconfig" \
      "$PYTHON" -u "$SCRIPT_DIR/train_parse_scanvi_dimension_ablation.py" \
      --adata "$data" --outdir "$out" --dimensions 128 --seed "$SEED" \
      --scvi-epochs "$SCVI_EPOCHS" --scanvi-epochs "$SCANVI_EPOCHS" \
      --batch-size "$batch" --accelerator gpu --devices 1 "${force[@]}"
  done < <(branches)
}

run_evaluate() {
  while read -r branch; do
    echo "[$(date '+%F %T')] EVALUATE branch=$branch"
    MPLCONFIGDIR="$ROOT/.mplconfig" \
      "$PYTHON" -u "$SCRIPT_DIR/evaluate_parse_scanvi_response_retention.py" \
      --adata "$ROOT/data/$branch/parse_response_retention.h5ad" \
      --latent-root "$ROOT/$branch/models" --outdir "$ROOT/$branch/evaluation" \
      --control PBS --min-group-cells 16 --seed "$SEED"
  done < <(branches)
}

run_decide() {
  local joined
  joined="$(branches | paste -sd, -)"
  "$PYTHON" -u "$SCRIPT_DIR/decide_scanvi_gene_space_internal_gate.py" \
    --root "$ROOT" --branches "$joined" --minimum-baseline-fraction 0.90
}

passed_internal_branches() {
  "$PYTHON" - "$ROOT/parse_internal_gate.json" <<'PY'
import json, sys
for name in json.load(open(sys.argv[1]))["passed_branches"]:
    print(name)
PY
}

run_mapping() {
  [[ -s "$ROOT/parse_internal_gate.json" ]] || run_decide
  local found=0
  while read -r branch; do
    [[ -n "$branch" ]] || continue
    found=1
    local batch
    batch="$(batch_size_for "$branch")"
    local force=()
    [[ "$FORCE_MAPPING" == "1" ]] && force=(--force)
    echo "[$(date '+%F %T')] MAP branch=$branch C1-C3_fit C4_frozen batch_size=$batch"
    CUDA_VISIBLE_DEVICES="$GPU_ID" "$PYTHON" -u "$SCRIPT_DIR/map_scanvi_gene_space_frozen_c4.py" \
      --query-adata "$ROOT/data/$branch/sle_query.h5ad" \
      --reference-model "$ROOT/$branch/models/latent_128/scanvi_model" \
      --reference-latent "$ROOT/$branch/models/latent_128/latent_scanvi.npy" \
      --reference-metadata "$ROOT/$branch/models/latent_cell_metadata.tsv.gz" \
      --outdir "$ROOT/$branch/sle_mapping_shared_encoder" --epochs "$QUERY_EPOCHS" \
      --learning-rate 1e-4 \
      --batch-size "$batch" --seed "$SEED" --accelerator gpu --devices 1 "${force[@]}"
  done < <(passed_internal_branches)
  if [[ "$found" == "0" ]]; then
    echo "[$(date '+%F %T')] NO branches passed Parse internal gate; SLE mapping correctly skipped"
  fi
}

run_final_decision() {
  "$PYTHON" - "$ROOT" <<'PY'
import json, pathlib, sys
root=pathlib.Path(sys.argv[1])
internal=json.load(open(root/'parse_internal_gate.json'))
rows=[]
for branch in internal['passed_branches']:
    path=root/branch/'sle_mapping_shared_encoder'/'COMPLETE.json'
    if path.exists():
        payload=json.load(open(path)); rows.append((branch,payload['all_mapping_gates_pass'],payload['gate']))
passed=[name for name,ok,_ in rows if ok]
decision={
    'parse_internal_passed': internal['passed_branches'],
    'sle_c4_mapping_results': [{'branch':n,'pass':p,'gate':g} for n,p,g in rows],
    'state_retraining_eligible_branches': passed,
    'state_and_90_cytokine_status': 'eligible_for_implementation' if passed else 'stopped_by_pre_registered_gates',
}
(root/'FINAL_DECISION.json').write_text(json.dumps(decision,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(decision,ensure_ascii=False,indent=2))
PY
  MPLCONFIGDIR="$ROOT/.mplconfig" "$PYTHON" \
    "$SCRIPT_DIR/summarize_scanvi_gene_space_ablation.py" --root "$ROOT"
}

case "$STAGE" in
  prepare) run_prepare ;;
  train) run_train ;;
  evaluate) run_evaluate ;;
  decide) run_decide ;;
  map) run_mapping ;;
  final) run_final_decision ;;
  all) run_prepare; run_train; run_evaluate; run_decide; run_mapping; run_final_decision ;;
  *) echo "ERROR: STAGE must be prepare|train|evaluate|decide|map|final|all" >&2; exit 2 ;;
esac

echo "[$(date '+%F %T')] COMPLETE stage=$STAGE"
