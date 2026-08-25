#!/usr/bin/env bash
set -Eeuo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
STATE_SCRIPT=/data/zyfeng/State/Script
CELLFLOW_SCRIPT=/data/zyfeng/CellFlow/Script
SUMMARY=/data/zyfeng/State/results/summary

mkdir -p \
  "$ROOT/code/state" \
  "$ROOT/code/cellflow" \
  "$ROOT/workflows/state_parse_pbmc" \
  "$ROOT/workflows/extra_metrics" \
  "$ROOT/workflows/cellflow_parse_pbmc" \
  "$ROOT/artifacts/metrics_framework" \
  "$ROOT/artifacts/status"

sync_top_level_code() {
  local src=$1
  local dst=$2
  rsync -a --prune-empty-dirs --max-size=5m \
    --include='*.py' --include='*.sh' --include='*.md' --include='*.txt' \
    --exclude='*/' --exclude='*' \
    "$src/" "$dst/"
}

sync_workflow() {
  local src=$1
  local dst=$2
  rsync -a --prune-empty-dirs --max-size=5m \
    --exclude='logs/***' --exclude='log/***' --exclude='*.log' \
    --exclude='*.nohup.log' --exclude='*.env' --exclude='*.pyc' \
    --exclude='__pycache__/***' --exclude='de_inputs/***' \
    --include='*/' --include='*.py' --include='*.sh' --include='*.md' \
    --include='*.tsv' --include='*.csv' --include='*.json' \
    --include='*.yaml' --include='*.yml' --include='*.toml' \
    --exclude='*' \
    "$src/" "$dst/"
}

sync_artifact_tree() {
  local src=$1
  local dst=$2
  mkdir -p "$dst"
  rsync -a --prune-empty-dirs --max-size=50m \
    --exclude='metric_long*.csv' --exclude='merged_*_de.csv' \
    --exclude='de_inputs/***' --exclude='*.h5ad' --exclude='*.joblib' \
    --exclude='*.pkl' --exclude='*.npy' --exclude='*.npz' \
    --exclude='Henlius PPT模板_英_2026_V1.0.pptx' \
    --exclude='*.log' --exclude='*.nohup.log' --exclude='__pycache__/***' \
    "$src/" "$dst/"
}

sync_top_level_code "$STATE_SCRIPT" "$ROOT/code/state"
sync_top_level_code "$CELLFLOW_SCRIPT" "$ROOT/code/cellflow"
cp -f "$STATE_SCRIPT/pipeline_env_template.env" "$ROOT/code/state/pipeline_env_template.env.example"

sync_workflow \
  "$STATE_SCRIPT/env_files/Parse_PBMC_context_zeroshot_protein_hvg2000_20260804" \
  "$ROOT/workflows/state_parse_pbmc"
sync_workflow \
  "$STATE_SCRIPT/env_files/extra_metrics_framework_20260812" \
  "$ROOT/workflows/extra_metrics"
sync_workflow \
  "$CELLFLOW_SCRIPT/env_files/Parse_PBMC_cellflow_context_zeroshot_protein_hvg2000_20260804" \
  "$ROOT/workflows/cellflow_parse_pbmc"

cp -f \
  "$SUMMARY/extra_metrics_framework_20260812/extra_metrics_framework_and_scripts_zh.md" \
  "$SUMMARY/extra_metrics_framework_20260812/parse_pbmc_metric_layers_simple_report_zh.md" \
  "$ROOT/artifacts/metrics_framework/"
mkdir -p "$ROOT/artifacts/metrics_framework/frozen_pca_parse_pbmc_templates"
rsync -a --max-size=5m \
  --exclude='*.joblib' \
  "$SUMMARY/extra_metrics_framework_20260812/frozen_pca_parse_pbmc_templates/" \
  "$ROOT/artifacts/metrics_framework/frozen_pca_parse_pbmc_templates/"
if [[ -d "$SUMMARY/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus" ]]; then
  find "$SUMMARY/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus" \
    -maxdepth 1 -type f \( -name '*.md' -o -name '*sanity*.csv' \) \
    -exec cp -f {} "$ROOT/artifacts/metrics_framework/" \;
fi

sync_artifact_tree \
  "$SUMMARY/parse_pbmc_protocol_20260730" \
  "$ROOT/artifacts/parse_pbmc_protocol_20260730"
sync_artifact_tree \
  "$SUMMARY/parse_pbmc_donor_full_cell_eval_comparison_20260814" \
  "$ROOT/artifacts/parse_pbmc_donor_full_cell_eval_comparison_20260814"
sync_artifact_tree \
  "$SUMMARY/parse_pbmc_nonstack_metrics_comparison_20260818" \
  "$ROOT/artifacts/parse_pbmc_nonstack_metrics_comparison_20260818"
sync_artifact_tree \
  "$SUMMARY/parse_pbmc_all_completed_metrics_report_20260819" \
  "$ROOT/artifacts/parse_pbmc_all_completed_metrics_report_20260819"
sync_artifact_tree \
  "$SUMMARY/internship_final_presentation_20260821" \
  "$ROOT/artifacts/internship_final_presentation_20260821"

find "$SUMMARY" -maxdepth 1 -type f \
  \( -name 'parse_pbmc_eval_completion_status_*.md' \
     -o -name 'Parse_PBMC_Virtual_Cell_Evaluation_Metrics_Report_20260813.pdf' \) \
  -size -50M -exec cp -f {} "$ROOT/artifacts/status/" \;

echo "Selected artifacts synchronized to $ROOT"
