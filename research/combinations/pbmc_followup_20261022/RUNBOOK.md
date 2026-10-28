# PBMC follow-up execution record

Created: 2026-10-22 (Asia/Shanghai).

## Scope

The v2 benchmark remains unchanged. This directory contains new diagnostics and
new training runs only. SLE and unrelated GPU jobs are not part of this workflow.

## Executed

1. `scripts/analyze_existing.py`: reused frozen v2 predictions; computed AB-A
   increments and AB-A-B+C interactions, including CODEX conditional means and
   Gaussian draws separately. Log: `logs/steps12.log`.
2. `scripts/predict_labels.py --model CODEX` and `--model CellFlow`: predicted
   seven labels on the same source rows; checked A+B/B+A order invariance.
   Logs: `logs/step3_CODEX.log`, `logs/step3_CellFlow.log`.
3. `scripts/analyze_labels.py`: common-input label diagnostics and plots.
   Log: `logs/analyze_labels.log`.
4. `scripts/prepare_followup.py --study ...`: froze early, known_type_day,
   donor_H1, donor_H2, donor_H3 datasets. Logs: `logs/prepare_*.log`.
5. Both trainers: engineering smoke checks on early and donor_H1. CODEX used
   two training batches; CellFlow used four sampler iterations, followed by
   validation and query prediction. These are NOT scientific results.
6. `scripts/audit_followup.py`: verified input hashes, no heldout-donor feature
   fitting/training/validation, supported query representations and baseline
   coverage. Latest log: `logs/contract_audit_baselines.log`.
7. `scripts/run_stages45.sh`: launched at 11:29 on GPU 0/1/2. Persistent execution
   session 70821. Master log: `logs/pipeline.20261022_112944.log`.

## Issues resolved before the affected formal stage

- The first CellFlow smoke query combined the first three rows from different
  contexts. Corrected to select rows from one context. The failed engineering
  directory is preserved as `singles_check_before_context_fix`; fixed checks
  passed. This did not alter historical or formal predictions.
- A baseline-support audit found H3 day7 Monocyte / IFNb+TNFa lacks complete
  matched training-donor single-factor arms in leave-H3-out runs. No target
  donor single-factor data are substituted. Model predictions remain, baseline
  scores are NaN, and these rows are excluded from the paired main analysis.
- Missing real single-factor arms are retained as explicit missing-arm records,
  not silently interpreted as zero interaction.

## Planned automatic sequence

- Stage4: 3 seeds x 4 folds x 2 models = 24 runs. Each GPU handles one seed;
  CellFlow then CODEX within each fold. CellFlow validates 10k,20k,30k,50k,75k,100k.
- Stage5: 3 heldout donors x 4 folds x 2 models = 24 runs, plus 4 CellFlow
  known_type_day runs to control for the change in context encoding.
- Stage5 starts only after every Stage4 evaluation has a completion marker.
- A failed queue prevents progression to the next stage. Other already-running
  queues finish; unrelated processes are never terminated.
- `scripts/report_followup.py` refreshes the report after each completed stage.

## Inspect

```bash
ROOT=/data/zyfeng/CellFlow/combination_resources_20261012/pbmc_followup_20261022
tail -n 30 "$ROOT/logs/pipeline.20261022_112944.log"
tail -n 20 "$ROOT/logs/early.CellFlow.seed42.singles.20261022_112944.log"
find "$ROOT/runs" -name EVALUATION_COMPLETE.json
```

Refresh status/report without touching training:

```bash
ROOT=/data/zyfeng/CellFlow/combination_resources_20261012/pbmc_followup_20261022
MPLCONFIGDIR=/tmp/aivc-followup-mpl \
  /data/zyfeng/CellFlow/combination_resources_20261012/envs/modern_combo/bin/python \
  "$ROOT/scripts/report_followup.py"
```

Only after the current pipeline has exited, resume with:

```bash
bash /data/zyfeng/CellFlow/combination_resources_20261012/pbmc_followup_20261022/scripts/run_stages45.sh
```

The pipeline uses a lock, verifies inputs, reuses completed predictions, and
resumes checkpoints. It never selects checkpoints from heldout combination
test scores. Formal training results are not implied by smoke-test completion.
