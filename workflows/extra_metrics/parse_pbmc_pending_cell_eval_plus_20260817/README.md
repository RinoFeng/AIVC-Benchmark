# Parse-PBMC pending Cell-Eval+ jobs 2026-08-17

This folder contains scripts to finish Cell-Eval+ metrics for models whose full cell-eval is complete but unified extra metrics were missing.

## All metrics manifest

`parse_pbmc_pending_all_metrics_pairs.tsv`

Runs delta, distribution, and DE-recovery using existing `run_from_manifest_sequential.sh` with frozen Parse-PBMC PCA templates.

Included now:

- `ST_SE / donor`: full cell-eval complete; combined prediction/real h5ad available.
- `Stack / donor`: full cell-eval complete; combined prediction/real h5ad available.
- `PerturbDiff / donor`: full cell-eval complete; h5ad found at `/data/jin_he/projects/04perturbdiff/data/sampling_donor_pbmc_hvg2000_zero_shot_8_10`.
- `PerturbDiff / celltype`: full cell-eval complete; h5ad found at `/data/jin_he/projects/04perturbdiff/data/sampling_celltpye_pbmc_hvg2000_zero_shot_8_10`.

Not included:

- `ST_SE / celltype`: full cell-eval still incomplete.
- `Stack / celltype`: split cell-eval is currently running; add after all four celltypes finish.

## Context handling

The shared runner now applies a donor context filter only for rows with `task=donor`:

```text
^Donor[0-9]+$
```

Rows with `task=celltype` are not filtered, so `B Intermediate-Memory`, `CD4 Memory`, `CD14 Mono`, and `pDC` DE files are kept.
