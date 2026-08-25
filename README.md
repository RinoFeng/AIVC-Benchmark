# AIVC Benchmark Backup

Private backup of the virtual-cell benchmark work conducted on Parse-PBMC and
related evaluation tasks. The repository contains reproducible scripts,
workflow configurations, compact result tables, figures, reports, and
presentations.

## Repository layout

```text
code/          Core evaluation, plotting, reporting, and data utility scripts
workflows/     Parse-PBMC execution wrappers and manifests, without runtime logs
artifacts/     Curated reports, figures, presentations, and compact result tables
manifests/     Backup scope, source locations, checksums, and excluded-file audit
tools/         Scripts used to refresh this backup from the server workspace
```

## Evaluation scope

- Tasks: unseen donor and unseen cell type
- Models: State ST+HVG, State ST+SE, CellFlow, PerturbDiff, Stack, and mean baselines
- Comparison spaces: common 2000 HVG and available native gene spaces
- Metric layers: perturbation identification, global effect recovery, DEG
  recovery, distribution recovery, and held-out-context robustness

## Deliberately excluded

This repository does **not** contain raw/processed AnnData, model checkpoints,
full prediction matrices, merged DE inputs, runtime logs, credentials, or large
reproducible long-format tables. See `manifests/backup_sources.tsv` and
`manifests/excluded_large_files.tsv` for provenance.

## Refreshing the backup

On the original server:

```bash
cd /data/zyfeng/aivc-benchmark-backup
bash tools/sync_selected_artifacts.sh
bash tools/build_inventory.sh
```

Absolute source paths in the workflow scripts document the original server
layout and may need adjustment on another machine.

## Confidentiality

This is a private archival repository. Do not make it public or redistribute
its reports, company templates, unpublished model results, or internal paths
without confirming the relevant project and employer policies.

## License

No open-source license is granted. Default copyright restrictions apply.

