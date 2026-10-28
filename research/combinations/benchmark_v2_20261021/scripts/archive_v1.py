"""Keep original checkpoints in place; copy small provenance files and hash weights."""
import json
import shutil

from common import ROOT, RESOURCES, log, sha, write_json

out = ROOT / 'audit/v1_archive'
out.mkdir(parents=True, exist_ok=True)
manifest = []
for label, parent in [('PBMC', RESOURCES / 'pbmc_main_v1_20261019'),
                      ('ComboSciPlex', RESOURCES / 'execution_20261020/ComboSciPlex')]:
    for source in sorted((parent / 'runs/CODEX').rglob('*')):
        if not source.is_file() or source.name.endswith('.lock'):
            continue
        entry = dict(dataset=label, source=str(source), bytes=source.stat().st_size,
                     status='retained; invalid control-to-treated reproduction; superseded by v2')
        if source.suffix in ['.csv', '.json', '.pt']:
            entry['sha256'] = sha(source)
        if source.suffix in ['.csv', '.json']:
            dest = out / label / source.relative_to(parent)
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not dest.exists():
                shutil.copy2(source, dest)
            entry['copied_to'] = str(dest)
        manifest.append(entry)
    script = (parent / 'scripts/train.py') if label == 'PBMC' else parent.parent / 'scripts/train.py'
    dest = out / label / 'old_train.py'
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        shutil.copy2(script, dest)
    manifest.append(dict(source=str(script), copied_to=str(dest), sha256=sha(script)))
write_json(out / 'manifest.json', manifest)
write_json(out / 'NOTICE.json', dict(reason='v1 CODEX trained treated-input -> treated-target, while inference used control input',
    affected=['PBMC singles + 3 LOCO', 'ComboSciPlex singles + 7 LOCO'],
    action='Old weights/predictions remain at recorded original locations; small reports/configurations and training scripts copied here.',
    interpretation='Do not describe old CODEX performance as a valid reproduction. New PBMC validation split and feature fit also change; v1/v2 differences are not a clean causal ablation.'))
log(f'Archived metadata for {len(manifest)} files; originals untouched')
