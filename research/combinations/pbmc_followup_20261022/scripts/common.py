from pathlib import Path
import hashlib
import json
import os
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RESOURCES = ROOT.parent


def log(message):
    print(time.strftime('%F %T'), message, flush=True)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.partial.json')
    temp.write_text(json.dumps(value, indent=2, default=lambda v: v.item() if isinstance(v, np.generic) else str(v)))
    temp.replace(path)


def require_contract(path, value):
    path = Path(path)
    if path.exists():
        assert json.loads(path.read_text()) == value, f'Contract mismatch: {path}'
    else:
        write_json(path, value)


def seed_for(*keys):
    return int(hashlib.sha256('|'.join(map(str, keys)).encode()).hexdigest()[:8], 16)


def mean_rmse(a, b):
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b))**2)))


def cosine(a, b):
    den = np.linalg.norm(a) * np.linalg.norm(b)
    return float(a @ b / den) if den > 1e-12 else np.nan


def versioned_contract(dataset, fold, model, prepared, extra=None):
    value = dict(version='v2_20261021', dataset=dataset, fold=fold, model=model,
                 prepared_sha256=sha(prepared), seed=42)
    if extra:
        value.update(extra)
    return value

V2 = RESOURCES / 'benchmark_v2_20261021'
