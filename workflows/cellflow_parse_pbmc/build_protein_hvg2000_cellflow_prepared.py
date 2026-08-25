#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import shutil
import time
from pathlib import Path

os.environ.setdefault("TMPDIR", "/data/zyfeng/State/tmp")
os.environ.setdefault("MPLCONFIGDIR", "/data/zyfeng/State/tmp/matplotlib_cache")
os.environ.setdefault("NUMBA_CACHE_DIR", "/data/zyfeng/State/tmp/numba_cache")
for _p in (os.environ["TMPDIR"], os.environ["MPLCONFIGDIR"], os.environ["NUMBA_CACHE_DIR"]):
    os.makedirs(_p, exist_ok=True)

import h5py
import numpy as np


REQUIRED_OFFICIAL_UNS = ("esm2_embeddings", "donor_embeddings")


def log(message: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def h5_path_exists(f: h5py.File, path: str) -> bool:
    try:
        f[path]
        return True
    except KeyError:
        return False


def h5_shape(path: Path) -> tuple[int, int]:
    with h5py.File(path, "r") as f:
        if "X" not in f:
            raise KeyError(f"{path} lacks /X")
        x = f["X"]
        if not isinstance(x, h5py.Dataset):
            raise TypeError(f"{path}/X is not a dense HDF5 dataset. Expected processed HVG2000 dense .X.")
        n_obs, n_vars = x.shape
        return int(n_obs), int(n_vars)


def ensure_all_var_hvg_true(path: Path) -> None:
    with h5py.File(path, "a") as f:
        if "var" not in f:
            raise KeyError(f"{path} lacks /var")
        n_vars = int(f["X"].shape[1])
        var = f["var"]
        if "highly_variable" in var:
            del var["highly_variable"]
        ds = var.create_dataset("highly_variable", data=np.ones(n_vars, dtype=np.bool_))
        ds.attrs["encoding-type"] = "array"
        ds.attrs["encoding-version"] = "0.2.0"
        log(f"set /var/highly_variable=True for all {n_vars} genes")


def inject_official_uns(output: Path, official: Path) -> None:
    with h5py.File(output, "a") as dst, h5py.File(official, "r") as src:
        if "uns" not in src:
            raise KeyError(f"{official} lacks /uns")
        if "uns" not in dst:
            uns = dst.create_group("uns")
            uns.attrs["encoding-type"] = "dict"
            uns.attrs["encoding-version"] = "0.1.0"
        else:
            uns = dst["uns"]
        for key in REQUIRED_OFFICIAL_UNS:
            official_path = f"uns/{key}"
            if not h5_path_exists(src, official_path):
                raise KeyError(f"{official} missing {official_path}")
            if key in uns:
                del uns[key]
            log(f"copy official /uns/{key}")
            src["uns"].copy(key, uns)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--state-hvg2000-path", required=True)
    ap.add_argument("--official-cellflow-path", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    src = Path(args.state_hvg2000_path)
    official = Path(args.official_cellflow_path)
    out = Path(args.output)
    partial = out.with_suffix(out.suffix + ".partial")

    if not src.exists():
        raise FileNotFoundError(src)
    if not official.exists():
        raise FileNotFoundError(official)
    if out.exists():
        if not args.overwrite:
            raise FileExistsError(f"Output exists: {out}")
        out.unlink()
    if partial.exists():
        partial.unlink()
    out.parent.mkdir(parents=True, exist_ok=True)

    n_obs, n_vars = h5_shape(src)
    if n_vars != 2000:
        log(f"warning: input has n_vars={n_vars}, expected 2000")
    log(f"copy {src} -> {partial}")
    shutil.copy2(src, partial)
    ensure_all_var_hvg_true(partial)
    inject_official_uns(partial, official)

    summary = {
        "source_state_hvg2000_path": str(src),
        "official_cellflow_path": str(official),
        "output": str(out),
        "n_obs": n_obs,
        "n_vars": n_vars,
        "mode": "copy_processed_protein_hvg2000_then_inject_cellflow_official_uns_embeddings",
        "copied_official_uns_keys": list(REQUIRED_OFFICIAL_UNS),
        "var_highly_variable": "set_all_true",
    }
    with h5py.File(partial, "a") as f:
        f.attrs["cellflow_prepared_summary_json"] = json.dumps(summary)
    partial.rename(out)
    out.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    log(json.dumps(summary, indent=2))
    log("done")


if __name__ == "__main__":
    main()
