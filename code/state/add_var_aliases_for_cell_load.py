#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import h5py


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Add lightweight /var aliases expected by cell_load without rewriting expression matrices. "
            "Aliases are HDF5 hardlinks when possible."
        )
    )
    p.add_argument("--h5ad-dir", required=True)
    p.add_argument("--pattern", default="*.h5ad")
    p.add_argument("--gene-name-source", default="gene_symbol")
    p.add_argument("--index-source", default="ensembl_id")
    p.add_argument("--overwrite", action="store_true")
    return p.parse_args()


def ensure_hardlink(group: h5py.Group, dst: str, src: str, overwrite: bool) -> str:
    if src not in group:
        raise KeyError(f"Missing source /var/{src}")
    if dst in group:
        if not overwrite:
            return "exists"
        del group[dst]
    group[dst] = group[src]
    return "created"


def main() -> None:
    args = parse_args()
    root = Path(args.h5ad_dir)
    if not root.is_dir():
        raise NotADirectoryError(root)
    paths = sorted(root.glob(args.pattern))
    if not paths:
        raise FileNotFoundError(f"No files matched {args.pattern!r} under {root}")

    results = []
    for i, path in enumerate(paths, 1):
        with h5py.File(path, "r+") as f:
            var = f["var"]
            actions = {
                "gene_name": ensure_hardlink(var, "gene_name", args.gene_name_source, args.overwrite),
                "feature": ensure_hardlink(var, "feature", args.gene_name_source, args.overwrite),
                "_index": ensure_hardlink(var, "_index", args.index_source, args.overwrite),
            }
            f.attrs["cell_load_var_aliases_added_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
            f.attrs["cell_load_var_aliases_note"] = (
                f"Added /var/gene_name and /var/feature aliases to /var/{args.gene_name_source}; "
                f"added /var/_index alias to /var/{args.index_source}."
            )
        result = {"file": str(path), "actions": actions}
        results.append(result)
        if i % 10 == 0 or i == len(paths):
            log(f"patched {i}/{len(paths)}")

    out = root / "cell_load_var_alias_patch_manifest.json"
    out.write_text(json.dumps({"h5ad_dir": str(root), "files": results}, indent=2) + "\n")
    log(f"manifest={out}")
    log("done")


if __name__ == "__main__":
    main()
