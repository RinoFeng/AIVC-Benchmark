#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Validate that obs groups are contiguous in h5ad row order.")
    p.add_argument("--adata", required=True)
    p.add_argument("--group-cols", default="donor,cytokine")
    p.add_argument("--output-json", default="")
    p.add_argument("--max-errors", type=int, default=20)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    cols = [x.strip() for x in args.group_cols.split(",") if x.strip()]
    a = ad.read_h5ad(args.adata, backed="r")
    obs = a.obs[cols].astype(str).copy()
    seen_closed = set()
    active = None
    errors = []
    n_switch = 0
    for i, row in enumerate(obs.itertuples(index=False, name=None)):
        key = tuple(row)
        if active is None:
            active = key
            continue
        if key == active:
            continue
        seen_closed.add(active)
        n_switch += 1
        if key in seen_closed:
            errors.append({"row": i, "group": key, "previous_group": active})
            if len(errors) >= args.max_errors:
                break
        active = key
    a.file.close()
    result = {
        "adata": args.adata,
        "group_cols": cols,
        "status": "pass" if not errors else "fail",
        "n_switches_observed": n_switch,
        "n_errors": len(errors),
        "errors": errors,
    }
    print(json.dumps(result, indent=2))
    if args.output_json:
        Path(args.output_json).parent.mkdir(parents=True, exist_ok=True)
        with open(args.output_json, "w") as f:
            json.dump(result, f, indent=2)
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
