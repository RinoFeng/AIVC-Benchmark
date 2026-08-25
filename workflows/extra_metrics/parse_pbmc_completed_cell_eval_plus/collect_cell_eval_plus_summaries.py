#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def read_manifest_row(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    with path.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            return dict(row)
    return {}


def load_json(path: Path) -> dict:
    if not path.exists():
        return {}
    with path.open() as f:
        return json.load(f)


def flatten(prefix: str, obj: dict) -> dict[str, object]:
    out = {}
    for k, v in obj.items():
        if isinstance(v, (int, float, str, bool)) or v is None:
            out[f"{prefix}{k}"] = v
    return out


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--root", default="/data/zyfeng/State/results/summary/extra_metrics_framework_20260812/parse_pbmc_completed_cell_eval_plus")
    p.add_argument("--out", default="")
    args = p.parse_args()
    root = Path(args.root)
    rows = []
    for source in sorted(root.glob("*/*/source_manifest_row.tsv")):
        outdir = source.parent
        row = read_manifest_row(source)
        row["outdir"] = str(outdir)
        delta = load_json(outdir / "delta" / "cell_eval_plus_delta_summary.json")
        dist = load_json(outdir / "distribution" / "cell_eval_plus_distribution_summary.json")
        de = load_json(outdir / "de_recovery" / "cell_eval_plus_de_recovery_summary.json")
        if delta:
            row.update(flatten("delta_", {k: v for k, v in delta.items() if k != "metric_means" and k != "metric_medians" and k != "parameters"}))
            row.update({f"delta_mean_{k}": v for k, v in delta.get("metric_means", {}).items()})
            row.update({f"delta_median_{k}": v for k, v in delta.get("metric_medians", {}).items()})
        if dist:
            row.update(flatten("dist_", {k: v for k, v in dist.items() if k != "metric_means" and k != "metric_medians" and k != "parameters" and k != "pca"}))
            row.update({f"dist_mean_{k}": v for k, v in dist.get("metric_means", {}).items()})
            row.update({f"dist_median_{k}": v for k, v in dist.get("metric_medians", {}).items()})
        if de:
            row.update(flatten("de_", {k: v for k, v in de.items() if k != "metric_means" and k != "metric_medians" and k != "parameters"}))
            row.update({f"de_mean_{k}": v for k, v in de.get("metric_means", {}).items()})
            row.update({f"de_median_{k}": v for k, v in de.get("metric_medians", {}).items()})
        rows.append(row)
    out = Path(args.out) if args.out else root / "combined_cell_eval_plus_summary.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    keys = []
    seen = set()
    for row in rows:
        for k in row:
            if k not in seen:
                keys.append(k)
                seen.add(k)
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out} rows={len(rows)}")


if __name__ == "__main__":
    main()
