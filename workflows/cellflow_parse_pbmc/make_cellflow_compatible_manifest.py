#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-manifest", required=True)
    ap.add_argument("--output-manifest", required=True)
    args = ap.parse_args()

    src = Path(args.input_manifest)
    out = Path(args.output_manifest)
    with src.open() as f:
        manifest = json.load(f)

    protocol = manifest.get("protocol")
    if protocol == "zeroshot":
        converted = manifest
    elif protocol == "zeroshot_control_visible_multi_context":
        splits = manifest["splits"]
        converted = {
            "manifest_version": manifest.get("manifest_version", 1),
            "dataset_name": manifest["dataset_name"],
            "protocol": "zeroshot",
            "task_name": manifest.get("task_name", ""),
            "seed": manifest.get("seed", 42),
            "source_manifest": str(src),
            "columns": manifest["columns"],
            "splits": {
                "zeroshot_contexts": {
                    "val": list(splits.get("val_contexts", [])),
                    "test": list(splits.get("test_contexts", [])),
                },
                "train_contexts": list(splits.get("train_contexts", [])),
                "rule": splits.get(
                    "rule",
                    "control-visible zero-shot: held-out context controls are visible; perturbed cells are withheld.",
                ),
            },
            "preprocessing": manifest.get("preprocessing", {}),
        }
    else:
        raise ValueError(f"Unsupported input protocol for conversion: {protocol}")

    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(converted, indent=2) + "\n")
    print(f"[manifest] {out}")
    print(json.dumps(converted["splits"], indent=2))


if __name__ == "__main__":
    main()
