#!/usr/bin/env python3
"""Create an isolated State prediction run directory backed by an existing checkpoint."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import yaml


def link(source: Path, target: Path) -> None:
    if target.is_symlink() or target.exists():
        target.unlink()
    target.symlink_to(source.resolve())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-run", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--checkpoint", default="best.ckpt")
    args = parser.parse_args()

    source_config = args.source_run / "config.yaml"
    source_checkpoint = args.source_run / "checkpoints" / args.checkpoint
    source_data_module = args.source_run / "data_module.torch"
    for path in (source_config, source_checkpoint, source_data_module):
        if not path.exists():
            raise FileNotFoundError(path)

    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "checkpoints").mkdir(exist_ok=True)
    config = yaml.safe_load(source_config.read_text())
    config["output_dir"] = str(args.outdir.parent.resolve())
    config["name"] = args.outdir.name
    config["use_wandb"] = False
    config.setdefault("data", {}).setdefault("kwargs", {})["num_workers"] = 8
    (args.outdir / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    link(source_data_module, args.outdir / "data_module.torch")
    link(source_checkpoint, args.outdir / "checkpoints" / args.checkpoint)
    for filename in (
        "batch_onehot_map.torch", "cell_type_onehot_map.torch", "pert_onehot_map.pt", "var_dims.pkl"
    ):
        source = args.source_run / filename
        if source.exists():
            link(source, args.outdir / filename)
    (args.outdir / "SOURCE_RUN.txt").write_text(str(args.source_run.resolve()) + "\n")
    print(f"prepared isolated run directory: {args.outdir}")


if __name__ == "__main__":
    main()

