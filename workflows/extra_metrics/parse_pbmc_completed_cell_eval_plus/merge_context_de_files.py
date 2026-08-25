#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import pandas as pd


def context_from_path(path: Path, suffix: str) -> str:
    name = path.name
    if not name.endswith(suffix):
        raise ValueError(f"Unexpected filename for suffix {suffix}: {path}")
    return name[: -len(suffix)]


def main() -> None:
    p = argparse.ArgumentParser(description="Merge cell-eval per-context *_pred_de.csv/*_real_de.csv files into standard pred_de/real_de CSVs.")
    p.add_argument("--cell-eval-dir", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--target-col", default="target")
    p.add_argument("--context-col", default="eval_context")
    p.add_argument("--sep", default="|")
    p.add_argument(
        "--context-regex",
        default=os.environ.get("MERGE_DE_CONTEXT_REGEX", ""),
        help="Optional regex filter for context names. Also read from MERGE_DE_CONTEXT_REGEX.",
    )
    args = p.parse_args()

    root = Path(args.cell_eval_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    pred_files = {context_from_path(p, "_pred_de.csv"): p for p in root.glob("*_pred_de.csv")}
    real_files = {context_from_path(p, "_real_de.csv"): p for p in root.glob("*_real_de.csv")}
    contexts = sorted(set(pred_files) & set(real_files))
    if args.context_regex:
        pattern = re.compile(args.context_regex)
        before = len(contexts)
        contexts = [ctx for ctx in contexts if pattern.search(ctx)]
        print(f"context_regex={args.context_regex!r} kept={len(contexts)} filtered={before - len(contexts)}")
    if not contexts:
        raise SystemExit(f"No paired *_pred_de.csv/*_real_de.csv files found under {root}")

    manifest_rows = []
    for label, files in [("pred", pred_files), ("real", real_files)]:
        frames = []
        for ctx in contexts:
            f = files[ctx]
            df = pd.read_csv(f)
            if args.target_col not in df.columns:
                raise KeyError(f"{f} missing target column {args.target_col!r}")
            original_target = df[args.target_col].astype(str)
            df[args.context_col] = ctx
            df["original_target"] = original_target
            df[args.target_col] = ctx + args.sep + original_target
            frames.append(df)
            manifest_rows.append({"kind": label, "context": ctx, "path": str(f), "n_rows": int(len(df))})
        merged = pd.concat(frames, ignore_index=True)
        out = outdir / f"merged_{label}_de.csv"
        merged.to_csv(out, index=False)
        print(f"wrote {out} rows={len(merged)}")
    pd.DataFrame(manifest_rows).to_csv(outdir / "merged_de_manifest.csv", index=False)
    print(f"contexts={len(contexts)} {contexts}")


if __name__ == "__main__":
    main()
