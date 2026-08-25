#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

from extract_h5ad_to_gene_list_clean import extract_one, read_tokens


def main() -> None:
    p = argparse.ArgumentParser(description="Extract one h5ad into a clean fixed gene-list h5ad, dropping layers/obsm/raw.")
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--gene-list", required=True)
    p.add_argument("--var-gene-list", default="")
    p.add_argument("--label", default="adata")
    p.add_argument("--compression", default="lzf", choices=["lzf", "gzip", "none"])
    p.add_argument("--read-mode", default="backed_columns", choices=["backed_columns", "full_x_then_subset"])
    p.add_argument("--max-memory-gb", type=float, default=0.0)
    p.add_argument("--force", action="store_true")
    args = p.parse_args()

    output = Path(args.output)
    if output.exists() and not args.force:
        print(f"reuse existing output: {output}", flush=True)
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    genes = read_tokens(args.gene_list)
    if not genes:
        raise ValueError(f"Empty --gene-list: {args.gene_list}")
    compression = None if args.compression == "none" else args.compression
    summary = extract_one(
        args.input,
        str(output),
        genes,
        args.var_gene_list,
        compression,
        args.label,
        args.read_mode,
        args.max_memory_gb,
    )
    summary_path = output.with_suffix(output.suffix + ".extract_summary.json")
    summary["requested"] = vars(args)
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"summary={summary_path}", flush=True)


if __name__ == "__main__":
    main()
