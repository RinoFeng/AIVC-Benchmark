#!/usr/bin/env python
"""Subset ST+SE prediction/real AnnData outputs to genes shared with State HVGs.

ST+SE prediction adatas can have numeric var_names (0..n-1) because the decoder
outputs a dense vector. In that case, provide --source-gene-reference to recover
its gene order from the processed ST+SE h5ad used for training.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adata-pred", required=True, type=Path)
    parser.add_argument("--adata-real", required=True, type=Path)
    parser.add_argument("--hvg-reference", required=True, type=Path)
    parser.add_argument("--source-gene-reference", type=Path, default=None)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--pred-name", default="adata_pred.h5ad")
    parser.add_argument("--real-name", default="adata_real.h5ad")
    parser.add_argument("--compression", default="gzip", choices=["gzip", "lzf", "none"])
    parser.add_argument(
        "--allow-missing",
        action="store_true",
        help="Subset to the HVG genes present in the source gene space instead of failing on missing HVGs.",
    )
    return parser.parse_args()


def read_gene_names(path: Path) -> list[str]:
    a = ad.read_h5ad(path, backed="r")
    try:
        return [str(x) for x in a.var_names]
    finally:
        a.file.close()


def looks_numeric(names: list[str]) -> bool:
    if not names:
        return False
    head = names[: min(20, len(names))]
    return all(x.isdigit() for x in head)


def resolve_source_genes(src: Path, source_gene_reference: Path | None) -> list[str]:
    src_genes = read_gene_names(src)
    if looks_numeric(src_genes):
        if source_gene_reference is None:
            raise ValueError(
                f"{src} has numeric var_names; pass --source-gene-reference to recover decoder gene order."
            )
        ref_genes = read_gene_names(source_gene_reference)
        if len(ref_genes) != len(src_genes):
            raise ValueError(
                f"source gene reference length {len(ref_genes)} does not match {src} n_vars {len(src_genes)}"
            )
        return ref_genes
    return src_genes


def subset_one(src: Path, out: Path, source_genes: list[str], genes: list[str], compression: str) -> None:
    a = ad.read_h5ad(src, backed="r")
    try:
        if a.n_vars != len(source_genes):
            raise ValueError(f"{src} n_vars {a.n_vars} != source gene list length {len(source_genes)}")
        pos = {g: i for i, g in enumerate(source_genes)}
        col_idx = [pos[g] for g in genes]

        # h5py-backed fancy indexing is safest with monotonically increasing indices.
        # Read columns in file order, then restore the exact selected-HVG order in memory.
        sorted_pairs = sorted(enumerate(col_idx), key=lambda x: x[1])
        sorted_cols = [j for _, j in sorted_pairs]
        restore_order = [orig_i for orig_i, _ in sorted_pairs]
        inverse = [0] * len(restore_order)
        for sorted_i, orig_i in enumerate(restore_order):
            inverse[orig_i] = sorted_i

        b = a[:, sorted_cols].to_memory()
        b = b[:, inverse].copy()
        b.var_names = genes
        kwargs = {} if compression == "none" else {"compression": compression}
        b.write_h5ad(out, **kwargs)
    finally:
        a.file.close()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    for p in (args.adata_pred, args.adata_real, args.hvg_reference):
        if not p.exists():
            raise FileNotFoundError(p)
    if args.source_gene_reference is not None and not args.source_gene_reference.exists():
        raise FileNotFoundError(args.source_gene_reference)

    hvg_genes = read_gene_names(args.hvg_reference)
    source_genes = resolve_source_genes(args.adata_pred, args.source_gene_reference)
    real_source_genes = resolve_source_genes(args.adata_real, args.source_gene_reference)
    if source_genes != real_source_genes:
        raise ValueError("pred and real source gene spaces differ")

    source_set = set(source_genes)
    missing = [g for g in hvg_genes if g not in source_set]
    selected = [g for g in hvg_genes if g in source_set]
    if missing and not args.allow_missing:
        preview = ", ".join(missing[:20])
        raise ValueError(f"Missing {len(missing)} HVG genes from source space. First missing: {preview}")
    if not selected:
        raise ValueError("No HVG genes overlap with source gene space")

    pred_out = args.outdir / args.pred_name
    real_out = args.outdir / args.real_name
    subset_one(args.adata_pred, pred_out, source_genes, selected, args.compression)
    subset_one(args.adata_real, real_out, source_genes, selected, args.compression)

    pred = ad.read_h5ad(pred_out, backed="r")
    real = ad.read_h5ad(real_out, backed="r")
    try:
        if pred.shape != real.shape:
            raise ValueError(f"pred/real shape mismatch after subset: {pred.shape} vs {real.shape}")
        if list(pred.var_names) != list(real.var_names):
            raise ValueError("pred/real var_names mismatch after subset")
        summary = {
            "adata_pred_source": str(args.adata_pred),
            "adata_real_source": str(args.adata_real),
            "hvg_reference": str(args.hvg_reference),
            "source_gene_reference": str(args.source_gene_reference) if args.source_gene_reference else None,
            "adata_pred_subset": str(pred_out),
            "adata_real_subset": str(real_out),
            "n_obs": int(pred.n_obs),
            "n_vars": int(pred.n_vars),
            "hvg_reference_n_vars": len(hvg_genes),
            "source_n_vars": len(source_genes),
            "missing_hvg_n": len(missing),
            "missing_hvg_first50": missing[:50],
            "selected_hvg_n": len(selected),
            "selected_first10": list(map(str, pred.var_names[:10])),
            "compression": args.compression,
        }
    finally:
        pred.file.close()
        real.file.close()

    summary_path = args.outdir / "hvg_subset_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
