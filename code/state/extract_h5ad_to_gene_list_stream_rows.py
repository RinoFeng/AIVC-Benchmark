#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

import h5py
import numpy as np


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def read_tokens(path: str) -> list[str]:
    text = Path(path).read_text()
    text = text.replace("\\n", "\n").replace("\r", "\n")
    return [x.strip() for x in text.splitlines() if x.strip()]


def decode_array(values) -> list[str]:
    out: list[str] = []
    for x in values:
        if isinstance(x, bytes):
            out.append(x.decode("utf-8"))
        else:
            out.append(str(x))
    return out


def sizeof_gib(n_bytes: int) -> float:
    return n_bytes / 1024**3


def create_empty_dict_group(parent: h5py.File, name: str) -> h5py.Group:
    g = parent.create_group(name)
    g.attrs["encoding-type"] = "dict"
    g.attrs["encoding-version"] = "0.1.0"
    return g


def resolve_gene_indices(
    src: h5py.File,
    gene_list: list[str],
    var_gene_list_path: str,
) -> tuple[np.ndarray, list[str], dict[str, object]]:
    var_names = decode_array(src["var"]["_index"][:])
    var_pos = {g: i for i, g in enumerate(var_names)}
    keep = [g for g in gene_list if g in var_pos]
    mapping = "var_names"
    missing = [g for g in gene_list if g not in var_pos]

    if not keep and var_gene_list_path:
        full_genes = read_tokens(var_gene_list_path)
        if len(full_genes) != len(var_names):
            raise ValueError(
                f"--var-gene-list length {len(full_genes)} != h5ad n_vars {len(var_names)}: {var_gene_list_path}"
            )
        var_pos = {g: i for i, g in enumerate(full_genes)}
        keep = [g for g in gene_list if g in var_pos]
        missing = [g for g in gene_list if g not in var_pos]
        mapping = "external_var_gene_list"

    if not keep:
        raise ValueError("No requested genes found in h5ad var/_index or --var-gene-list mapping.")

    idx = np.asarray([var_pos[g] for g in keep], dtype=np.int64)
    return idx, keep, {
        "mapping": mapping,
        "n_requested_genes": int(len(gene_list)),
        "n_extracted_genes": int(len(keep)),
        "n_missing_genes": int(len(missing)),
        "missing_gene_examples": missing[:20],
        "gene_list_hash": hashlib.sha256("\n".join(keep).encode()).hexdigest()[:16],
    }


def write_var_group(dst: h5py.File, genes: list[str]) -> None:
    str_dt = h5py.string_dtype(encoding="utf-8")
    var = dst.create_group("var")
    var.attrs["_index"] = "_index"
    var.attrs["column-order"] = np.asarray([], dtype=str_dt)
    var.attrs["encoding-type"] = "dataframe"
    var.attrs["encoding-version"] = "0.2.0"
    ds = var.create_dataset("_index", data=np.asarray(genes, dtype=object), dtype=str_dt)
    ds.attrs["encoding-type"] = "string-array"
    ds.attrs["encoding-version"] = "0.2.0"


def copy_obs_group(src: h5py.File, dst: h5py.File) -> None:
    if "obs" not in src:
        raise ValueError("Input h5ad has no obs group.")
    src.copy("obs", dst)


def stream_x(
    src_x: h5py.Dataset,
    dst_x: h5py.Dataset,
    idx: np.ndarray,
    row_block_size: int,
    log_every_blocks: int,
) -> None:
    n_obs, n_vars = src_x.shape
    n_keep = len(idx)
    t0 = time.time()
    log(
        "stream X start: "
        f"source_shape=({n_obs}, {n_vars}) target_shape=({n_obs}, {n_keep}) "
        f"dtype={src_x.dtype} source_chunks={src_x.chunks} source_compression={src_x.compression} "
        f"row_block_size={row_block_size}"
    )
    for block_i, start in enumerate(range(0, n_obs, row_block_size), start=1):
        end = min(start + row_block_size, n_obs)
        block = src_x[start:end, :]
        out_block = np.asarray(block[:, idx], dtype=np.float32, order="C")
        dst_x[start:end, :] = out_block
        if block_i == 1 or block_i % log_every_blocks == 0 or end == n_obs:
            elapsed = (time.time() - t0) / 60
            rate = end / elapsed if elapsed > 0 else float("nan")
            log(f"stream X progress: rows={end}/{n_obs} blocks={block_i} elapsed_min={elapsed:.1f} rows_per_min={rate:.0f}")
    log(f"stream X done: elapsed_min={(time.time() - t0) / 60:.1f}")


def extract_one(args: argparse.Namespace) -> dict[str, object]:
    input_path = Path(args.input).resolve()
    output_path = Path(args.output).resolve()
    if output_path.exists() and not args.force:
        raise FileExistsError(f"Output exists; pass --force to overwrite: {output_path}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = output_path.with_suffix(output_path.suffix + ".tmp")
    if tmp_path.exists():
        tmp_path.unlink()

    gene_list = read_tokens(args.gene_list)
    if not gene_list:
        raise ValueError(f"Empty --gene-list: {args.gene_list}")

    compression = None if args.compression == "none" else args.compression
    log(f"open input: {input_path}")
    with h5py.File(input_path, "r") as src:
        if "X" not in src or not isinstance(src["X"], h5py.Dataset):
            raise ValueError("This stream extractor currently supports dense h5ad /X datasets only.")
        src_x = src["X"]
        if len(src_x.shape) != 2:
            raise ValueError(f"Expected 2D /X dataset, got shape={src_x.shape}")
        idx, genes, gene_info = resolve_gene_indices(src, gene_list, args.var_gene_list)
        n_obs = int(src_x.shape[0])
        n_vars = int(src_x.shape[1])
        n_keep = int(len(idx))
        raw_target_gib = n_obs * n_keep * np.dtype("float32").itemsize / 1024**3
        full_block_gib = min(args.row_block_size, n_obs) * int(src_x.shape[1]) * np.dtype(src_x.dtype).itemsize / 1024**3
        target_block_gib = min(args.row_block_size, n_obs) * n_keep * np.dtype("float32").itemsize / 1024**3
        log(
            f"gene_info={gene_info} target_float32_gib={raw_target_gib:.2f} "
            f"estimated_block_memory_gib={full_block_gib + target_block_gib:.2f}"
        )

        with h5py.File(tmp_path, "w") as dst:
            dst.attrs["encoding-type"] = "anndata"
            dst.attrs["encoding-version"] = "0.1.0"
            copy_obs_group(src, dst)
            write_var_group(dst, genes)
            create_empty_dict_group(dst, "uns")
            create_empty_dict_group(dst, "layers")
            create_empty_dict_group(dst, "obsm")
            create_empty_dict_group(dst, "obsp")
            create_empty_dict_group(dst, "varm")
            create_empty_dict_group(dst, "varp")

            chunks = None
            if compression is not None:
                write_chunk_rows = max(1, min(args.write_chunk_rows, n_obs))
                chunks = (write_chunk_rows, n_keep)
            dst_x = dst.create_dataset(
                "X",
                shape=(n_obs, n_keep),
                dtype="float32",
                chunks=chunks,
                compression=compression,
            )
            dst_x.attrs["encoding-type"] = "array"
            dst_x.attrs["encoding-version"] = "0.2.0"
            stream_x(src_x, dst_x, idx, args.row_block_size, args.log_every_blocks)

    tmp_path.replace(output_path)
    size_gib = sizeof_gib(output_path.stat().st_size)
    log(f"wrote output: {output_path} size_gib={size_gib:.2f}")

    manifest = {
        "input": str(input_path),
        "output": str(output_path),
        "source_shape": [int(n_obs), int(n_vars)],
        "output_shape": [int(n_obs), int(n_keep)],
        "output_size_gib": size_gib,
        "compression": args.compression,
        "row_block_size": args.row_block_size,
        "write_chunk_rows": args.write_chunk_rows if compression is not None else None,
        **gene_info,
    }
    manifest_path = output_path.with_suffix(output_path.suffix + ".stream_manifest.json")
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    log(f"wrote manifest: {manifest_path}")
    return manifest


def validate_h5ad(path: str) -> None:
    import anndata as ad

    log(f"validate read_h5ad backed: {path}")
    a = ad.read_h5ad(path, backed="r")
    try:
        log(f"validate ok: shape={a.shape}")
    finally:
        a.file.close()


def main() -> None:
    p = argparse.ArgumentParser(description="Stream a dense h5ad into a fixed gene-list h5ad by row blocks.")
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--gene-list", required=True)
    p.add_argument("--var-gene-list", default="")
    p.add_argument("--row-block-size", type=int, default=32768)
    p.add_argument("--write-chunk-rows", type=int, default=2048)
    p.add_argument("--log-every-blocks", type=int, default=10)
    p.add_argument("--compression", choices=["none", "lzf", "gzip"], default="none")
    p.add_argument("--force", action="store_true")
    p.add_argument("--validate", action="store_true")
    args = p.parse_args()
    if args.row_block_size <= 0:
        raise ValueError("--row-block-size must be positive")
    if args.write_chunk_rows <= 0:
        raise ValueError("--write-chunk-rows must be positive")
    manifest = extract_one(args)
    if args.validate:
        validate_h5ad(manifest["output"])


if __name__ == "__main__":
    main()
