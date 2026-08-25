#!/usr/bin/env python
"""Create a compact HVG-only h5ad from a State processed h5ad.

The Parse-PBMC State preprocessing stores:
  - full-gene expression in .X
  - top-HVG expression in .obsm["X_hvg"]

For ST+HVG training, the full-gene .X is unnecessary and very large.  This
script writes a new h5ad whose .X is the HVG matrix and whose .var only contains
the corresponding HVG genes.  It also creates obsm/X_hvg as a hard link to X so
existing configs using embed_key=X_hvg continue to work without duplicating the
matrix on disk.
"""

from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path

import h5py
import numpy as np


DEFAULT_OBS_COLUMNS = ("sample", "donor", "cytokine", "treatment", "cell_type")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Input State processed h5ad.")
    parser.add_argument("--output", required=True, help="Output compact HVG-only h5ad.")
    parser.add_argument(
        "--hvg-key",
        default="highly_variable",
        help="Boolean column in var indicating HVG genes.",
    )
    parser.add_argument(
        "--hvg-obsm-key",
        default="X_hvg",
        help="obsm key containing the HVG expression matrix.",
    )
    parser.add_argument(
        "--chunk-rows",
        type=int,
        default=8192,
        help="Rows copied per chunk when writing X.",
    )
    parser.add_argument(
        "--compression",
        default=None,
        choices=[None, "gzip", "lzf"],
        help="Optional HDF5 compression for X. Default is no compression for speed.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite output if it already exists.",
    )
    parser.add_argument(
        "--obs-columns",
        default=",".join(DEFAULT_OBS_COLUMNS),
        help=(
            "Comma-separated obs columns to keep, or 'all'. Default keeps the "
            "columns needed by Parse-PBMC split/train/eval: "
            f"{','.join(DEFAULT_OBS_COLUMNS)}."
        ),
    )
    return parser.parse_args()


def copy_group(src: h5py.Group, dst_parent: h5py.Group, name: str) -> None:
    if name in src:
        src.copy(name, dst_parent)


def copy_dataset_chunked(
    src_ds: h5py.Dataset,
    dst_group: h5py.Group,
    name: str,
    row_mask: np.ndarray | None = None,
    chunk_rows: int = 1_000_000,
) -> h5py.Dataset:
    """Copy a 1D dataframe column dataset with optional row subsetting."""
    if row_mask is not None:
        data = src_ds.asstr()[:] if src_ds.dtype.kind == "O" else src_ds[:]
        data = data[row_mask]
        if data.dtype.kind in {"O", "U", "S"}:
            ds = dst_group.create_dataset(
                name,
                data=data.astype(object),
                dtype=h5py.string_dtype("utf-8"),
            )
        else:
            ds = dst_group.create_dataset(name, data=data)
    else:
        shape = src_ds.shape
        if src_ds.dtype.kind == "O":
            ds = dst_group.create_dataset(
                name,
                shape=shape,
                dtype=h5py.string_dtype("utf-8"),
            )
            for start in range(0, shape[0], chunk_rows):
                end = min(start + chunk_rows, shape[0])
                ds[start:end] = src_ds.asstr()[start:end].astype(object)
        else:
            chunks = src_ds.chunks
            if chunks is None and len(shape) == 1:
                chunks = (min(chunk_rows, shape[0]),)
            ds = dst_group.create_dataset(name, shape=shape, dtype=src_ds.dtype, chunks=chunks)
            for start in range(0, shape[0], chunk_rows):
                end = min(start + chunk_rows, shape[0])
                ds[start:end] = src_ds[start:end]

    for attr_key, attr_val in src_ds.attrs.items():
        ds.attrs[attr_key] = attr_val
    return ds


def copy_dataframe_group(
    src_group: h5py.Group,
    dst_parent: h5py.Group,
    name: str,
    row_mask: np.ndarray | None = None,
    chunk_rows: int = 1_000_000,
    reset_index: bool = False,
    keep_columns: set[str] | None = None,
) -> None:
    """Copy AnnData dataframe-encoded obs/var group with progress."""
    dst_group = dst_parent.create_group(name)
    for key, value in src_group.attrs.items():
        dst_group.attrs[key] = value

    index_key = src_group.attrs.get("_index", "_index")
    for key, obj in src_group.items():
        if keep_columns is not None and key != index_key and key not in keep_columns:
            continue
        print(f"[copy {name}] {key}", flush=True)
        if reset_index and key == index_key:
            n = obj.shape[0]
            if row_mask is not None:
                n = int(row_mask.sum())
            ds = dst_group.create_dataset(
                key,
                shape=(n,),
                dtype=np.int64,
                chunks=(min(chunk_rows, n),),
            )
            for start in range(0, n, chunk_rows):
                end = min(start + chunk_rows, n)
                ds[start:end] = np.arange(start, end, dtype=np.int64)
                if start == 0 or end == n:
                    print(f"[copy {name}] {key} rows {end:,}/{n:,}", flush=True)
            ds.attrs["encoding-type"] = "array"
            ds.attrs["encoding-version"] = "0.2.0"
            continue
        if isinstance(obj, h5py.Dataset):
            copy_dataset_chunked(obj, dst_group, key, row_mask=row_mask, chunk_rows=chunk_rows)
        elif isinstance(obj, h5py.Group):
            out_sub = dst_group.create_group(key)
            for attr_key, attr_val in obj.attrs.items():
                out_sub.attrs[attr_key] = attr_val
            for sub_key, sub_obj in obj.items():
                if not isinstance(sub_obj, h5py.Dataset):
                    raise TypeError(f"Nested non-dataset column is unsupported: {name}/{key}/{sub_key}")
                # For categorical groups, categories are small and codes align with rows.
                sub_mask = row_mask if sub_key == "codes" else None
                copy_dataset_chunked(
                    sub_obj,
                    out_sub,
                    sub_key,
                    row_mask=sub_mask,
                    chunk_rows=chunk_rows,
                )
        else:
            raise TypeError(f"Unsupported HDF5 object: {name}/{key}")


def copy_var_subset(src_var: h5py.Group, dst: h5py.File, hvg_mask: np.ndarray) -> None:
    copy_dataframe_group(src_var, dst, "var", row_mask=hvg_mask, chunk_rows=1_000_000)


def write_hvg_matrix(
    src_x: h5py.Dataset,
    dst: h5py.File,
    chunk_rows: int,
    compression: str | None,
) -> None:
    n_obs, n_hvgs = src_x.shape
    chunks = (min(chunk_rows, n_obs), n_hvgs)
    x = dst.create_dataset(
        "X",
        shape=(n_obs, n_hvgs),
        dtype=src_x.dtype,
        chunks=chunks,
        compression=compression,
    )
    x.attrs["encoding-type"] = "array"
    x.attrs["encoding-version"] = "0.2.0"

    t0 = time.time()
    for start in range(0, n_obs, chunk_rows):
        end = min(start + chunk_rows, n_obs)
        x[start:end, :] = src_x[start:end, :]
        if start == 0 or end == n_obs or (start // chunk_rows) % 100 == 0:
            elapsed = time.time() - t0
            rate = end / elapsed if elapsed else 0.0
            print(
                f"[copy X] rows {end:,}/{n_obs:,} "
                f"({end / n_obs:.1%}), {rate:,.0f} rows/s",
                flush=True,
            )


def main() -> None:
    args = parse_args()
    input_path = Path(args.input)
    output_path = Path(args.output)
    tmp_path = output_path.with_suffix(output_path.suffix + ".tmp")

    if not input_path.exists():
        raise FileNotFoundError(input_path)
    if output_path.exists() and not args.overwrite:
        raise FileExistsError(f"Output exists: {output_path}. Use --overwrite.")
    if tmp_path.exists():
        if args.overwrite:
            tmp_path.unlink()
        else:
            raise FileExistsError(f"Temporary output exists: {tmp_path}.")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if args.obs_columns.strip().lower() == "all":
        obs_columns = None
    else:
        obs_columns = {x.strip() for x in args.obs_columns.split(",") if x.strip()}
        if not obs_columns:
            raise ValueError("--obs-columns cannot be empty; use 'all' to keep all obs columns.")

    with h5py.File(input_path, "r") as src:
        hvg_ds_path = f"var/{args.hvg_key}"
        x_hvg_path = f"obsm/{args.hvg_obsm_key}"
        if hvg_ds_path not in src:
            raise KeyError(f"Missing {hvg_ds_path}")
        if x_hvg_path not in src:
            raise KeyError(f"Missing {x_hvg_path}")

        hvg_mask = src[hvg_ds_path][:].astype(bool)
        n_hvgs = int(hvg_mask.sum())
        x_hvg = src[x_hvg_path]
        if x_hvg.shape[1] != n_hvgs:
            raise ValueError(
                f"{x_hvg_path} has {x_hvg.shape[1]} columns but var/{args.hvg_key} "
                f"has {n_hvgs} true values."
            )

        print(f"Input: {input_path}")
        print(f"Output: {output_path}")
        print(f"n_obs={x_hvg.shape[0]:,}, n_hvgs={n_hvgs:,}, dtype={x_hvg.dtype}")
        print(f"obs columns: {'all' if obs_columns is None else sorted(obs_columns)}")

        if obs_columns is not None:
            missing_obs = sorted(obs_columns.difference(src["obs"].keys()))
            if missing_obs:
                raise KeyError(f"Missing requested obs columns: {missing_obs}")

        with h5py.File(tmp_path, "w") as dst:
            for key, value in src.attrs.items():
                dst.attrs[key] = value

            copy_dataframe_group(
                src["obs"],
                dst,
                "obs",
                row_mask=None,
                chunk_rows=1_000_000,
                reset_index=True,
                keep_columns=obs_columns,
            )
            copy_var_subset(src["var"], dst, hvg_mask)
            copy_group(src, dst, "uns")
            for empty_group in ["layers", "obsp", "varm", "varp"]:
                group = dst.create_group(empty_group)
                group.attrs["encoding-type"] = "dict"
                group.attrs["encoding-version"] = "0.1.0"

            write_hvg_matrix(
                src_x=x_hvg,
                dst=dst,
                chunk_rows=args.chunk_rows,
                compression=args.compression,
            )

            obsm = dst.create_group("obsm")
            obsm.attrs["encoding-type"] = "dict"
            obsm.attrs["encoding-version"] = "0.1.0"
            obsm[args.hvg_obsm_key] = dst["X"]

            summary = {
                "source_h5ad": str(input_path),
                "output_h5ad": str(output_path),
                "n_obs": int(x_hvg.shape[0]),
                "n_vars": n_hvgs,
                "x_source": x_hvg_path,
                "x_target": "X",
                "obsm_hardlink": f"obsm/{args.hvg_obsm_key} -> X",
                "hvg_key": args.hvg_key,
                "compression": args.compression,
                "chunk_rows": args.chunk_rows,
                "obs_columns": "all" if obs_columns is None else sorted(obs_columns),
                "obs_index": "reset_int64_0_based",
            }
            dst.attrs["hvg_only_summary_json"] = json.dumps(summary)

    if output_path.exists() and args.overwrite:
        output_path.unlink()
    shutil.move(str(tmp_path), str(output_path))

    summary_path = output_path.with_suffix(output_path.suffix + ".summary.json")
    with h5py.File(output_path, "r") as out:
        summary = json.loads(out.attrs["hvg_only_summary_json"])
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote: {output_path}")
    print(f"Wrote: {summary_path}")


if __name__ == "__main__":
    main()
