#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import shutil
import time
from pathlib import Path

os.environ.setdefault("TMPDIR", "/data/zyfeng/State/tmp")
os.environ.setdefault("MPLCONFIGDIR", "/data/zyfeng/State/tmp/matplotlib_cache")
os.environ.setdefault("NUMBA_CACHE_DIR", "/data/zyfeng/State/tmp/numba_cache")
for _p in (os.environ["TMPDIR"], os.environ["MPLCONFIGDIR"], os.environ["NUMBA_CACHE_DIR"]):
    os.makedirs(_p, exist_ok=True)

import anndata as ad
import h5py
import numpy as np
from anndata._io.specs import write_elem


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="High-memory sorter for large dense h5ad files. Keeps groups contiguous for State consecutive loading."
    )
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--sort-cols", required=True, help="Comma-separated obs columns, e.g. donor,cytokine,cell_type")
    p.add_argument("--obsm-keys", default="X_hvg", help="Comma-separated dense obsm keys to reorder. Empty disables obsm copy.")
    p.add_argument(
        "--link-obsm-to-x-if-source-linked",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="If an obsm key is the same HDF5 object as X in the source file, make it a hardlink to X in the output.",
    )
    p.add_argument("--write-row-chunk", type=int, default=65536, help="Rows per output write chunk")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def compute_order(adata: ad.AnnData, sort_cols: list[str]) -> np.ndarray:
    obs = adata.obs
    missing = [c for c in sort_cols if c not in obs.columns]
    if missing:
        raise KeyError(f"Missing obs sort columns: {missing}")
    keys = [np.arange(adata.n_obs, dtype=np.int64)]
    for col in reversed(sort_cols):
        codes, _ = obs[col].astype(str).factorize(sort=True)
        keys.append(codes.astype(np.int64, copy=False))
    return np.lexsort(tuple(keys))


def copy_attrs(src, dst) -> None:
    for k, v in src.attrs.items():
        dst.attrs[k] = v


def write_dense_reordered(src_ds: h5py.Dataset, dst_parent: h5py.Group | h5py.File, dst_name: str, order: np.ndarray, row_chunk: int) -> None:
    if not isinstance(src_ds, h5py.Dataset):
        raise TypeError(f"Expected dense dataset for {src_ds.name}")
    if len(src_ds.shape) != 2:
        raise NotImplementedError(f"Only 2D dense arrays are supported, got {src_ds.name} shape={src_ds.shape}")

    log(f"loading {src_ds.name} into memory shape={src_ds.shape} dtype={src_ds.dtype}")
    t0 = time.time()
    arr = src_ds[...]
    log(f"loaded {src_ds.name}; elapsed={(time.time()-t0)/60:.1f} min; size={arr.nbytes/1024**3:.1f} GiB")

    dst = dst_parent.create_dataset(
        dst_name,
        shape=src_ds.shape,
        dtype=src_ds.dtype,
        chunks=(min(row_chunk, src_ds.shape[0]), src_ds.shape[1]),
        compression=None,
    )
    copy_attrs(src_ds, dst)

    n = src_ds.shape[0]
    t0 = time.time()
    for start in range(0, n, row_chunk):
        end = min(start + row_chunk, n)
        dst[start:end, :] = arr[order[start:end], :]
        if (start // row_chunk) % 10 == 0 or end == n:
            log(f"wrote {src_ds.name} rows {end}/{n}; elapsed={(time.time()-t0)/60:.1f} min")
    del arr


def copy_optional_empty_group(src: h5py.File, dst: h5py.File, name: str) -> None:
    if name not in src:
        return
    obj = src[name]
    if isinstance(obj, h5py.Group) and len(obj.keys()) == 0:
        src.copy(name, dst)


def main() -> None:
    args = parse_args()
    inp = Path(args.input)
    out = Path(args.output)
    sort_cols = [x.strip() for x in args.sort_cols.split(",") if x.strip()]
    obsm_keys = [x.strip() for x in args.obsm_keys.split(",") if x.strip()]
    if not inp.exists():
        raise FileNotFoundError(inp)
    if out.exists():
        if not args.overwrite:
            raise FileExistsError(f"Output exists: {out}. Pass --overwrite to replace.")
        out.unlink()
    out.parent.mkdir(parents=True, exist_ok=True)

    log(f"input={inp}")
    log(f"output={out}")
    log(f"sort_cols={sort_cols} obsm_keys={obsm_keys}")

    adata = ad.read_h5ad(inp, backed="r")
    order = compute_order(adata, sort_cols)
    summary = {
        "input": str(inp),
        "output": str(out),
        "n_obs": int(adata.n_obs),
        "n_vars": int(adata.n_vars),
        "sort_cols": sort_cols,
        "obsm_keys": obsm_keys,
        "first_sorted_obs": adata.obs.iloc[order[:10]][sort_cols].astype(str).to_dict("records"),
    }
    log(json.dumps(summary, indent=2))
    if args.dry_run:
        adata.file.close()
        return

    tmp_out = out.with_suffix(out.suffix + ".partial")
    if tmp_out.exists():
        tmp_out.unlink()

    with h5py.File(inp, "r") as src, h5py.File(tmp_out, "w") as dst:
        copy_attrs(src, dst)
        dst.attrs["encoding-type"] = src.attrs.get("encoding-type", "anndata")
        dst.attrs["encoding-version"] = src.attrs.get("encoding-version", "0.1.0")

        log("writing obs/var/uns metadata")
        write_elem(dst, "obs", adata.obs.iloc[order].copy())
        write_elem(dst, "var", adata.var.copy())
        write_elem(dst, "uns", adata.uns.copy())
        if adata.raw is not None:
            raise NotImplementedError("raw is present; highmem sorter intentionally refuses raw to avoid row-order corruption")

        if "X" not in src or not isinstance(src["X"], h5py.Dataset):
            raise NotImplementedError("highmem dense sorter requires dense dataset X")
        write_dense_reordered(src["X"], dst, "X", order, args.write_row_chunk)

        out_obsm = dst.create_group("obsm")
        if "obsm" in src:
            copy_attrs(src["obsm"], out_obsm)
        else:
            out_obsm.attrs["encoding-type"] = "dict"
            out_obsm.attrs["encoding-version"] = "0.1.0"
        for key in obsm_keys:
            src_path = f"obsm/{key}"
            if src_path not in src:
                log(f"skip missing obsm key: {key}")
                continue
            if args.link_obsm_to_x_if_source_linked and src[src_path].id == src["X"].id:
                log(f"linking obsm/{key} -> /X because source uses the same HDF5 object")
                out_obsm[key] = dst["X"]
                continue
            write_dense_reordered(src[src_path], out_obsm, key, order, args.write_row_chunk)

        # Preserve empty standard groups if present. Non-empty layers/varm/obsp are intentionally not supported here.
        for group in ("layers", "obsp", "varm", "varp", "obsm"):
            if group == "obsm":
                continue
            copy_optional_empty_group(src, dst, group)

    adata.file.close()
    shutil.move(str(tmp_out), str(out))
    summary["completed_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    summary_path = out.with_suffix(".sort_summary.json")
    with summary_path.open("w") as f:
        json.dump(summary, f, indent=2)
    log(f"done output={out}")
    log(f"summary={summary_path}")


if __name__ == "__main__":
    main()
