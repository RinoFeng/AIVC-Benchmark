#!/usr/bin/env python3
"""Shared H5AD helpers for the SLE external-validation workflow."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import h5py
import numpy as np


def decode(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values)
    if values.dtype.kind not in "SO":
        return values.astype(str)
    return np.asarray(
        [v.decode() if isinstance(v, (bytes, np.bytes_)) else str(v) for v in values],
        dtype=object,
    )


def read_column(group: h5py.Group, name: str) -> np.ndarray:
    obj = group[name]
    if isinstance(obj, h5py.Group) and "codes" in obj and "categories" in obj:
        categories = decode(obj["categories"][...])
        codes = obj["codes"][...]
        result = np.empty(len(codes), dtype=object)
        valid = codes >= 0
        result[valid] = categories[codes[valid]]
        result[~valid] = "NA"
        return result
    return decode(obj[...])


def majority(values: np.ndarray) -> str:
    clean = [str(x) for x in values if str(x) not in {"NA", "na", "nan", ""}]
    if not clean:
        return "NA"
    return Counter(clean).most_common(1)[0][0]


def gene_symbols(handle: h5py.File, root: str = "var") -> np.ndarray:
    group = handle[root]
    for key in ("feature_name", "gene", "gene_symbol", "symbol"):
        if key in group:
            return read_column(group, key)
    index_key = group.attrs.get("_index", "_index")
    if isinstance(index_key, bytes):
        index_key = index_key.decode()
    return read_column(group, str(index_key))


def read_gene_list(path: Path) -> list[str]:
    if path.suffix.lower() in {".tsv", ".csv"}:
        delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
        import csv

        with path.open() as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            if reader.fieldnames and "gene" in reader.fieldnames:
                return [str(row["gene"]).strip() for row in reader if row["gene"].strip()]
    return [line.strip().split("\t")[-1] for line in path.read_text().splitlines() if line.strip()]


def ensure_parent(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)

