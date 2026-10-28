#!/usr/bin/env python3
"""Shared deterministic hurdle and monotonic positive-value mapping helpers."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse as sp

from apply_sle_conservative_hurdle_mapping import deterministic_uniform


def thin_dense(
    values: np.ndarray,
    source_rows: np.ndarray,
    keep_probability: np.ndarray,
    seed: int,
) -> np.ndarray:
    result = np.asarray(values, dtype=np.float32).copy()
    for row in range(len(result)):
        positive = np.flatnonzero(result[row] > 0)
        if len(positive) == 0:
            continue
        uniforms = deterministic_uniform(
            np.full(len(positive), source_rows[row], dtype=np.int64), positive, seed
        )
        result[row, positive[uniforms >= keep_probability[positive]]] = 0
    return result


def fit_positive_quantile_knots(
    sle_values: np.ndarray,
    parse_values: np.ndarray,
    quantiles: np.ndarray,
    observed: np.ndarray,
    min_positive_cells: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n_genes = sle_values.shape[1]
    source = np.full((n_genes, len(quantiles)), np.nan, dtype=np.float32)
    target = np.full_like(source, np.nan)
    valid = np.zeros(n_genes, dtype=bool)
    for gene in np.flatnonzero(observed):
        left = sle_values[:, gene]
        right = parse_values[:, gene]
        left = left[left > 0]
        right = right[right > 0]
        if len(left) < min_positive_cells or len(right) < min_positive_cells:
            continue
        x = np.quantile(left, quantiles).astype(np.float32)
        y = np.quantile(right, quantiles).astype(np.float32)
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            continue
        if x[-1] <= x[0] or y[-1] <= 0:
            continue
        # Non-decreasing knots preserve order; duplicate source knots are handled by interpolation.
        source[gene] = np.maximum.accumulate(x)
        target[gene] = np.maximum.accumulate(np.maximum(y, np.finfo(np.float32).tiny))
        valid[gene] = True
    return source, target, valid


def _unique_knots(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    unique_x, inverse = np.unique(x, return_inverse=True)
    unique_y = np.zeros(len(unique_x), dtype=np.float32)
    for idx in range(len(unique_x)):
        unique_y[idx] = np.max(y[inverse == idx])
    return unique_x, np.maximum.accumulate(unique_y)


def map_positive_dense(
    values: np.ndarray,
    source_knots: np.ndarray,
    target_knots: np.ndarray,
    valid_genes: np.ndarray,
    strength: float,
) -> tuple[np.ndarray, dict[str, float]]:
    result = np.asarray(values, dtype=np.float32).copy()
    n_positive = 0
    n_saturated = 0
    n_changed = 0
    for gene in np.flatnonzero(valid_genes):
        rows = np.flatnonzero(result[:, gene] > 0)
        if len(rows) == 0:
            continue
        x, y = _unique_knots(source_knots[gene], target_knots[gene])
        if len(x) < 2:
            continue
        original = result[rows, gene]
        mapped = np.interp(original, x, y, left=y[0], right=y[-1]).astype(np.float32)
        blended = original + np.float32(strength) * (mapped - original)
        blended = np.maximum(blended, np.finfo(np.float32).tiny)
        result[rows, gene] = blended
        n_positive += len(rows)
        n_saturated += int(np.sum((original < x[0]) | (original > x[-1])))
        n_changed += int(np.sum(blended != original))
    return result, {
        "n_mapped_positive_values": int(n_positive),
        "n_changed_positive_values": int(n_changed),
        "saturation_fraction": float(n_saturated / max(n_positive, 1)),
    }


def map_positive_csr_by_stratum(
    matrix: sp.csr_matrix,
    obs: pd.DataFrame,
    lookup: dict[tuple[str, str], tuple[np.ndarray, np.ndarray, np.ndarray, float]],
    cohort_col: str,
    celltype_col: str,
) -> tuple[sp.csr_matrix, pd.DataFrame]:
    result = matrix.copy().tocsr()
    cohorts = obs[cohort_col].astype(str).to_numpy()
    cell_types = obs[celltype_col].astype(str).to_numpy()
    audits: list[dict] = []
    for key, parameters in lookup.items():
        rows = np.flatnonzero((cohorts == key[0]) & (cell_types == key[1]))
        if len(rows) == 0:
            continue
        source, target, valid, strength = parameters
        block = result[rows].tocsc()
        n_positive = n_saturated = n_changed = 0
        for gene in np.flatnonzero(valid):
            start, end = block.indptr[gene], block.indptr[gene + 1]
            if start == end:
                continue
            x, y = _unique_knots(source[gene], target[gene])
            if len(x) < 2:
                continue
            original = block.data[start:end].copy()
            mapped = np.interp(original, x, y, left=y[0], right=y[-1]).astype(np.float32)
            blended = original + np.float32(strength) * (mapped - original)
            blended = np.maximum(blended, np.finfo(np.float32).tiny)
            block.data[start:end] = blended
            n_positive += len(original)
            n_saturated += int(np.sum((original < x[0]) | (original > x[-1])))
            n_changed += int(np.sum(blended != original))
        result[rows] = block.tocsr()
        audits.append({
            "processing_cohort": key[0], "cell_type": key[1],
            "n_rows": len(rows), "n_quantile_mapped_genes": int(valid.sum()),
            "mapping_strength": strength,
            "n_mapped_positive_values": n_positive,
            "n_changed_positive_values": n_changed,
            "saturation_fraction": n_saturated / max(n_positive, 1),
        })
    return result, pd.DataFrame(audits)
