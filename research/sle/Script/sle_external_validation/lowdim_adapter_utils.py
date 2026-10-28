#!/usr/bin/env python3
"""Shared deterministic transforms for healthy-control low-dimensional adapters."""

from __future__ import annotations

from pathlib import Path

import numpy as np


def matrix_sqrt(matrix: np.ndarray, inverse: bool, ridge: float = 1e-3) -> np.ndarray:
    values, vectors = np.linalg.eigh((matrix + matrix.T) * 0.5)
    values = np.maximum(values, ridge)
    power = -0.5 if inverse else 0.5
    return (vectors * np.power(values, power)) @ vectors.T


def coral_matrix(source: np.ndarray, target: np.ndarray, shrinkage: float) -> np.ndarray:
    dim = source.shape[1]
    if len(source) < 3 or len(target) < 3:
        return np.eye(dim, dtype=np.float32)
    source_cov = np.cov(source, rowvar=False)
    target_cov = np.cov(target, rowvar=False)
    source_scale = max(float(np.trace(source_cov) / dim), 1e-4)
    target_scale = max(float(np.trace(target_cov) / dim), 1e-4)
    source_cov = (1.0 - shrinkage) * source_cov + shrinkage * source_scale * np.eye(dim)
    target_cov = (1.0 - shrinkage) * target_cov + shrinkage * target_scale * np.eye(dim)
    return (matrix_sqrt(source_cov, True) @ matrix_sqrt(target_cov, False)).astype(np.float32)


def load_adapter(path: Path) -> dict:
    archive = np.load(path, allow_pickle=False)
    return {key: archive[key] for key in archive.files}


def transform_values(
    values: np.ndarray,
    cell_types: np.ndarray,
    adapter: dict,
    *,
    clip: bool | None = None,
) -> tuple[np.ndarray, list[dict]]:
    values = np.asarray(values, dtype=np.float32)
    output = values.copy()
    feature_indices = adapter["feature_indices"].astype(np.int64)
    pca_mean = adapter["pca_mean"].astype(np.float32)
    components = adapter["components"].astype(np.float32)
    n_components = int(adapter["n_components"])
    components = components[:n_components]
    strength = float(adapter["strength"])
    source_means = adapter["source_mean_scores"].astype(np.float32)
    target_means = adapter["target_mean_scores"].astype(np.float32)
    transforms = adapter["score_transform"].astype(np.float32)
    lookup = {str(value): idx for idx, value in enumerate(adapter["cell_type"].astype(str))}
    use_clip = bool(adapter["clip_output"]) if clip is None else clip
    clip_min = float(adapter["clip_min"])
    clip_max = float(adapter["clip_max"])
    audit = []
    cell_types = np.asarray(cell_types).astype(str)
    for cell_type in sorted(np.unique(cell_types)):
        if cell_type not in lookup:
            raise KeyError(f"adapter has no parameters for cell type {cell_type!r}")
        rows = np.flatnonzero(cell_types == cell_type)
        idx = lookup[cell_type]
        selected = values[np.ix_(rows, feature_indices)]
        scores = (selected - pca_mean) @ components.T
        centered = scores - source_means[idx, :n_components]
        mapped_scores = (
            scores
            + strength * (target_means[idx, :n_components] - source_means[idx, :n_components])
            + strength * (centered @ transforms[idx, :n_components, :n_components] - centered)
        )
        transformed = selected + (mapped_scores - scores) @ components
        before_clip = transformed.copy()
        if use_clip:
            transformed = np.clip(transformed, clip_min, clip_max)
        output[np.ix_(rows, feature_indices)] = transformed
        audit.append({
            "cell_type": cell_type,
            "n_rows": int(len(rows)),
            "fraction_values_clipped": float(np.mean(before_clip != transformed)),
            "mean_abs_change": float(np.mean(np.abs(transformed - selected))),
        })
    if "dataset_indices" in adapter and len(adapter["dataset_indices"]):
        dataset_indices = adapter["dataset_indices"].astype(np.int64)
        dataset_target = adapter["dataset_target"].astype(np.float32)
        output[:, dataset_indices] = dataset_target
    return output, audit


def inverse_transform_values(
    values: np.ndarray,
    cell_types: np.ndarray,
    adapter: dict,
) -> tuple[np.ndarray, list[dict]]:
    """Construct a source-like stress input; forward mapping should recover values."""
    values = np.asarray(values, dtype=np.float32)
    output = values.copy()
    feature_indices = adapter["feature_indices"].astype(np.int64)
    pca_mean = adapter["pca_mean"].astype(np.float32)
    components = adapter["components"].astype(np.float32)
    n_components = int(adapter["n_components"])
    components = components[:n_components]
    strength = float(adapter["strength"])
    source_means = adapter["source_mean_scores"].astype(np.float32)
    target_means = adapter["target_mean_scores"].astype(np.float32)
    transforms = adapter["score_transform"].astype(np.float32)
    lookup = {str(value): idx for idx, value in enumerate(adapter["cell_type"].astype(str))}
    audit = []
    cell_types = np.asarray(cell_types).astype(str)
    for cell_type in sorted(np.unique(cell_types)):
        rows = np.flatnonzero(cell_types == cell_type)
        idx = lookup[cell_type]
        selected = values[np.ix_(rows, feature_indices)]
        target_scores = (selected - pca_mean) @ components.T
        matrix = (1.0 - strength) * np.eye(n_components) + strength * transforms[
            idx, :n_components, :n_components
        ]
        inverse = np.linalg.pinv(matrix)
        source_scores = (
            (target_scores - strength * (target_means[idx, :n_components] - source_means[idx, :n_components])
             + strength * source_means[idx, :n_components] @ (transforms[idx, :n_components, :n_components] - np.eye(n_components)))
            @ inverse
        )
        stressed = selected + (source_scores - target_scores) @ components
        output[np.ix_(rows, feature_indices)] = stressed
        audit.append({
            "cell_type": cell_type,
            "n_rows": int(len(rows)),
            "fraction_negative_before_forward": float(np.mean(stressed < 0)),
        })
    return output, audit
