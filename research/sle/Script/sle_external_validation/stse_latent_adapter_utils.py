#!/usr/bin/env python3
"""Numpy transforms shared by ST+SE external latent adapters."""

from __future__ import annotations

from pathlib import Path

import numpy as np


def load_adapter(path: Path) -> dict[str, np.ndarray]:
    archive = np.load(path, allow_pickle=False)
    return {key: archive[key] for key in archive.files}


def apply_adapter(values: np.ndarray, cell_types: np.ndarray, adapter: dict) -> np.ndarray:
    values = np.asarray(values, dtype=np.float32)
    output = values.copy()
    method = str(adapter["method"])
    cell_types = np.asarray(cell_types).astype(str)
    dataset_indices = adapter.get("dataset_indices", np.asarray([], dtype=np.int64)).astype(np.int64)
    if method == "raw":
        return output
    if method == "dataset_only":
        output[:, dataset_indices] = adapter["dataset_target"].astype(np.float32)
        return output

    feature_indices = adapter["feature_indices"].astype(np.int64)
    labels = adapter["cell_type"].astype(str)
    lookup = {label: idx for idx, label in enumerate(labels)}
    strength = float(adapter["strength"])
    selected_all = values[:, feature_indices]

    if method == "diagonal":
        source_mean = adapter["source_mean"].astype(np.float32)
        target_mean = adapter["target_mean"].astype(np.float32)
        scales = adapter["scale"].astype(np.float32)
        for label in np.unique(cell_types):
            rows = np.flatnonzero(cell_types == label)
            idx = lookup[label]
            selected = selected_all[rows]
            mapped = selected + strength * (
                target_mean[idx] - source_mean[idx]
                + (selected - source_mean[idx]) * (scales[idx] - 1.0)
            )
            output[np.ix_(rows, feature_indices)] = mapped
    elif method == "residual_mlp":
        pca_mean = adapter["pca_mean"].astype(np.float32)
        components = adapter["components"].astype(np.float32)
        score_mean = adapter["score_mean"].astype(np.float32)
        score_scale = adapter["score_scale"].astype(np.float32)
        w1 = adapter["w1"].astype(np.float32)
        b1 = adapter["b1"].astype(np.float32)
        w2 = adapter["w2"].astype(np.float32)
        b2 = adapter["b2"].astype(np.float32)
        scores = (selected_all - pca_mean) @ components.T
        normalized = (scores - score_mean) / score_scale
        onehot = np.zeros((len(values), len(labels)), dtype=np.float32)
        for label in np.unique(cell_types):
            onehot[cell_types == label, lookup[label]] = 1.0
        network_input = np.concatenate([normalized, onehot], axis=1)
        hidden = np.tanh(network_input @ w1 + b1)
        delta = np.tanh(hidden @ w2 + b2) * adapter["delta_scale"].astype(np.float32)
        mapped_scores = scores + strength * delta
        mapped = selected_all + (mapped_scores - scores) @ components
        output[:, feature_indices] = mapped
    else:
        raise ValueError(f"unsupported ST+SE latent adapter method: {method}")

    if len(dataset_indices):
        output[:, dataset_indices] = adapter["dataset_target"].astype(np.float32)
    return output


def inverse_adapter(
    mapped_values: np.ndarray,
    cell_types: np.ndarray,
    adapter: dict,
    iterations: int = 80,
) -> np.ndarray:
    """Invert an adapter exactly when possible and by fixed point for residual MLP."""
    mapped_values = np.asarray(mapped_values, dtype=np.float32)
    cell_types = np.asarray(cell_types).astype(str)
    method = str(adapter["method"])
    if method == "raw":
        return mapped_values.copy()
    if method == "dataset_only":
        return mapped_values.copy()
    if method == "diagonal":
        output = mapped_values.copy()
        feature_indices = adapter["feature_indices"].astype(np.int64)
        labels = adapter["cell_type"].astype(str)
        lookup = {label: idx for idx, label in enumerate(labels)}
        strength = float(adapter["strength"])
        source_mean = adapter["source_mean"].astype(np.float32)
        target_mean = adapter["target_mean"].astype(np.float32)
        scales = adapter["scale"].astype(np.float32)
        for label in np.unique(cell_types):
            rows = np.flatnonzero(cell_types == label)
            idx = lookup[label]
            factor = 1.0 + strength * (scales[idx] - 1.0)
            selected = mapped_values[np.ix_(rows, feature_indices)]
            original = source_mean[idx] + (
                selected - source_mean[idx] - strength * (target_mean[idx] - source_mean[idx])
            ) / factor
            output[np.ix_(rows, feature_indices)] = original
        return output
    if method == "residual_mlp":
        estimate = mapped_values.copy()
        for _ in range(iterations):
            forward = apply_adapter(estimate, cell_types, adapter)
            estimate += mapped_values - forward
        return estimate
    raise ValueError(f"unsupported ST+SE latent adapter method: {method}")
