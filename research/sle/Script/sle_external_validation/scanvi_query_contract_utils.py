#!/usr/bin/env python3
"""Shared utilities for validation-only scANVI query-contract selection."""

from __future__ import annotations

import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scvi
import torch
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score
from sklearn.preprocessing import StandardScaler

from evaluate_parse_donoraware_p0 import mapping_metrics
from evaluate_parse_scanvi_response_retention import (
    build_deltas,
    build_group_means,
    geometry_rows,
    make_train_prototypes,
    retrieval_rows,
    summarize,
)


VALIDATION_FLOORS = {
    "domain_auroc_cell_diagnostic": ("max", 0.98),
    "cross_domain_knn_fraction": ("min", 0.02),
    "cell_type_knn_purity": ("min", 0.80),
    "parse_to_query_label_macro_f1": ("min", 0.80),
    "median_celltype_centroid_cosine": ("min", 0.40),
    "top5_accuracy": ("min", 0.20),
    "mrr": ("min", 0.15),
    "geometry_spearman": ("min", 0.70),
    "effect_norm_spearman": ("min", 0.75),
    "cell_type_macro_f1": ("min", 0.80),
}


def configure_full_adata(full: ad.AnnData) -> None:
    if "counts" not in full.layers:
        full.layers["counts"] = full.X
    full.obs["reference_batch"] = full.obs["donor"].astype(str)
    labels = full.obs["cell_type"].astype(str)
    full.obs["scanvi_label"] = pd.Categorical(
        labels, categories=sorted(labels.unique()) + ["Unknown"]
    )


def encode(model: object, adata: ad.AnnData, batch_size: int) -> np.ndarray:
    latent = np.asarray(
        model.get_latent_representation(adata=adata, batch_size=batch_size),
        dtype=np.float32,
    )
    if not np.isfinite(latent).all():
        raise ValueError("Non-finite query latent")
    return latent


def save_history(model: object, path: Path) -> None:
    history = getattr(model, "history", None)
    if history is None:
        return
    pieces = []
    for name, values in history.items():
        frame = pd.DataFrame(values).reset_index().rename(columns={"index": "epoch"})
        value_cols = [column for column in frame.columns if column != "epoch"]
        if len(value_cols) == 1:
            frame = frame.rename(columns={value_cols[0]: name})
        pieces.append(frame.set_index("epoch"))
    if pieces:
        pd.concat(pieces, axis=1).reset_index().to_csv(path, index=False)


def run_query_contract(
    full: ad.AnnData,
    donor: str,
    reference_model: Path,
    config: dict[str, object],
    batch_size: int,
    accelerator: str,
    devices: int | str,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, object, float]:
    scvi.settings.seed = seed
    donor_rows = np.flatnonzero(full.obs["donor"].astype(str).eq(donor).to_numpy())
    if not len(donor_rows):
        raise ValueError(f"Donor absent: {donor}")
    donor_full = full[donor_rows].copy()
    donor_full.obs["reference_batch"] = pd.Categorical(donor_full.obs["donor"].astype(str))
    labels = full.obs["cell_type"].astype(str)
    donor_labels = donor_full.obs["cell_type"].astype(str)
    donor_full.obs["scanvi_label"] = pd.Categorical(
        donor_labels, categories=sorted(labels.unique()) + ["Unknown"]
    )
    control = str(config.get("control", "PBS"))
    control_mask = donor_full.obs["cytokine"].astype(str).eq(control).to_numpy()
    query_control = donor_full[control_mask].copy()
    if query_control.n_obs == 0:
        raise ValueError(f"No {control} cells for {donor}")

    reference_arg = str(reference_model)
    scvi.model.SCANVI.prepare_query_anndata(query_control, reference_arg, inplace=True)
    model = scvi.model.SCANVI.load_query_data(
        query_control,
        reference_arg,
        accelerator=accelerator,
        device=devices,
        unfrozen=False,
        freeze_dropout=bool(config.get("freeze_dropout", True)),
        freeze_expression=True,
        freeze_decoder_first_layer=True,
        freeze_batchnorm_encoder=bool(config["freeze_batchnorm_encoder"]),
        freeze_batchnorm_decoder=bool(config.get("freeze_batchnorm_decoder", False)),
        freeze_classifier=True,
        transfer_batch=True,
    )
    model.is_trained_ = True
    started = time.time()
    before = encode(model, donor_full, batch_size)
    epochs = int(config["epochs"])
    if epochs > 0:
        model.train(
            max_epochs=epochs,
            batch_size=batch_size,
            accelerator=accelerator,
            devices=devices,
            early_stopping=False,
            check_val_every_n_epoch=1,
            plan_kwargs={
                "lr": float(config["learning_rate"]),
                "weight_decay": 0.0,
            },
        )
        after = encode(model, donor_full, batch_size)
    else:
        after = before.copy()
    return donor_rows, before, after, model, time.time() - started


def build_evaluation_subset(
    full: ad.AnnData,
    train_rows: np.ndarray,
    query_rows: np.ndarray,
    train_latent: np.ndarray,
    query_latent: np.ndarray,
) -> tuple[ad.AnnData, pd.DataFrame, np.ndarray]:
    rows = np.concatenate([train_rows, query_rows])
    subset = full[rows].copy()
    obs = subset.obs[["split", "donor", "cell_type", "cytokine"]].astype(str).reset_index(drop=True)
    latent = np.vstack([train_latent, query_latent]).astype(np.float32, copy=False)
    if subset.n_obs != len(latent):
        raise ValueError("Evaluation subset/latent length mismatch")
    return subset, obs, latent


def build_gene_response(
    subset: ad.AnnData,
    obs: pd.DataFrame,
    control: str,
    min_group_cells: int,
) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    counts = sparse.csr_matrix(
        subset.layers["counts"] if "counts" in subset.layers else subset.X
    ).astype(np.float32)
    library = np.asarray(counts.sum(axis=1)).ravel()
    scale = np.divide(10_000.0, library, out=np.zeros_like(library), where=library > 0)
    norm = counts.multiply(scale[:, None]).tocsr()
    norm.data = np.log1p(norm.data)
    groups, means = build_group_means(norm, obs)
    delta_meta, gene_delta = build_deltas(groups, means, control, min_group_cells)
    return groups, delta_meta, gene_delta


def response_metrics(
    latent: np.ndarray,
    obs: pd.DataFrame,
    groups: pd.DataFrame,
    delta_meta: pd.DataFrame,
    gene_delta: np.ndarray,
    representation: str,
    control: str,
    min_group_cells: int,
    seed: int,
) -> dict[str, object]:
    latent_groups, latent_means = build_group_means(latent, obs)
    if not latent_groups.equals(groups):
        raise RuntimeError("Group order mismatch")
    latent_meta, latent_delta = build_deltas(
        latent_groups, latent_means, control, min_group_cells
    )
    if not latent_meta.equals(delta_meta):
        raise RuntimeError("Delta metadata mismatch")
    prototypes = make_train_prototypes(delta_meta, latent_delta)
    retrieval = retrieval_rows(delta_meta, latent_delta, prototypes, representation)
    geometry = geometry_rows(delta_meta, gene_delta, latent_delta, representation)
    rng = np.random.default_rng(seed)
    train_idx = np.flatnonzero(obs["split"].eq("train").to_numpy())
    if len(train_idx) > 50_000:
        train_idx = rng.choice(train_idx, 50_000, replace=False)
    scaler = StandardScaler().fit(latent[train_idx])
    classifier_model = LogisticRegression(max_iter=500, class_weight="balanced")
    classifier_model.fit(scaler.transform(latent[train_idx]), obs.iloc[train_idx]["cell_type"])
    classifier_rows = []
    for split in sorted(set(obs["split"]) - {"train"}):
        idx = np.flatnonzero(obs["split"].eq(split).to_numpy())
        if len(idx) > 50_000:
            idx = rng.choice(idx, 50_000, replace=False)
        truth = obs.iloc[idx]["cell_type"].to_numpy()
        pred = classifier_model.predict(scaler.transform(latent[idx]))
        classifier_rows.append({
            "representation": representation,
            "split": split,
            "cell_type_accuracy": accuracy_score(truth, pred),
            "cell_type_macro_f1": f1_score(truth, pred, average="macro"),
            "n_classifier_test": len(idx),
        })
    classifier = pd.DataFrame(classifier_rows)
    summary = summarize(retrieval, geometry, classifier)
    query_rows = summary.loc[summary["split"].ne("train")]
    if len(query_rows) != 1:
        raise RuntimeError(f"Expected one held-out split, found {len(query_rows)}")
    return query_rows.iloc[0].to_dict()


def evaluate_contract(
    subset: ad.AnnData,
    obs: pd.DataFrame,
    latent: np.ndarray,
    donor: str,
    branch: str,
    groups: pd.DataFrame,
    delta_meta: pd.DataFrame,
    gene_delta: np.ndarray,
    control: str,
    min_group_cells: int,
    seed: int,
) -> dict[str, object]:
    mapping = mapping_metrics(latent, obs, donor, "after", branch, control, 500, seed)
    response = response_metrics(
        latent, obs, groups, delta_meta, gene_delta, branch,
        control, min_group_cells, seed,
    )
    return {**mapping, **response}


def validation_checks(row: dict[str, object]) -> dict[str, bool]:
    checks = {}
    for metric, (direction, threshold) in VALIDATION_FLOORS.items():
        value = float(row[metric])
        checks[metric] = value <= threshold if direction == "max" else value >= threshold
    return checks


def response_score(row: dict[str, object]) -> float:
    return float(
        0.25 * float(row["top1_accuracy"])
        + 0.15 * float(row["top5_accuracy"])
        + 0.15 * float(row["mrr"])
        + 0.20 * max(float(row["geometry_spearman"]), 0.0)
        + 0.15 * max(float(row["effect_norm_spearman"]), 0.0)
        + 0.10 * ((np.clip(float(row["correct_cosine"]), -1, 1) + 1) / 2)
    )


def clear_model(model: object) -> None:
    del model
    if torch.cuda.is_available():
        torch.cuda.empty_cache()


def markdown_table(frame: pd.DataFrame) -> str:
    view = frame.copy()
    for column in view.select_dtypes(include="number").columns:
        view[column] = view[column].map(
            lambda value: "NA" if pd.isna(value) else f"{value:.4f}"
        )
    values = view.astype(object).where(pd.notna(view), "NA").astype(str)
    values = values.apply(lambda column: column.str.replace("|", "\\|", regex=False))
    header = "| " + " | ".join(values.columns) + " |"
    separator = "| " + " | ".join(["---"] * len(values.columns)) + " |"
    body = ["| " + " | ".join(row) + " |" for row in values.to_numpy().tolist()]
    return "\n".join([header, separator, *body])
