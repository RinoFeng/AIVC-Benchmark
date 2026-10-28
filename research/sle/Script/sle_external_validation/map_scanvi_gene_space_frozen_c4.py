#!/usr/bin/env python3
"""Fit an scArches adapter on C1-C3 Healthy and evaluate frozen C4 Healthy."""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scvi
import torch
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score, silhouette_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.neighbors import NearestNeighbors
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--query-adata", type=Path, required=True)
    parser.add_argument("--reference-model", type=Path, required=True)
    parser.add_argument("--reference-latent", type=Path, required=True)
    parser.add_argument("--reference-metadata", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--epochs", type=int, default=30)
    parser.add_argument("--learning-rate", type=float, default=1e-4)
    parser.add_argument("--batch-size", type=int, default=512)
    parser.add_argument("--qc-cap-per-celltype", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--accelerator", choices=("auto", "gpu", "cpu"), default="auto")
    parser.add_argument("--devices", default="1")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def balanced_indices(left: pd.DataFrame, right: pd.DataFrame, cap: int, seed: int):
    left_parts, right_parts = [], []
    for number, cell_type in enumerate(sorted(set(left.cell_type) & set(right.cell_type))):
        a = np.flatnonzero(left.cell_type.eq(cell_type).to_numpy())
        b = np.flatnonzero(right.cell_type.eq(cell_type).to_numpy())
        take = min(len(a), len(b), cap)
        rng = np.random.default_rng(seed + number * 7919)
        left_parts.append(rng.choice(a, take, replace=False))
        right_parts.append(rng.choice(b, take, replace=False))
    return np.concatenate(left_parts), np.concatenate(right_parts)


def majority_vote(labels: np.ndarray, neighbors: np.ndarray) -> np.ndarray:
    return np.asarray([Counter(labels[row]).most_common(1)[0][0] for row in neighbors])


def metrics(ref_x, ref_obs, query_x, query_obs, cap: int, seed: int) -> dict[str, float]:
    r_idx, q_idx = balanced_indices(ref_obs, query_obs, cap, seed)
    rx, qx = np.asarray(ref_x[r_idx]), np.asarray(query_x[q_idx])
    ro, qo = ref_obs.iloc[r_idx].reset_index(drop=True), query_obs.iloc[q_idx].reset_index(drop=True)
    x = np.vstack([rx, qx])
    y = np.r_[np.zeros(len(rx), dtype=int), np.ones(len(qx), dtype=int)]
    groups = np.r_["Parse_" + ro.donor.astype(str), "SLE_" + qo.donor.astype(str)]
    cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    aucs = []
    for train, test in cv.split(x, y, groups):
        model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000, class_weight="balanced"))
        model.fit(x[train], y[train])
        aucs.append(roc_auc_score(y[test], model.predict_proba(x[test])[:, 1]))
    k = min(30, len(x) - 1)
    nn = NearestNeighbors(n_neighbors=k + 1, n_jobs=16).fit(x).kneighbors(x, return_distance=False)[:, 1:]
    domain = np.r_[np.repeat("Parse", len(rx)), np.repeat("SLE", len(qx))]
    labels = np.r_[ro.cell_type.astype(str), qo.cell_type.astype(str)]
    transfer_k = min(15, len(rx))
    transfer = NearestNeighbors(n_neighbors=transfer_k, n_jobs=16).fit(rx).kneighbors(qx, return_distance=False)
    predicted = majority_vote(ro.cell_type.astype(str).to_numpy(), transfer)
    distances, cosines = [], []
    for cell_type in sorted(set(ro.cell_type) & set(qo.cell_type)):
        a = rx[ro.cell_type.eq(cell_type)].mean(axis=0)
        b = qx[qo.cell_type.eq(cell_type)].mean(axis=0)
        distances.append(float(np.linalg.norm(a - b)))
        cosines.append(float(np.dot(a, b) / max(np.linalg.norm(a) * np.linalg.norm(b), 1e-12)))
    return {
        "n_per_domain": len(rx),
        "domain_auroc": float(np.mean(aucs)),
        "domain_auroc_sd": float(np.std(aucs, ddof=1)),
        "cross_domain_knn": float(np.mean(domain[nn] != domain[:, None])),
        "cell_type_knn_purity": float(np.mean(labels[nn] == labels[:, None])),
        "label_transfer_macro_f1": float(f1_score(qo.cell_type.astype(str), predicted, average="macro")),
        "abs_domain_silhouette": float(abs(silhouette_score(x, y, sample_size=min(10_000, len(x)), random_state=seed))),
        "median_centroid_distance": float(np.median(distances)),
        "median_centroid_cosine": float(np.median(cosines)),
    }


def encode(model, data: ad.AnnData, batch_size: int) -> np.ndarray:
    values = np.asarray(model.get_latent_representation(adata=data, batch_size=batch_size), dtype=np.float32)
    if not np.isfinite(values).all():
        raise ValueError("Non-finite latent values")
    return values


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    complete = args.outdir / "COMPLETE.json"
    if complete.exists() and not args.force:
        log(f"Reuse completed mapping: {complete}")
        return
    os.environ.setdefault("PYTHONHASHSEED", str(args.seed))
    scvi.settings.seed = args.seed
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        raise RuntimeError("GPU requested but unavailable")
    accelerator = "gpu" if args.accelerator == "auto" and torch.cuda.is_available() else args.accelerator
    devices: int | str = int(args.devices) if args.devices.isdigit() else args.devices

    full = ad.read_h5ad(args.query_adata)
    full.layers["counts"] = full.X
    # Collapse query cohorts to one unseen system category. This allows C4 to be
    # encoded after fitting only C1-C3, without registering C4 during training.
    full.obs["reference_batch"] = pd.Categorical(np.repeat("SLE_query", full.n_obs))
    fit_mask = (
        full.obs.analysis_state.astype(str).eq("Healthy")
        & full.obs["Processing_Cohort"].astype(str).str.removesuffix(".0").isin(["1", "2", "3"])
    ).to_numpy()
    c4_mask = (
        full.obs.analysis_state.astype(str).eq("Healthy")
        & full.obs["Processing_Cohort"].astype(str).str.removesuffix(".0").eq("4")
    ).to_numpy()
    fit = full[fit_mask].copy()
    log(f"Adapter fit C1-C3 Healthy={fit.n_obs:,}; frozen C4 Healthy={c4_mask.sum():,}")
    reference_arg = str(args.reference_model)
    before_path = args.outdir / "sle_latent_before.npy"
    after_path = args.outdir / "sle_latent_after.npy"
    adapted_path = args.outdir / "adapted_query_model"
    if before_path.exists() and after_path.exists() and adapted_path.is_dir() and not args.force:
        log("Reuse completed latent arrays after interrupted post-training QC")
        before = np.load(before_path, mmap_mode="r")
        after = np.load(after_path, mmap_mode="r")
    else:
        scvi.model.SCANVI.prepare_query_anndata(fit, reference_arg, inplace=True)
        model = scvi.model.SCANVI.load_query_data(
            fit, reference_arg, accelerator=accelerator, device=devices,
            unfrozen=False, freeze_dropout=True,
            freeze_expression=True, freeze_decoder_first_layer=True,
            # A shared query batch has no cohort-specific encoder movement when
            # encoder BN is frozen. Open only BN adaptation; expression and the
            # decoder input layer remain frozen to constrain biological drift.
            freeze_batchnorm_encoder=False, freeze_batchnorm_decoder=False,
            freeze_classifier=True, transfer_batch=True,
        )
        # Register the same frozen query contract on all cells, including C4 and disease.
        scvi.model.SCANVI.prepare_query_anndata(full, reference_arg, inplace=True)
        model.is_trained_ = True
        log("Encode all SLE cells before adapter fitting")
        before = encode(model, full, args.batch_size)
        model.train(
            max_epochs=args.epochs, batch_size=args.batch_size, accelerator=accelerator,
            devices=devices, early_stopping=False, check_val_every_n_epoch=1,
            plan_kwargs={"lr": args.learning_rate, "weight_decay": 0.0},
        )
        model.save(adapted_path, save_anndata=False, overwrite=True)
        log("Encode all SLE cells after C1-C3-only fitting")
        after = encode(model, full, args.batch_size)
        np.save(before_path, before)
        np.save(after_path, after)
        full.obs.to_csv(args.outdir / "sle_query_metadata.tsv.gz", sep="\t")

    ref_meta_all = pd.read_csv(args.reference_metadata, sep="\t", index_col=0)
    ref_mask = ref_meta_all.cytokine.astype(str).eq("PBS").to_numpy()
    ref_obs = ref_meta_all.loc[ref_mask].reset_index(drop=True)
    ref_latent = np.load(args.reference_latent, mmap_mode="r")[ref_mask]
    rows = []
    for cohort_group, mask in (("C1-C3_fit", fit_mask), ("C4_frozen", c4_mask)):
        query_obs = full.obs.loc[mask].reset_index(drop=True)
        for stage, latent in (("before", before[mask]), ("after", after[mask])):
            rows.append({
                "cohort_group": cohort_group, "stage": stage,
                **metrics(ref_latent, ref_obs, latent, query_obs, args.qc_cap_per_celltype, args.seed),
            })
    result = pd.DataFrame(rows)
    result.to_csv(args.outdir / "mapping_qc.tsv", sep="\t", index=False)
    movement = np.linalg.norm(np.asarray(after) - np.asarray(before), axis=1)
    movement_summary = {
        "median_latent_l2_movement": float(np.median(movement)),
        "mean_latent_l2_movement": float(np.mean(movement)),
        "max_latent_l2_movement": float(np.max(movement)),
        "fraction_cells_moved_gt_1e-4": float(np.mean(movement > 1e-4)),
    }
    c4 = result[result.cohort_group.eq("C4_frozen")].set_index("stage")
    pre, post = c4.loc["before"], c4.loc["after"]
    gate = {
        "adapter_changes_latent": bool(movement_summary["fraction_cells_moved_gt_1e-4"] >= 0.99),
        "domain_auroc_at_most_0.85": bool(post.domain_auroc <= 0.85),
        "domain_auroc_improves_by_0.05": bool(post.domain_auroc <= pre.domain_auroc - 0.05),
        "cross_domain_knn_at_least_0.01": bool(post.cross_domain_knn >= 0.01),
        "cross_domain_knn_improves": bool(post.cross_domain_knn > pre.cross_domain_knn),
        "label_transfer_f1_at_least_0.80": bool(post.label_transfer_macro_f1 >= 0.80),
        "cell_type_purity_at_least_0.85": bool(post.cell_type_knn_purity >= 0.85),
        "centroid_distance_improves": bool(post.median_centroid_distance < pre.median_centroid_distance),
    }
    payload = {
        "status": "complete", "adapter_fit": "C1-C3 Healthy only",
        "external_validation": "C4 Healthy frozen", "disease_used_for_fit": False,
        "adapter_contract": {
            "query_batch": "single shared SLE_query category",
            "freeze_expression": True,
            "freeze_decoder_first_layer": True,
            "freeze_batchnorm_encoder": False,
            "freeze_batchnorm_decoder": False,
            "freeze_classifier": True,
            "freeze_dropout": True,
            "learning_rate": args.learning_rate,
            "epochs": args.epochs,
        },
        "n_fit": int(fit_mask.sum()), "n_c4_validation": int(c4_mask.sum()),
        "latent_movement": movement_summary,
        "gate": gate, "all_mapping_gates_pass": all(gate.values()),
    }
    complete.write_text(json.dumps(payload, indent=2) + "\n")
    log(json.dumps(payload))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
