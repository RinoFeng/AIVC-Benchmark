#!/usr/bin/env python3
"""Audit raw SE embeddings before any SLE-to-Parse latent alignment."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from scipy.stats import pearsonr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-embedding-h5ad", type=Path, required=True)
    parser.add_argument("--sle-embedding-h5ad", type=Path, required=True)
    parser.add_argument("--overlap-donors", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def dense(x) -> np.ndarray:
    return x.toarray() if hasattr(x, "toarray") else np.asarray(x)


def centroids(x: np.ndarray, obs: pd.DataFrame, columns: list[str]) -> tuple[np.ndarray, pd.DataFrame]:
    vectors = []
    rows = []
    for key, idx in obs.groupby(columns, observed=True).indices.items():
        key = key if isinstance(key, tuple) else (key,)
        vectors.append(x[np.asarray(idx)].mean(axis=0))
        rows.append(dict(zip(columns, key)))
    return np.stack(vectors), pd.DataFrame(rows)


def safe_auc(x: np.ndarray, y: np.ndarray, seed: int) -> float:
    y = np.asarray(y)
    counts = pd.Series(y).value_counts()
    if len(counts) != 2 or counts.min() < 3:
        return float("nan")
    folds = min(5, int(counts.min()))
    model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000, C=1.0, solver="liblinear"))
    cv = StratifiedKFold(folds, shuffle=True, random_state=seed)
    prediction = cross_val_predict(model, x, y, cv=cv, method="predict_proba")[:, 1]
    return float(roc_auc_score(y, prediction))


def cosine(x: np.ndarray, y: np.ndarray) -> float:
    denom = np.linalg.norm(x) * np.linalg.norm(y)
    return float(np.dot(x, y) / denom) if denom > 0 else float("nan")


def component_slices(dim: int) -> dict[str, slice]:
    if dim != 2058:
        raise ValueError(f"expected 2058-dimensional X_state, found {dim}")
    return {"full2058": slice(0, 2058), "biological2048": slice(0, 2048), "dataset10": slice(2048, 2058)}


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s %(message)s")
    args.outdir.mkdir(parents=True, exist_ok=True)
    parse = ad.read_h5ad(args.parse_embedding_h5ad)
    sle = ad.read_h5ad(args.sle_embedding_h5ad)
    parse_x = dense(parse.X).astype(np.float32, copy=False)
    if "X_state" not in sle.obsm:
        raise KeyError(f"{args.sle_embedding_h5ad} lacks obsm['X_state']")
    sle_x = np.asarray(sle.obsm["X_state"], dtype=np.float32)
    slices = component_slices(parse_x.shape[1])
    if sle_x.shape[1] != parse_x.shape[1]:
        raise ValueError(f"embedding dimension mismatch: Parse={parse_x.shape[1]}, SLE={sle_x.shape[1]}")

    parse_obs = parse.obs.copy().reset_index(drop=True)
    sle_obs = sle.obs.copy().reset_index(drop=True)
    sle_obs["donor_context"] = sle_obs["Processing_Cohort"].astype(str) + ":" + sle_obs["donor_id"].astype(str)
    parse_obs["donor_context"] = "Parse:" + parse_obs["donor"].astype(str)
    overlap = set(args.overlap_donors.read_text().split())

    parse_cent_x, parse_cent = centroids(
        parse_x, parse_obs, ["donor_context", "donor", "cell_type", "cytokine", "analysis_state"]
    )
    sle_cent_x, sle_cent = centroids(
        sle_x, sle_obs, ["donor_context", "donor_id", "Processing_Cohort", "mapped_cell_type", "analysis_state"]
    )

    domain_rows = []
    cell_types = sorted(set(parse_cent.cell_type) & set(sle_cent.mapped_cell_type))
    for cohort in sorted(sle_cent.Processing_Cohort.astype(str).unique()):
        for cell_type in cell_types:
            pidx = parse_cent.index[parse_cent.cell_type.eq(cell_type) & parse_cent.cytokine.eq("PBS")].to_numpy(int)
            sidx = sle_cent.index[
                sle_cent.mapped_cell_type.eq(cell_type)
                & sle_cent.Processing_Cohort.astype(str).eq(cohort)
                & sle_cent.analysis_state.eq("healthy")
            ].to_numpy(int)
            for component, slc in slices.items():
                x = np.vstack([parse_cent_x[pidx, slc], sle_cent_x[sidx, slc]])
                y = np.r_[np.zeros(len(pidx), dtype=int), np.ones(len(sidx), dtype=int)]
                domain_rows.append({
                    "cohort": cohort, "cell_type": cell_type, "component": component,
                    "n_parse_donors": len(pidx), "n_sle_donors": len(sidx),
                    "domain_auc": safe_auc(x, y, args.seed),
                })
    domain = pd.DataFrame(domain_rows)
    domain.to_csv(args.outdir / "domain_classification_by_celltype.tsv", sep="\t", index=False)

    # Cross-domain cell-type transfer using donor centroids and Parse-only scaling/training.
    transfer_rows = []
    for cohort in sorted(sle_cent.Processing_Cohort.astype(str).unique()):
        pidx = parse_cent.index[parse_cent.cytokine.eq("PBS") & parse_cent.cell_type.isin(cell_types)].to_numpy(int)
        sidx = sle_cent.index[
            sle_cent.Processing_Cohort.astype(str).eq(cohort)
            & sle_cent.analysis_state.eq("healthy")
            & sle_cent.mapped_cell_type.isin(cell_types)
        ].to_numpy(int)
        labels = LabelEncoder().fit(cell_types)
        y_train = labels.transform(parse_cent.loc[pidx, "cell_type"])
        y_test = labels.transform(sle_cent.loc[sidx, "mapped_cell_type"])
        for component, slc in slices.items():
            model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000, C=1.0))
            model.fit(parse_cent_x[pidx, slc], y_train)
            pred = model.predict(sle_cent_x[sidx, slc])
            transfer_rows.append({
                "cohort": cohort, "component": component, "n_parse_centroids": len(pidx),
                "n_sle_centroids": len(sidx), "celltype_accuracy_parse_to_sle": accuracy_score(y_test, pred),
                "celltype_macro_f1_parse_to_sle": f1_score(y_test, pred, average="macro"),
            })
    transfer = pd.DataFrame(transfer_rows)
    transfer.to_csv(args.outdir / "celltype_cross_domain_transfer.tsv", sep="\t", index=False)

    cohort_rows = []
    for cell_type in cell_types:
        idx = sle_cent.index[sle_cent.analysis_state.eq("healthy") & sle_cent.mapped_cell_type.eq(cell_type)].to_numpy(int)
        y_text = sle_cent.loc[idx, "Processing_Cohort"].astype(str).to_numpy()
        if len(np.unique(y_text)) != 2:
            continue
        y = (y_text == sorted(np.unique(y_text))[1]).astype(int)
        for component, slc in slices.items():
            cohort_rows.append({"cell_type": cell_type, "component": component, "cohort_auc": safe_auc(sle_cent_x[idx, slc], y, args.seed)})
    cohort_frame = pd.DataFrame(cohort_rows)
    cohort_frame.to_csv(args.outdir / "sle_processing_cohort_classification.tsv", sep="\t", index=False)

    disease_rows = []
    direction_rows = []
    disease_vectors = {}
    for cohort in sorted(sle_cent.Processing_Cohort.astype(str).unique()):
        for cell_type in cell_types:
            idx = sle_cent.index[
                sle_cent.Processing_Cohort.astype(str).eq(cohort)
                & sle_cent.mapped_cell_type.eq(cell_type)
                & sle_cent.analysis_state.isin(["healthy", "managed"])
            ].to_numpy(int)
            local = sle_cent.loc[idx]
            if cohort == "4.0":
                keep = ~(local.analysis_state.eq("managed") & local.donor_id.astype(str).isin(overlap))
                idx = idx[keep.to_numpy()]
                local = sle_cent.loc[idx]
            y = local.analysis_state.eq("managed").astype(int).to_numpy()
            for component, slc in slices.items():
                disease_rows.append({
                    "cohort": cohort, "cell_type": cell_type, "component": component,
                    "n_healthy": int((y == 0).sum()), "n_managed": int((y == 1).sum()),
                    "disease_auc": safe_auc(sle_cent_x[idx, slc], y, args.seed),
                })
                disease_vectors[(cohort, cell_type, component)] = (
                    sle_cent_x[idx[y == 1], slc].mean(axis=0) - sle_cent_x[idx[y == 0], slc].mean(axis=0)
                )
    disease = pd.DataFrame(disease_rows)
    disease.to_csv(args.outdir / "sle_disease_classification.tsv", sep="\t", index=False)
    for cell_type in cell_types:
        for component in slices:
            c2 = disease_vectors.get(("2.0", cell_type, component))
            c4 = disease_vectors.get(("4.0", cell_type, component))
            if c2 is not None and c4 is not None:
                direction_rows.append({
                    "cell_type": cell_type, "component": component,
                    "c2_c4_disease_direction_cosine": cosine(c2, c4),
                })
    pd.DataFrame(direction_rows).to_csv(args.outdir / "c2_c4_latent_disease_direction.tsv", sep="\t", index=False)

    geometry_rows = []
    for cohort in sorted(sle_cent.Processing_Cohort.astype(str).unique()):
        for cell_type in cell_types:
            idx = sle_cent.index[
                sle_cent.Processing_Cohort.astype(str).eq(cohort)
                & sle_cent.mapped_cell_type.eq(cell_type)
                & sle_cent.analysis_state.eq("healthy")
            ].to_numpy(int)
            if len(idx) < 4:
                continue
            full_dist = pdist(sle_cent_x[idx, slices["full2058"]])
            bio_dist = pdist(sle_cent_x[idx, slices["biological2048"]])
            geometry_rows.append({
                "cohort": cohort, "cell_type": cell_type, "n_donors": len(idx),
                "full_vs_biological_donor_distance_pearson": float(pearsonr(full_dist, bio_dist).statistic),
                "median_full_distance": float(np.median(full_dist)),
                "median_biological_distance": float(np.median(bio_dist)),
            })
    pd.DataFrame(geometry_rows).to_csv(args.outdir / "raw_donor_geometry.tsv", sep="\t", index=False)

    # Parse cytokine delta consistency across held-out/available donors.
    delta_rows = []
    lookup = {}
    for idx, row in parse_cent.iterrows():
        lookup[(str(row.donor), str(row.cell_type), str(row.cytokine))] = parse_cent_x[idx]
    for cell_type in cell_types:
        donors = sorted(parse_cent.loc[parse_cent.cell_type.eq(cell_type), "donor"].astype(str).unique())
        cytokines = sorted(set(parse_cent.loc[parse_cent.cell_type.eq(cell_type), "cytokine"].astype(str)) - {"PBS"})
        for cytokine in cytokines:
            for component, slc in slices.items():
                vectors = []
                for donor in donors:
                    control = lookup.get((donor, cell_type, "PBS"))
                    pert = lookup.get((donor, cell_type, cytokine))
                    if control is not None and pert is not None:
                        vectors.append((donor, pert[slc] - control[slc]))
                pair_cosines = [cosine(vectors[i][1], vectors[j][1]) for i in range(len(vectors)) for j in range(i + 1, len(vectors))]
                if pair_cosines:
                    delta_rows.append({
                        "cell_type": cell_type, "cytokine": cytokine, "component": component,
                        "n_donors": len(vectors), "median_pairwise_delta_cosine": float(np.nanmedian(pair_cosines)),
                    })
    parse_delta = pd.DataFrame(delta_rows)
    parse_delta.to_csv(args.outdir / "parse_latent_cytokine_delta_donor_consistency.tsv", sep="\t", index=False)

    raw_domain = domain[domain.component.eq("full2058")]
    raw_transfer = transfer[transfer.component.eq("full2058")]
    summary = {
        "parse_embedding_h5ad": str(args.parse_embedding_h5ad),
        "sle_embedding_h5ad": str(args.sle_embedding_h5ad),
        "embedding_contract": {"full": 2058, "biological": 2048, "dataset_component": 10},
        "n_parse_cells": int(parse.n_obs), "n_sle_cells": int(sle.n_obs),
        "median_full_domain_auc": float(raw_domain.domain_auc.median()),
        "max_full_domain_auc": float(raw_domain.domain_auc.max()),
        "median_full_celltype_macro_f1": float(raw_transfer.celltype_macro_f1_parse_to_sle.median()),
        "median_full_cohort_auc": float(cohort_frame[cohort_frame.component.eq("full2058")].cohort_auc.median()),
        "median_full_c2_c4_disease_cosine": float(pd.DataFrame(direction_rows).query("component == 'full2058'").c2_c4_disease_direction_cosine.median()),
        "median_parse_full_delta_donor_cosine": float(parse_delta[parse_delta.component.eq("full2058")].median_pairwise_delta_cosine.median()),
        "raw_se_direct_input_gate": bool(
            raw_domain.domain_auc.median() <= 0.7
            and raw_transfer.celltype_macro_f1_parse_to_sle.median() >= 0.8
        ),
        "gate_note": "The raw gate is exploratory. Domain AUROC <=0.7 and cross-domain cell-type macro-F1 >=0.8 are project thresholds, not universal standards.",
    }
    (args.outdir / "P0_RAW_SE_EMBEDDING_AUDIT_COMPLETE.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    logging.info("complete")


if __name__ == "__main__":
    main()
