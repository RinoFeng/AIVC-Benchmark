#!/usr/bin/env python3
"""Build empirical Parse fit-donor versus held-out-donor mapping and response baselines."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from scipy.stats import pearsonr
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.neighbors import NearestCentroid
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from sle_validation_utils import read_column


CELL_TYPES = ("B Naive", "CD4 Memory", "CD4 Naive", "CD14 Mono", "CD16 Mono", "NK")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit-h5ad", type=Path, required=True)
    parser.add_argument("--heldout-h5ad", type=Path, required=True)
    parser.add_argument("--processed-hvg-h5ad", type=Path, required=True)
    parser.add_argument("--sle-gene-mapping", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--n-pcs", type=int, default=30)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def load_split(path: Path, split: str) -> tuple[pd.DataFrame, np.ndarray]:
    obj = ad.read_h5ad(path, backed="r")
    try:
        obs = obj.obs[["donor", "cell_type", "cytokine", "source_row"]].copy().reset_index(drop=True)
        latent = np.asarray(obj.X, dtype=np.float32)
    finally:
        obj.file.close()
    obs["split"] = split
    obs["donor"] = obs.donor.astype(str)
    obs["cell_type"] = obs.cell_type.astype(str)
    obs["cytokine"] = obs.cytokine.astype(str)
    obs["source_row"] = obs.source_row.astype(int)
    return obs, latent


def read_common_hvg(
    path: Path, source_rows: np.ndarray, expected_meta: pd.DataFrame, sle_mapping: Path
) -> tuple[np.ndarray, list[str], dict]:
    mapping = pd.read_csv(sle_mapping, sep="\t")
    observed = set(mapping.loc[mapping.observed.astype(bool), "model_gene"].astype(str))
    with h5py.File(path, "r") as handle:
        # source_row indexes the donor/cytokine-sorted ST+SE file. Reconstruct the
        # stable sort order to address the corresponding rows in the unsorted HVG file.
        donor = read_column(handle["obs"], "donor").astype(str)
        cytokine = read_column(handle["obs"], "cytokine").astype(str)
        row_index = np.arange(len(donor), dtype=np.int64)
        donor_codes, _ = pd.Series(donor).factorize(sort=True)
        cytokine_codes, _ = pd.Series(cytokine).factorize(sort=True)
        sorted_to_original = np.lexsort((row_index, cytokine_codes, donor_codes))
        original_rows = sorted_to_original[source_rows]
        original_cell_type = read_column(handle["obs"], "cell_type")[original_rows].astype(str)
        matched = (
            (donor[original_rows] == expected_meta.donor.astype(str).to_numpy())
            & (cytokine[original_rows] == expected_meta.cytokine.astype(str).to_numpy())
            & (original_cell_type == expected_meta.cell_type.astype(str).to_numpy())
        )
        if not matched.all():
            raise ValueError(f"sorted-to-original row contract failed: match_fraction={matched.mean():.6f}")
        var = handle["var"]
        key = "_index"
        values = var[key][()]
        genes = [x.decode() if isinstance(x, bytes) else str(x) for x in values]
        columns = np.asarray([i for i, gene in enumerate(genes) if gene in observed], dtype=int)
        selected_genes = [genes[i] for i in columns]
        x = handle["X"]
        chunk_rows = int(x.chunks[0]) if x.chunks else 32768
        order = np.argsort(original_rows)
        sorted_rows = original_rows[order]
        result = np.empty((len(original_rows), len(columns)), dtype=np.float32)
        chunk_ids = np.unique(sorted_rows // chunk_rows)
        for number, chunk_id in enumerate(chunk_ids, start=1):
            start = int(chunk_id * chunk_rows)
            end = min(start + chunk_rows, x.shape[0])
            lo = np.searchsorted(sorted_rows, start)
            hi = np.searchsorted(sorted_rows, end)
            local_rows = sorted_rows[lo:hi] - start
            block = np.asarray(x[start:end, :], dtype=np.float32)
            result[order[lo:hi]] = block[local_rows][:, columns]
            if number == 1 or number % 25 == 0 or number == len(chunk_ids):
                print(f"processed HVG chunks={number}/{len(chunk_ids)}", flush=True)
    contract = {
        "n_source_rows": len(source_rows), "n_hvg_total": len(genes),
        "n_common_sle_observed_hvg": len(selected_genes), "source_chunk_rows": chunk_rows,
        "sorted_to_original_metadata_match_fraction": float(matched.mean()),
    }
    return result, selected_genes, contract


def grouped_means(x: np.ndarray, meta: pd.DataFrame) -> tuple[np.ndarray, pd.DataFrame]:
    keys = ["split", "donor", "cell_type", "cytokine"]
    codes, uniques = pd.factorize(pd.MultiIndex.from_frame(meta[keys]), sort=True)
    sums = np.zeros((len(uniques), x.shape[1]), dtype=np.float64)
    np.add.at(sums, codes, x)
    counts = np.bincount(codes, minlength=len(uniques))
    means = (sums / counts[:, None]).astype(np.float32)
    group_meta = uniques.to_frame(index=False)
    group_meta.columns = keys
    group_meta["n_cells"] = counts
    return means, group_meta


def fit_embedding(x: np.ndarray, meta: pd.DataFrame, n_pcs: int, seed: int) -> tuple[np.ndarray, dict]:
    ref = meta.split.eq("fit") & meta.cytokine.eq("PBS")
    scaler = StandardScaler().fit(x[ref])
    scaled_ref = scaler.transform(x[ref])
    pcs = min(n_pcs, scaled_ref.shape[0] - 1, scaled_ref.shape[1])
    pca = PCA(n_components=pcs, random_state=seed).fit(scaled_ref)
    z = pca.transform(scaler.transform(x)).astype(np.float32)
    return z, {"n_pcs": pcs, "explained_variance_ratio_sum": float(pca.explained_variance_ratio_.sum())}


def domain_auc(z: np.ndarray, meta: pd.DataFrame) -> float:
    means, groups = grouped_means(z, meta)
    keep = groups.cytokine.eq("PBS").to_numpy()
    x = means[keep]
    local = groups.loc[keep].reset_index(drop=True)
    y = local.split.eq("heldout").astype(int).to_numpy()
    donor = local.donor.to_numpy()
    prediction = np.full(len(local), np.nan)
    for train, test in LeaveOneGroupOut().split(x, y, donor):
        if len(np.unique(y[train])) < 2:
            continue
        model = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=5000, class_weight="balanced"))
        model.fit(x[train], y[train])
        prediction[test] = model.predict_proba(x[test])[:, 1]
    valid = np.isfinite(prediction)
    auc = roc_auc_score(y[valid], prediction[valid])
    return float(max(auc, 1 - auc))


def label_transfer(z: np.ndarray, meta: pd.DataFrame) -> dict:
    fit = meta.split.eq("fit") & meta.cytokine.eq("PBS")
    heldout = meta.split.eq("heldout") & meta.cytokine.eq("PBS")
    model = NearestCentroid().fit(z[fit], meta.loc[fit, "cell_type"])
    predicted = model.predict(z[heldout])
    true = meta.loc[heldout, "cell_type"].to_numpy()
    return {
        "cell_type_transfer_accuracy": float(np.mean(predicted == true)),
        "cell_type_transfer_macro_f1": float(f1_score(true, predicted, labels=list(CELL_TYPES), average="macro")),
    }


def donor_geometry(z: np.ndarray, meta: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    means, groups = grouped_means(z, meta)
    groups = groups.assign(row=np.arange(len(groups)))
    rows = []
    for cell_type in CELL_TYPES:
        record = {"cell_type": cell_type}
        distances = {}
        for split in ("fit", "heldout"):
            idx = groups.loc[
                groups.split.eq(split) & groups.cytokine.eq("PBS") & groups.cell_type.eq(cell_type), "row"
            ].to_numpy(int)
            distances[split] = float(np.median(pdist(means[idx]))) if len(idx) > 1 else np.nan
            record[f"{split}_within_donor_distance_median"] = distances[split]
        record["heldout_to_fit_distance_ratio"] = distances["heldout"] / (distances["fit"] + 1e-12)
        rows.append(record)
    frame = pd.DataFrame(rows)
    summary = {
        "donor_distance_ratio_median": float(frame.heldout_to_fit_distance_ratio.median()),
        "donor_distance_ratio_min": float(frame.heldout_to_fit_distance_ratio.min()),
        "donor_distance_ratio_max": float(frame.heldout_to_fit_distance_ratio.max()),
    }
    return frame, summary


def donor_geometry_repeatability(
    z: np.ndarray, meta: pd.DataFrame, seed: int, repeats: int = 200
) -> tuple[pd.DataFrame, dict]:
    """Estimate donor-distance preservation expected from cell resampling alone."""
    rng = np.random.default_rng(seed)
    records = []
    for cell_type in CELL_TYPES:
        local = meta.split.eq("heldout") & meta.cytokine.eq("PBS") & meta.cell_type.eq(cell_type)
        donors = sorted(meta.loc[local, "donor"].unique())
        donor_rows = {
            donor: np.flatnonzero(local.to_numpy() & meta.donor.eq(donor).to_numpy())
            for donor in donors
        }
        donor_rows = {donor: rows for donor, rows in donor_rows.items() if len(rows) >= 2}
        if len(donor_rows) < 3:
            continue
        for repeat in range(repeats):
            left, right = [], []
            for donor in sorted(donor_rows):
                rows = rng.permutation(donor_rows[donor])
                midpoint = len(rows) // 2
                left.append(z[rows[:midpoint]].mean(axis=0))
                right.append(z[rows[midpoint:]].mean(axis=0))
            left_distance, right_distance = pdist(np.stack(left)), pdist(np.stack(right))
            correlation = safe_corr(left_distance, right_distance)
            records.append({"cell_type": cell_type, "repeat": repeat, "donor_distance_correlation": correlation})
    frame = pd.DataFrame(records)
    return frame, {
        "donor_distance_preservation_p05": float(frame.donor_distance_correlation.quantile(0.05)),
        "donor_distance_preservation_median": float(frame.donor_distance_correlation.median()),
    }


def safe_corr(a: np.ndarray, b: np.ndarray) -> float:
    if np.std(a) == 0 or np.std(b) == 0:
        return np.nan
    return float(pearsonr(a, b).statistic)


def response_reproducibility(x: np.ndarray, meta: pd.DataFrame, top_k: int = 100) -> pd.DataFrame:
    means, groups = grouped_means(x, meta)
    groups = groups.assign(row=np.arange(len(groups)))
    rows = []
    cytokines = sorted(set(groups.cytokine) - {"PBS"})
    for cell_type in CELL_TYPES:
        split_delta = {}
        for split in ("fit", "heldout"):
            base_idx = groups.loc[
                groups.split.eq(split) & groups.cell_type.eq(cell_type) & groups.cytokine.eq("PBS"), "row"
            ].to_numpy(int)
            base = means[base_idx].mean(axis=0)
            for cytokine in cytokines:
                idx = groups.loc[
                    groups.split.eq(split) & groups.cell_type.eq(cell_type) & groups.cytokine.eq(cytokine), "row"
                ].to_numpy(int)
                if len(idx):
                    split_delta[(split, cytokine)] = means[idx].mean(axis=0) - base
        for cytokine in cytokines:
            if ("fit", cytokine) not in split_delta or ("heldout", cytokine) not in split_delta:
                continue
            left, right = split_delta[("fit", cytokine)], split_delta[("heldout", cytokine)]
            cosine = float(left @ right / (np.linalg.norm(left) * np.linalg.norm(right) + 1e-12))
            k = min(top_k, len(left))
            top = np.argpartition(np.abs(left), -k)[-k:]
            signed = float(np.mean(np.sign(left[top]) == np.sign(right[top])))
            norm_ratio = float(np.linalg.norm(right) / (np.linalg.norm(left) + 1e-12))
            rows.append({
                "cell_type": cell_type, "cytokine": cytokine,
                "pearson_delta": safe_corr(left, right), "cosine_delta": cosine,
                "signed_agreement_fit_top100": signed, "norm_ratio_heldout_over_fit": norm_ratio,
                "fit_delta_norm": float(np.linalg.norm(left)),
                "heldout_delta_norm": float(np.linalg.norm(right)),
                "abs_log2_norm_ratio": abs(np.log2(norm_ratio + 1e-12)),
            })
    return pd.DataFrame(rows)


def summarize_representation(name: str, x: np.ndarray, meta: pd.DataFrame, n_pcs: int, seed: int, outdir: Path) -> dict:
    z, pca_info = fit_embedding(x, meta, n_pcs, seed)
    transfer = label_transfer(z, meta)
    geometry, geometry_summary = donor_geometry(z, meta)
    geometry_repeatability, preservation_summary = donor_geometry_repeatability(z, meta, seed)
    response = response_reproducibility(x, meta)
    geometry.insert(0, "representation", name)
    response.insert(0, "representation", name)
    geometry.to_csv(outdir / f"{name}.donor_geometry.tsv", sep="\t", index=False)
    geometry_repeatability.to_csv(
        outdir / f"{name}.donor_geometry_repeatability.tsv", sep="\t", index=False
    )
    response.to_csv(outdir / f"{name}.response_reproducibility.tsv", sep="\t", index=False)
    rank_correlations = []
    for _, frame in response.groupby("cell_type", observed=True):
        if len(frame) >= 3:
            rank_correlations.append(
                float(spearmanr(frame.fit_delta_norm, frame.heldout_delta_norm).statistic)
            )
    result = {
        "representation": name,
        "domain_auc_fit_vs_heldout": domain_auc(z, meta),
        **transfer, **geometry_summary, **preservation_summary, **pca_info,
        "n_response_contexts": len(response),
        "response_cosine_p05": float(response.cosine_delta.quantile(0.05)),
        "response_cosine_median": float(response.cosine_delta.median()),
        "response_pearson_p05": float(response.pearson_delta.quantile(0.05)),
        "response_signed_top100_p05": float(response.signed_agreement_fit_top100.quantile(0.05)),
        "response_abs_log2_norm_ratio_p95": float(response.abs_log2_norm_ratio.quantile(0.95)),
        "response_rank_stability_proxy_p05": float(np.nanquantile(rank_correlations, 0.05)),
    }
    return result


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    fit_obs, fit_latent = load_split(args.fit_h5ad, "fit")
    heldout_obs, heldout_latent = load_split(args.heldout_h5ad, "heldout")
    meta = pd.concat([fit_obs, heldout_obs], ignore_index=True)
    latent = np.vstack([fit_latent, heldout_latent])
    hvg, genes, read_contract = read_common_hvg(
        args.processed_hvg_h5ad, meta.source_row.to_numpy(int), meta, args.sle_gene_mapping
    )

    summaries = [
        summarize_representation("ST_HVG_common1840", hvg, meta, args.n_pcs, args.seed, args.outdir),
        summarize_representation("ST_SE_X_state2058", latent, meta, args.n_pcs, args.seed, args.outdir),
    ]
    pd.DataFrame(summaries).to_csv(args.outdir / "parse_internal_reference_baseline.tsv", sep="\t", index=False)
    thresholds = []
    for item in summaries:
        thresholds.append({
            "representation": item["representation"],
            "domain_auc_empirical_reference": item["domain_auc_fit_vs_heldout"],
            "minimum_cell_type_transfer_accuracy": item["cell_type_transfer_accuracy"],
            "minimum_cell_type_transfer_macro_f1": item["cell_type_transfer_macro_f1"],
            "acceptable_donor_distance_ratio_low": item["donor_distance_ratio_min"],
            "acceptable_donor_distance_ratio_high": item["donor_distance_ratio_max"],
            "minimum_donor_distance_preservation": item["donor_distance_preservation_p05"],
            "minimum_response_cosine": item["response_cosine_p05"],
            "minimum_response_pearson": item["response_pearson_p05"],
            "minimum_signed_top100": item["response_signed_top100_p05"],
            "maximum_abs_log2_response_norm_ratio": item["response_abs_log2_norm_ratio_p95"],
            "minimum_response_rank_stability_proxy": item["response_rank_stability_proxy_p05"],
            "recommended_domain_auc_upper": min(1.0, item["domain_auc_fit_vs_heldout"] + 0.05),
            "recommended_cell_type_accuracy_lower": max(0.0, item["cell_type_transfer_accuracy"] - 0.05),
            "recommended_cell_type_macro_f1_lower": max(0.0, item["cell_type_transfer_macro_f1"] - 0.05),
            "threshold_rule": "empirical descriptive bounds; calibrate adapter metrics in the same representation before pass/fail",
        })
    pd.DataFrame(thresholds).to_csv(args.outdir / "empirical_gate_reference.tsv", sep="\t", index=False)
    contract = {
        "status": "complete", "requires_old_prediction_rerun": False,
        "fit_h5ad": str(args.fit_h5ad), "heldout_h5ad": str(args.heldout_h5ad),
        "fit_donors": sorted(meta.loc[meta.split.eq("fit"), "donor"].unique()),
        "heldout_donors": sorted(meta.loc[meta.split.eq("heldout"), "donor"].unique()),
        "donor_overlap": sorted(set(meta.loc[meta.split.eq("fit"), "donor"]) & set(meta.loc[meta.split.eq("heldout"), "donor"])),
        "conditions": sorted(meta.cytokine.unique()),
        "hvg_read": read_contract,
        "common_hvg_sha256_note": f"ordered genes saved in common_hvg_genes.txt ({len(genes)} genes)",
        "interpretation": "Empirical in-domain reference, not universal clinical acceptance thresholds.",
    }
    (args.outdir / "common_hvg_genes.txt").write_text("\n".join(genes) + "\n")
    (args.outdir / "execution_contract.json").write_text(json.dumps(contract, indent=2, ensure_ascii=False) + "\n")
    print(f"complete: {args.outdir}", flush=True)


if __name__ == "__main__":
    main()
