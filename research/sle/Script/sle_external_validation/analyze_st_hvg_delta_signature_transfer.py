#!/usr/bin/env python3
"""Compare Parse real, State, and baseline cytokine deltas with SLE disease signatures."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import norm, pearsonr, spearmanr


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-pseudobulk-dir", type=Path, required=True)
    parser.add_argument("--parse-signature-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--reactome-gmt", type=Path)
    parser.add_argument("--bootstrap-repeats", type=int, default=500)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def cosine(x: np.ndarray, y: np.ndarray) -> float:
    denom = np.linalg.norm(x) * np.linalg.norm(y)
    return float(np.dot(x, y) / denom) if denom > 0 else float("nan")


def correlation(x: np.ndarray, y: np.ndarray, method: str) -> float:
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    result = pearsonr(x, y) if method == "pearson" else spearmanr(x, y)
    return float(result.statistic)


def signed_recovery(x: np.ndarray, y: np.ndarray, k: int) -> float:
    k = min(k, len(x))
    xtop = set(np.argpartition(np.abs(x), -k)[-k:].tolist())
    ytop = np.argpartition(np.abs(y), -k)[-k:]
    return float(sum(idx in xtop and np.sign(x[idx]) == np.sign(y[idx]) for idx in ytop) / k)


def vector_metrics(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    return {
        "cosine": cosine(x, y),
        "pearson": correlation(x, y, "pearson"),
        "spearman": correlation(x, y, "spearman"),
        "signed_recovery_at_100": signed_recovery(x, y, 100),
        "signed_recovery_at_500": signed_recovery(x, y, 500),
        "left_norm": float(np.linalg.norm(x)),
        "right_norm": float(np.linalg.norm(y)),
    }


def load_signature(path: Path, hvg_genes: list[str]) -> tuple[np.ndarray, np.ndarray]:
    frame = pd.read_csv(path, sep="\t")
    lookup = frame.set_index("gene")
    missing = [gene for gene in hvg_genes if gene not in lookup.index]
    if missing:
        raise ValueError(f"disease signature misses {len(missing)} HVGs, e.g. {missing[:5]}")
    selected = lookup.loc[hvg_genes]
    return selected["log2fc_adjusted"].to_numpy(float), selected["observed_in_sle"].to_numpy(bool)


def read_gmt(path: Path, universe: set[str], min_genes: int = 10, max_genes: int = 500) -> dict[str, set[str]]:
    sets = {}
    for line in path.read_text(errors="replace").splitlines():
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 3:
            continue
        genes = set(fields[2:]) & universe
        if min_genes <= len(genes) <= max_genes:
            sets[fields[0]] = genes
    return sets


def rank_nes_proxy(vector: np.ndarray, genes: list[str], gene_sets: dict[str, set[str]]) -> dict[str, float]:
    """Standardized mean normal-rank score; deterministic NES-like pathway statistic."""
    order = np.argsort(np.argsort(vector))
    quantiles = (order + 0.5) / len(order)
    scores = norm.ppf(quantiles)
    lookup = dict(zip(genes, scores))
    result = {}
    for name, members in gene_sets.items():
        values = np.asarray([lookup[g] for g in members if g in lookup], dtype=float)
        if len(values) >= 10:
            result[name] = float(values.mean() * np.sqrt(len(values)))
    return result


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s %(message)s")
    args.outdir.mkdir(parents=True, exist_ok=True)
    parse_meta = pd.read_csv(args.parse_signature_dir / "parse_delta_metadata.tsv", sep="\t")
    hvg_map = pd.read_csv(args.parse_signature_dir / "hvg2000_gene_map.tsv", sep="\t").sort_values("column_index")
    hvg_genes = hvg_map["gene"].astype(str).tolist()
    parse_npz = np.load(args.parse_signature_dir / "parse_hvg2000_delta_matrices.npz")
    sources = list(parse_npz.files)
    disease_sets = {
        "c2_discovery": "c2_discovery",
        "c4_independent_replication": "c4_independent_replication",
    }
    cell_types = sorted(parse_meta["cell_type"].unique())

    disease_vectors: dict[tuple[str, str], np.ndarray] = {}
    observed_mask: np.ndarray | None = None
    for analysis_set, stem in disease_sets.items():
        for cell_type in cell_types:
            path = args.sle_pseudobulk_dir / "signatures" / f"{stem}.{cell_type.replace(' ', '_')}.tsv.gz"
            vector, observed = load_signature(path, hvg_genes)
            disease_vectors[(analysis_set, cell_type)] = vector
            observed_mask = observed if observed_mask is None else (observed_mask & observed)
    assert observed_mask is not None
    genes = [gene for gene, keep in zip(hvg_genes, observed_mask) if keep]

    rows = []
    for analysis_set in disease_sets:
        for row_idx, meta in parse_meta.iterrows():
            disease = disease_vectors[(analysis_set, meta["cell_type"])][observed_mask]
            for source in sources:
                delta = parse_npz[source][row_idx][observed_mask]
                record = {
                    "analysis_set": analysis_set,
                    "source": source,
                    "parse_donor": meta["donor"],
                    "cell_type": meta["cell_type"],
                    "cytokine": meta["cytokine"],
                    "comparison": "cytokine_vs_sle_disease",
                }
                record.update(vector_metrics(delta, disease))
                rows.append(record)
    scores = pd.DataFrame(rows)
    scores.to_csv(args.outdir / "cytokine_disease_scores_by_parse_donor.tsv", sep="\t", index=False)

    aggregate = scores.groupby(
        ["analysis_set", "source", "cell_type", "cytokine"], observed=True
    ).agg(
        cosine_mean=("cosine", "mean"), cosine_median=("cosine", "median"),
        pearson_mean=("pearson", "mean"), spearman_mean=("spearman", "mean"),
        signed_recovery_at_100_mean=("signed_recovery_at_100", "mean"),
        signed_recovery_at_500_mean=("signed_recovery_at_500", "mean"),
        n_parse_donors=("parse_donor", "nunique"),
    ).reset_index()
    aggregate["cosine_rank"] = aggregate.groupby(
        ["analysis_set", "source", "cell_type"], observed=True
    )["cosine_mean"].rank(ascending=False, method="min")
    aggregate.to_csv(args.outdir / "cytokine_ranking_by_cohort.tsv", sep="\t", index=False)

    # Parse in-domain model recovery is independent of the SLE disease vector.
    parse_rows = []
    for row_idx, meta in parse_meta.iterrows():
        real = parse_npz["parse_real"][row_idx][observed_mask]
        for source in [x for x in sources if x != "parse_real"]:
            predicted = parse_npz[source][row_idx][observed_mask]
            record = {"source": source, **meta.to_dict()}
            record.update(vector_metrics(predicted, real))
            parse_rows.append(record)
    parse_recovery = pd.DataFrame(parse_rows)
    parse_recovery.to_csv(args.outdir / "parse_in_domain_delta_recovery.tsv", sep="\t", index=False)
    parse_recovery.groupby("source", observed=True)[
        ["cosine", "pearson", "spearman", "signed_recovery_at_100", "signed_recovery_at_500"]
    ].agg(["mean", "median", "std"]).to_csv(args.outdir / "parse_in_domain_delta_recovery_summary.tsv", sep="\t")

    replication_rows = []
    for source in sources:
        for cell_type in cell_types:
            c2 = aggregate[(aggregate.analysis_set == "c2_discovery") & (aggregate.source == source) & (aggregate.cell_type == cell_type)].set_index("cytokine")
            c4 = aggregate[(aggregate.analysis_set == "c4_independent_replication") & (aggregate.source == source) & (aggregate.cell_type == cell_type)].set_index("cytokine")
            common = sorted(set(c2.index) & set(c4.index))
            replication_rows.append({
                "source": source,
                "cell_type": cell_type,
                "n_cytokines": len(common),
                "c2_c4_cosine_score_spearman": correlation(c2.loc[common, "cosine_mean"].to_numpy(), c4.loc[common, "cosine_mean"].to_numpy(), "spearman"),
                "top3_overlap": len(set(c2.nsmallest(3, "cosine_rank").index) & set(c4.nsmallest(3, "cosine_rank").index)),
                "top5_overlap": len(set(c2.nsmallest(5, "cosine_rank").index) & set(c4.nsmallest(5, "cosine_rank").index)),
                "top1_c2": str(c2["cosine_mean"].idxmax()),
                "top1_c4": str(c4["cosine_mean"].idxmax()),
            })
    replication = pd.DataFrame(replication_rows)
    replication.to_csv(args.outdir / "c2_c4_frozen_replication.tsv", sep="\t", index=False)

    # Bootstrap SLE donors with replacement. This is an unadjusted donor-resampling
    # sensitivity interval around the adjusted point estimate used for ranking.
    counts = sp.load_npz(args.sle_pseudobulk_dir / "pseudobulk_raw_counts.npz")
    pb_meta = pd.read_csv(args.sle_pseudobulk_dir / "pseudobulk_sample_metadata.tsv", sep="\t")
    full_map = pd.read_csv(args.sle_pseudobulk_dir / "gene_mapping.tsv", sep="\t").sort_values("column_index")
    full_genes = full_map["model_gene"].astype(str).tolist()
    full_lookup = {gene: idx for idx, gene in enumerate(full_genes)}
    hvg_indices = np.asarray([full_lookup[gene] for gene in hvg_genes], dtype=int)
    full_observed = full_map["observed"].to_numpy(bool)
    libraries = np.asarray(counts[:, full_observed].sum(axis=1)).ravel()
    hvg_logcpm = np.log2((counts[:, hvg_indices].toarray() + 0.5) / (libraries[:, None] + 1) * 1e6)
    overlap_donors = set((args.sle_pseudobulk_dir / "c2_c4_overlapping_managed_donors.txt").read_text().split())
    source_means = {}
    for source in sources:
        frame = []
        for (cell_type, cytokine), idx in parse_meta.groupby(["cell_type", "cytokine"], observed=True).indices.items():
            frame.append((cell_type, cytokine, parse_npz[source][np.asarray(idx)].mean(axis=0)[observed_mask]))
        source_means[source] = frame
    rng = np.random.default_rng(args.seed)
    boot_rows = []
    cohort_map = {"c2_discovery": "2.0", "c4_independent_replication": "4.0"}
    for analysis_set, cohort in cohort_map.items():
        for cell_type in cell_types:
            mask = pb_meta["Processing_Cohort"].astype(str).eq(cohort) & pb_meta["mapped_cell_type"].eq(cell_type)
            if analysis_set.startswith("c4"):
                mask &= ~(pb_meta["analysis_state"].eq("managed") & pb_meta["donor_id"].astype(str).isin(overlap_donors))
            local = pb_meta.loc[mask]
            healthy_idx = local.index[local.analysis_state.eq("healthy")].to_numpy(int)
            managed_idx = local.index[local.analysis_state.eq("managed")].to_numpy(int)
            if len(healthy_idx) == 0 or len(managed_idx) == 0:
                continue
            draws = {source: {(ct, cy): [] for ct, cy, _ in entries if ct == cell_type} for source, entries in source_means.items()}
            vector_lookup = {source: {(ct, cy): vec for ct, cy, vec in entries} for source, entries in source_means.items()}
            for _ in range(args.bootstrap_repeats):
                disease = hvg_logcpm[rng.choice(managed_idx, len(managed_idx), replace=True)].mean(axis=0) - hvg_logcpm[rng.choice(healthy_idx, len(healthy_idx), replace=True)].mean(axis=0)
                disease = disease[observed_mask]
                for source in sources:
                    for key in draws[source]:
                        draws[source][key].append(cosine(vector_lookup[source][key], disease))
            for source in sources:
                for (ct, cytokine), values in draws[source].items():
                    values = np.asarray(values, dtype=float)
                    point = aggregate[
                        aggregate.analysis_set.eq(analysis_set) & aggregate.source.eq(source)
                        & aggregate.cell_type.eq(ct) & aggregate.cytokine.eq(cytokine)
                    ]["cosine_mean"].iloc[0]
                    boot_rows.append({
                        "analysis_set": analysis_set, "source": source, "cell_type": ct, "cytokine": cytokine,
                        "adjusted_point_cosine": point, "bootstrap_unadjusted_mean": float(np.mean(values)),
                        "bootstrap_ci_low": float(np.quantile(values, 0.025)),
                        "bootstrap_ci_high": float(np.quantile(values, 0.975)),
                        "n_healthy_donors": len(healthy_idx), "n_managed_donors": len(managed_idx),
                    })
    pd.DataFrame(boot_rows).to_csv(args.outdir / "cytokine_disease_cosine_donor_bootstrap.tsv", sep="\t", index=False)

    pathway_summary = None
    if args.reactome_gmt:
        gene_sets = read_gmt(args.reactome_gmt, set(genes))
        pathway_rows = []
        for analysis_set in disease_sets:
            for cell_type in cell_types:
                disease = disease_vectors[(analysis_set, cell_type)][observed_mask]
                disease_nes = rank_nes_proxy(disease, genes, gene_sets)
                for source in sources:
                    idx = parse_meta.index[parse_meta.cell_type.eq(cell_type)].to_numpy(int)
                    for cytokine, local_idx in parse_meta.loc[idx].groupby("cytokine", observed=True).groups.items():
                        vector = parse_npz[source][np.asarray(list(local_idx))].mean(axis=0)[observed_mask]
                        cytokine_nes = rank_nes_proxy(vector, genes, gene_sets)
                        common = sorted(set(disease_nes) & set(cytokine_nes))
                        pathway_rows.append({
                            "analysis_set": analysis_set, "source": source, "cell_type": cell_type,
                            "cytokine": cytokine, "n_reactome_pathways": len(common),
                            "reactome_rank_nes_pearson": correlation(np.asarray([cytokine_nes[x] for x in common]), np.asarray([disease_nes[x] for x in common]), "pearson"),
                            "reactome_rank_nes_spearman": correlation(np.asarray([cytokine_nes[x] for x in common]), np.asarray([disease_nes[x] for x in common]), "spearman"),
                        })
        pathway_frame = pd.DataFrame(pathway_rows)
        pathway_frame.to_csv(args.outdir / "reactome_pathway_direction_scores.tsv", sep="\t", index=False)
        pathway_summary = {"n_gene_sets_after_hvg_overlap_filter": len(gene_sets), "statistic": "standardized mean normal-rank score (NES-like proxy, not permutation GSEA NES)"}

    ifn = {"IFN-alpha1", "IFN-beta", "IFN-omega"}
    check = aggregate[aggregate.cytokine.isin(ifn)].copy()
    check["top_quartile"] = check["cosine_rank"] <= np.ceil(check.groupby(["analysis_set", "source", "cell_type"], observed=True)["cosine_rank"].transform("max") * 0.25)
    check.to_csv(args.outdir / "ifn_positive_control_check.tsv", sep="\t", index=False)

    ifn_fraction = check.groupby(["analysis_set", "source"])["top_quartile"].mean()
    summary = {
        "n_observed_hvg_genes": int(observed_mask.sum()),
        "sources": sources,
        "analysis_sets": list(disease_sets),
        "n_cell_types": len(cell_types),
        "n_cytokines": int(parse_meta.cytokine.nunique()),
        "c4_replication_excludes_c2_overlapping_managed_donors": True,
        "median_c2_c4_rank_spearman_by_source": replication.groupby("source")["c2_c4_cosine_score_spearman"].median().dropna().to_dict(),
        "median_parse_in_domain_cosine_by_source": parse_recovery.groupby("source")["cosine"].median().dropna().to_dict(),
        "ifn_top_quartile_fraction": {"|".join(key): float(value) for key, value in ifn_fraction.items()},
        "reactome": pathway_summary,
        "gene_list_sha256": hashlib.sha256(("\n".join(genes) + "\n").encode()).hexdigest(),
        "interpretation_limit": "Disease-direction association is not external cytokine perturbation ground-truth accuracy.",
    }
    (args.outdir / "P0_ST_HVG_DELTA_TRANSFER_COMPLETE.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False, default=str) + "\n")
    logging.info("complete")


if __name__ == "__main__":
    main()
