#!/usr/bin/env python3
"""Build one cohort-specific SLE disease comparison for State ST+HVG."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp

from prepare_sle_state_hvg_pilot import (
    DEFAULT_CELL_TYPES,
    DEFAULT_CYTOKINES,
    build_projection,
    choose_donors,
    donor_metadata,
    extract_normalized_rows,
    load_aliases,
    map_cell_types,
    match_healthy_donors,
    sample_rows,
)
from sle_validation_utils import gene_symbols, read_column, read_gene_list


COMPARISONS = {
    "healthy_only": ("healthy", "healthy"),
    "managed_vs_healthy": ("healthy", "managed"),
    "flare_vs_healthy": ("healthy", "flare"),
    "flare_vs_managed": ("managed", "flare"),
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-h5ad", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument(
        "--normalization-gene-reference-h5ad",
        type=Path,
        required=True,
        help=(
            "H5AD whose var names define the training-time library-size gene universe. "
            "For the current ST+HVG checkpoint this is the 18,308-gene raw SE protein-space H5AD."
        ),
    )
    parser.add_argument("--parse-cell-types", type=Path, required=True)
    parser.add_argument("--parse-cytokines", type=Path, required=True)
    parser.add_argument("--comparison", choices=sorted(COMPARISONS), required=True)
    parser.add_argument("--processing-cohort", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--cell-types", default=DEFAULT_CELL_TYPES)
    parser.add_argument("--cytokines", default=DEFAULT_CYTOKINES)
    parser.add_argument("--n-healthy-donors", type=int, default=20)
    parser.add_argument("--n-managed-donors", type=int, default=20)
    parser.add_argument("--n-flare-donors", type=int, default=19)
    parser.add_argument("--max-cells-per-donor-celltype", type=int, default=256)
    parser.add_argument("--min-cells-per-donor-celltype", type=int, default=32)
    parser.add_argument("--row-block-size", type=int, default=20000)
    parser.add_argument("--target-sum", type=float, default=10000.0)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--alias-tsv", type=Path)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def normalize_cohort(value: str) -> str:
    value = str(value)
    return value if value.endswith(".0") else f"{value}.0"


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s %(message)s")
    args.outdir.mkdir(parents=True, exist_ok=True)
    dataset_dir = args.outdir / "state_input"
    dataset_dir.mkdir(exist_ok=True)
    expected = [
        args.outdir / "reference_real.h5ad",
        dataset_dir / "train_data.h5ad",
        args.outdir / "sle_state_external.toml",
    ]
    if not args.force and all(path.exists() for path in expected):
        logging.info("outputs already exist; use --force to rebuild")
        return

    source_state, target_state = COMPARISONS[args.comparison]
    cohort = normalize_cohort(args.processing_cohort)
    model_genes = read_gene_list(args.gene_list)
    all_parse_cell_types = [x.strip() for x in args.parse_cell_types.read_text().splitlines() if x.strip()]
    all_parse_cytokines = [x.strip() for x in args.parse_cytokines.read_text().splitlines() if x.strip()]
    selected_cell_types = [x.strip() for x in args.cell_types.split(",") if x.strip()]
    selected_cytokines = [x.strip() for x in args.cytokines.split(",") if x.strip()]
    unsupported_cell_types = sorted(set(selected_cell_types) - set(all_parse_cell_types))
    unsupported_cytokines = sorted(set(selected_cytokines) - set(all_parse_cytokines))
    if unsupported_cell_types or unsupported_cytokines:
        raise ValueError(
            f"unsupported cell types={unsupported_cell_types}, cytokines={unsupported_cytokines}"
        )
    conditions = ["PBS", *[x for x in selected_cytokines if x != "PBS"]]

    with h5py.File(args.normalization_gene_reference_h5ad, "r") as norm_handle:
        normalization_genes = list(map(str, gene_symbols(norm_handle, "var")))
    if len(normalization_genes) != len(set(normalization_genes)):
        raise ValueError("normalization reference var names must be unique")
    normalization_gene_set = set(normalization_genes)
    model_genes_outside_normalization = sorted(set(model_genes) - normalization_gene_set)
    if model_genes_outside_normalization:
        raise ValueError(
            "model genes must be a subset of the normalization gene universe; "
            f"outside genes={model_genes_outside_normalization[:20]}"
        )
    normalization_gene_hash = hashlib.sha256(
        ("\n".join(normalization_genes) + "\n").encode()
    ).hexdigest()

    with h5py.File(args.sle_h5ad, "r") as handle:
        needed = [
            "donor_id", "disease", "disease_state", "Processing_Cohort", "cell_type",
            "ct_cov", "sex", "self_reported_ethnicity", "sample_uuid",
        ]
        obs = pd.DataFrame({key: read_column(handle["obs"], key) for key in needed})
        obs.index = np.arange(len(obs), dtype=np.int64)
        obs["mapped_cell_type"] = map_cell_types(
            obs["cell_type"].to_numpy(), obs["ct_cov"].to_numpy()
        )
        obs["analysis_state"] = np.where(
            obs["disease"].eq("normal"), "healthy", obs["disease_state"]
        )
        required_states = {"healthy", source_state, target_state}
        obs = obs[
            obs["Processing_Cohort"].astype(str).eq(cohort)
            & obs["mapped_cell_type"].isin(selected_cell_types)
            & obs["analysis_state"].isin(required_states)
        ].copy()
        if obs.empty:
            raise RuntimeError(f"no rows remain for processing cohort {cohort}")

        donor_limits = {
            "healthy": args.n_healthy_donors,
            "managed": args.n_managed_donors,
            "flare": args.n_flare_donors,
        }
        donors_by_state: dict[str, list[str]] = {}
        for state in sorted(required_states - {"healthy"}):
            donors_by_state[state] = choose_donors(
                obs,
                state,
                donor_limits[state],
                selected_cell_types,
                args.min_cells_per_donor_celltype,
            )
        target_donors = donors_by_state.get(target_state, []) + donors_by_state.get(source_state, [])
        donors_by_state["healthy"] = match_healthy_donors(
            obs,
            target_donors,
            args.n_healthy_donors,
            selected_cell_types,
            args.min_cells_per_donor_celltype,
        )
        donors_by_state = {
            state: donors_by_state[state]
            for state in ("healthy", "managed", "flare")
            if state in required_states
        }
        if not donors_by_state.get(source_state) or not donors_by_state.get(target_state):
            raise RuntimeError(
                f"comparison {args.comparison} lacks source or target donors in cohort {cohort}: "
                f"{donors_by_state}"
            )

        selected_rows, sampling = sample_rows(
            obs,
            donors_by_state,
            selected_cell_types,
            args.max_cells_per_donor_celltype,
            args.min_cells_per_donor_celltype,
            args.seed,
        )
        if len(selected_rows) == 0:
            raise RuntimeError("no cells passed donor-by-cell-type sampling")
        source_genes = gene_symbols(handle, "raw/var")
        projection, mapping = build_projection(
            source_genes, model_genes, load_aliases(args.alias_tsv)
        )
        library_gene_indices = np.asarray(
            [idx for idx, gene in enumerate(map(str, source_genes)) if gene in normalization_gene_set],
            dtype=np.int64,
        )
        if len(library_gene_indices) == 0:
            raise RuntimeError("no SLE raw genes overlap the normalization gene universe")
        normalized = extract_normalized_rows(
            handle,
            selected_rows,
            projection,
            args.row_block_size,
            args.target_sum,
            library_gene_indices=library_gene_indices,
        )

    selected_obs = obs.loc[selected_rows].copy()
    selected_obs["source_row"] = selected_rows
    selected_obs["analysis_comparison"] = args.comparison
    selected_obs.index = [f"sle_{idx}" for idx in selected_rows]
    reference = ad.AnnData(
        X=normalized,
        obs=selected_obs,
        var=pd.DataFrame(index=pd.Index(model_genes, name="gene")),
    )
    reference.var_names.name = None
    reference.var["gene_name"] = reference.var_names.astype(str)
    reference.var["observed_in_sle"] = mapping["observed"].to_numpy()
    reference.uns["log1p"] = {"base": None}
    reference.uns["normalization"] = {
        "method": "normalize_total_log1p",
        "target_sum": args.target_sum,
        "library_size_source": (
            "SLE raw counts restricted to the Parse training SE protein-gene universe "
            "before HVG projection"
        ),
        "normalization_gene_reference_h5ad": str(args.normalization_gene_reference_h5ad),
        "normalization_gene_reference_hash": normalization_gene_hash,
        "n_reference_normalization_genes": len(normalization_genes),
        "n_reference_normalization_genes_observed_in_sle": len(library_gene_indices),
    }
    reference.uns["comparison"] = args.comparison
    reference.uns["processing_cohort"] = cohort
    reference.write_h5ad(args.outdir / "reference_real.h5ad", compression="gzip")

    source = reference[reference.obs["analysis_state"].astype(str).eq(source_state).to_numpy()]
    blocks: list[sp.csr_matrix] = []
    obs_blocks: list[pd.DataFrame] = []
    for condition in conditions:
        blocks.append(source.X.copy().tocsr())
        frame = source.obs.copy()
        frame["external_donor"] = frame["donor_id"].astype(str)
        frame["source_state"] = source_state
        frame["donor"] = (
            "SLEEXT_C" + cohort.removesuffix(".0") + "_" + source_state + "_"
            + frame["donor_id"].astype(str) + "__"
            + frame["mapped_cell_type"].astype(str).str.replace(" ", "_", regex=False)
        )
        frame["cell_type"] = pd.Categorical(
            frame["mapped_cell_type"].astype(str), categories=all_parse_cell_types
        )
        frame["cytokine"] = pd.Categorical(
            np.repeat(condition, len(frame)), categories=all_parse_cytokines
        )
        frame["synthetic_target"] = condition != "PBS"
        frame.index = [f"{idx}__{source_state}__{condition}" for idx in frame.index]
        obs_blocks.append(frame)
    virtual_x = sp.vstack(blocks, format="csr", dtype=np.float32)
    virtual_obs = pd.concat(obs_blocks, axis=0)
    sort_table = pd.DataFrame({
        "context": virtual_obs["donor"].astype(str).to_numpy(),
        "cytokine": virtual_obs["cytokine"].astype(str).to_numpy(),
        "source_row": virtual_obs["source_row"].astype(np.int64).to_numpy(),
        "position": np.arange(len(virtual_obs), dtype=np.int64),
    })
    order = sort_table.sort_values(
        ["context", "cytokine", "source_row", "position"], kind="mergesort"
    )["position"].to_numpy()
    virtual_x = virtual_x[order]
    virtual_obs = virtual_obs.iloc[order].copy()
    virtual_obs["cell_type"] = pd.Categorical(
        virtual_obs["cell_type"].astype(str), categories=all_parse_cell_types
    )
    virtual_obs["cytokine"] = pd.Categorical(
        virtual_obs["cytokine"].astype(str), categories=all_parse_cytokines
    )
    virtual = ad.AnnData(
        X=virtual_x,
        obs=virtual_obs,
        var=pd.DataFrame(index=pd.Index(model_genes, name="gene")),
    )
    virtual.var_names.name = None
    virtual.var["gene_name"] = virtual.var_names.astype(str)
    virtual.obsm["X_hvg"] = virtual_x.copy()
    virtual.var["observed_in_sle"] = mapping["observed"].to_numpy()
    virtual.uns["log1p"] = {"base": None}
    virtual.uns["warning"] = (
        "Non-PBS rows are source-expression prediction templates, not observed cytokine-treated cells."
    )
    virtual.uns["comparison"] = args.comparison
    virtual.uns["processing_cohort"] = cohort
    virtual.uns["normalization"] = dict(reference.uns["normalization"])
    virtual.write_h5ad(dataset_dir / "train_data.h5ad", compression="gzip")

    dataset_name = f"sle_state_hvg_c{cohort.removesuffix('.0')}_{args.comparison}"
    contexts = sorted(virtual.obs["donor"].astype(str).unique())
    toml_lines = [
        "[datasets]",
        f'{dataset_name} = "{dataset_dir}"',
        "",
        "[training]",
        f'{dataset_name} = "train"',
        "",
        "[zeroshot]",
    ]
    toml_lines.extend(f'"{dataset_name}.{context}" = "test"' for context in contexts)
    toml_lines.extend(["", "[fewshot]", ""])
    (args.outdir / "sle_state_external.toml").write_text("\n".join(toml_lines))

    sampling["processing_cohort"] = cohort
    sampling["comparison"] = args.comparison
    sampling.to_csv(args.outdir / "sampling_manifest.tsv", sep="\t", index=False)
    donor_metadata(obs, donors_by_state).to_csv(
        args.outdir / "selected_donor_metadata.tsv", sep="\t", index=False
    )
    mapping.to_csv(args.outdir / "gene_mapping.tsv", sep="\t", index=False)
    summary = {
        "source_h5ad": str(args.sle_h5ad),
        "comparison": args.comparison,
        "source_state": source_state,
        "target_state": target_state,
        "processing_cohort": cohort,
        "seed": args.seed,
        "selected_cell_types": selected_cell_types,
        "conditions": conditions,
        "donors_by_state": donors_by_state,
        "n_reference_cells": reference.n_obs,
        "n_virtual_rows": virtual.n_obs,
        "n_contexts": len(contexts),
        "n_model_genes": len(model_genes),
        "n_observed_model_genes": int(mapping["observed"].sum()),
        "normalization_gene_reference_h5ad": str(args.normalization_gene_reference_h5ad),
        "normalization_gene_reference_hash": normalization_gene_hash,
        "n_reference_normalization_genes": len(normalization_genes),
        "n_reference_normalization_genes_observed_in_sle": len(library_gene_indices),
    }
    (args.outdir / "prepare_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    logging.info("complete: %s", json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
