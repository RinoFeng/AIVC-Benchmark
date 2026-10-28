#!/usr/bin/env python3
"""Build a matched SLE reference and synthetic State ST+HVG prediction input.

The synthetic cytokine rows are copies of healthy PBS expression carrying a new
cytokine label. They are prediction templates, not observed perturbation truth.
"""

from __future__ import annotations

import argparse
import json
import logging
from collections import Counter, defaultdict
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp

from sle_validation_utils import gene_symbols, majority, read_column, read_gene_list


DEFAULT_CYTOKINES = (
    "IFN-alpha1,IFN-beta,IFN-omega,IFN-gamma,BAFF,APRIL,IL-6,IL-10,"
    "IL-21,TNF-alpha,GM-CSF,EGF"
)
DEFAULT_CELL_TYPES = "CD14 Mono,CD16 Mono,CD4 Naive,CD4 Memory,B Naive,NK"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sle-h5ad", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--parse-cell-types", type=Path, required=True)
    parser.add_argument("--parse-cytokines", type=Path, required=True)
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
    parser.add_argument(
        "--alias-tsv",
        type=Path,
        help="Optional two-column TSV with sle_gene and model_gene columns.",
    )
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def map_cell_types(broad: np.ndarray, fine: np.ndarray) -> np.ndarray:
    result = np.full(len(broad), "UNMAPPED", dtype=object)
    broad_map = {
        "classical monocyte": "CD14 Mono",
        "non-classical monocyte": "CD16 Mono",
        "conventional dendritic cell": "cDC",
        "plasmacytoid dendritic cell": "pDC",
        "plasmablast": "Plasmablast",
    }
    fine_map = {
        "T4_naive": "CD4 Naive",
        "T4_em": "CD4 Memory",
        "T4_reg": "Treg",
        "T8_naive": "CD8 Naive",
        "T_mait": "MAIT",
        "NK_dim": "NK",
        "NK_bright": "NK CD56bright",
        "B_naive": "B Naive",
        "B_mem": "B Intermediate/Memory",
        "B_plasma": "Plasmablast",
    }
    for source, target in broad_map.items():
        result[broad == source] = target
    for source, target in fine_map.items():
        result[fine == source] = target
    return result


def load_aliases(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    frame = pd.read_csv(path, sep="\t")
    required = {"sle_gene", "model_gene"}
    if not required.issubset(frame.columns):
        raise ValueError(f"{path} must contain columns: {sorted(required)}")
    return dict(zip(frame["model_gene"].astype(str), frame["sle_gene"].astype(str)))


def choose_donors(
    obs: pd.DataFrame,
    state: str,
    n: int,
    cell_types: list[str],
    min_cells: int,
) -> list[str]:
    subset = obs[obs["analysis_state"] == state]
    counts = subset.groupby(["donor_id", "mapped_cell_type"], observed=True).size().unstack(fill_value=0)
    for cell_type in cell_types:
        if cell_type not in counts:
            counts[cell_type] = 0
    coverage = (counts[cell_types] >= min_cells).sum(axis=1)
    total = counts[cell_types].clip(upper=256).sum(axis=1)
    ranking = pd.DataFrame({"coverage": coverage, "usable_cells": total})
    ranking.index = ranking.index.astype(str)
    ranking.index.name = "donor_id"
    ranking = ranking.reset_index()
    ranking = ranking.sort_values(
        ["coverage", "usable_cells", "donor_id"], ascending=[False, False, True]
    )
    return ranking.head(n)["donor_id"].tolist()


def match_healthy_donors(
    obs: pd.DataFrame,
    target_donors: list[str],
    n: int,
    cell_types: list[str],
    min_cells: int,
) -> list[str]:
    candidates = choose_donors(obs, "healthy", 100000, cell_types, min_cells)
    donor_info = {}
    for donor in set(candidates) | set(target_donors):
        part = obs[obs["donor_id"].eq(donor)]
        donor_info[donor] = (
            majority(part["Processing_Cohort"].to_numpy()),
            majority(part["self_reported_ethnicity"].to_numpy()),
            majority(part["sex"].to_numpy()),
        )
    selected: list[str] = []
    targets = target_donors or candidates
    for target in [targets[i % len(targets)] for i in range(n)]:
        available = [donor for donor in candidates if donor not in selected]
        if not available:
            break
        target_meta = donor_info[target]
        available.sort(key=lambda donor: (
            -(4 * int(donor_info[donor][0] == target_meta[0])
              + 2 * int(donor_info[donor][1] == target_meta[1])
              + int(donor_info[donor][2] == target_meta[2])),
            donor,
        ))
        selected.append(available[0])
    return selected


def sample_rows(
    obs: pd.DataFrame,
    donors_by_state: dict[str, list[str]],
    cell_types: list[str],
    max_cells: int,
    min_cells: int,
    seed: int,
) -> tuple[np.ndarray, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    selected: list[int] = []
    records: list[dict] = []
    for state, donors in donors_by_state.items():
        for donor in donors:
            for cell_type in cell_types:
                idx = obs.index[
                    (obs["analysis_state"] == state)
                    & (obs["donor_id"] == donor)
                    & (obs["mapped_cell_type"] == cell_type)
                ].to_numpy(dtype=np.int64)
                if len(idx) < min_cells:
                    records.append({
                        "analysis_state": state,
                        "donor_id": donor,
                        "mapped_cell_type": cell_type,
                        "n_available": len(idx),
                        "n_selected": 0,
                        "status": "below_minimum",
                    })
                    continue
                take = min(len(idx), max_cells)
                chosen = np.sort(rng.choice(idx, size=take, replace=False))
                selected.extend(chosen.tolist())
                records.append({
                    "analysis_state": state,
                    "donor_id": donor,
                    "mapped_cell_type": cell_type,
                    "n_available": len(idx),
                    "n_selected": take,
                    "status": "selected",
                })
    return np.asarray(sorted(set(selected)), dtype=np.int64), pd.DataFrame(records)


def build_projection(
    source_genes: np.ndarray,
    model_genes: list[str],
    aliases: dict[str, str],
) -> tuple[sp.csr_matrix, pd.DataFrame]:
    source_lookup: dict[str, list[int]] = defaultdict(list)
    for idx, gene in enumerate(map(str, source_genes)):
        source_lookup[gene].append(idx)
    rows: list[int] = []
    cols: list[int] = []
    records: list[dict] = []
    for target_idx, model_gene in enumerate(model_genes):
        lookup_gene = aliases.get(model_gene, model_gene)
        matches = source_lookup.get(lookup_gene, [])
        for source_idx in matches:
            rows.append(source_idx)
            cols.append(target_idx)
        records.append({
            "column_index": target_idx,
            "model_gene": model_gene,
            "sle_lookup_gene": lookup_gene,
            "n_sle_columns": len(matches),
            "observed": bool(matches),
            "mapping_type": "alias" if model_gene in aliases else "exact",
        })
    data = np.ones(len(rows), dtype=np.float32)
    projection = sp.csr_matrix(
        (data, (rows, cols)), shape=(len(source_genes), len(model_genes)), dtype=np.float32
    )
    return projection, pd.DataFrame(records)


def extract_normalized_rows(
    handle: h5py.File,
    selected_rows: np.ndarray,
    projection: sp.csr_matrix,
    block_size: int,
    target_sum: float,
    library_gene_indices: np.ndarray | None = None,
) -> sp.csr_matrix:
    raw = handle["raw/X"]
    shape = tuple(int(x) for x in raw.attrs["shape"])
    indptr_ds, data_ds, indices_ds = raw["indptr"], raw["data"], raw["indices"]
    block_ids = selected_rows // block_size
    output: list[sp.csr_matrix] = []
    emitted_rows: list[int] = []
    for block_id in np.unique(block_ids):
        start = int(block_id * block_size)
        end = min(start + block_size, shape[0])
        local_global = selected_rows[block_ids == block_id]
        local_rows = local_global - start
        ptr = np.asarray(indptr_ds[start : end + 1], dtype=np.int64)
        base, stop = int(ptr[0]), int(ptr[-1])
        block = sp.csr_matrix(
            (
                np.asarray(data_ds[base:stop], dtype=np.float32),
                np.asarray(indices_ds[base:stop], dtype=np.int32),
                ptr - base,
            ),
            shape=(end - start, shape[1]),
        )
        selected_block = block[local_rows]
        if library_gene_indices is None:
            totals = np.asarray(selected_block.sum(axis=1)).ravel()
        else:
            totals = np.asarray(selected_block[:, library_gene_indices].sum(axis=1)).ravel()
        mapped = (selected_block @ projection).tocsr().astype(np.float32)
        factors = np.divide(
            target_sum,
            totals,
            out=np.zeros_like(totals, dtype=np.float32),
            where=totals > 0,
        )
        mapped = sp.diags(factors) @ mapped
        np.log1p(mapped.data, out=mapped.data)
        output.append(mapped.tocsr())
        emitted_rows.extend(local_global.tolist())
        logging.info("extracted raw rows %d:%d; selected=%d", start, end, len(local_rows))
    matrix = sp.vstack(output, format="csr")
    emitted = np.asarray(emitted_rows, dtype=np.int64)
    order = np.argsort(emitted)
    return matrix[order]


def donor_metadata(obs: pd.DataFrame, donors_by_state: dict[str, list[str]]) -> pd.DataFrame:
    rows = []
    for state, donors in donors_by_state.items():
        for donor in donors:
            part = obs[(obs["analysis_state"] == state) & (obs["donor_id"] == donor)]
            rows.append({
                "analysis_state": state,
                "donor_id": donor,
                "cohort": majority(part["Processing_Cohort"].to_numpy()),
                "sex": majority(part["sex"].to_numpy()),
                "ethnicity": majority(part["self_reported_ethnicity"].to_numpy()),
                "n_cells_available": len(part),
            })
    return pd.DataFrame(rows)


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

    model_genes = read_gene_list(args.gene_list)
    all_parse_cell_types = [x.strip() for x in args.parse_cell_types.read_text().splitlines() if x.strip()]
    all_parse_cytokines = [x.strip() for x in args.parse_cytokines.read_text().splitlines() if x.strip()]
    selected_cell_types = [x.strip() for x in args.cell_types.split(",") if x.strip()]
    selected_cytokines = [x.strip() for x in args.cytokines.split(",") if x.strip()]
    for value in selected_cell_types:
        if value not in all_parse_cell_types:
            raise ValueError(f"unsupported mapped cell type: {value}")
    for value in selected_cytokines:
        if value not in all_parse_cytokines:
            raise ValueError(f"unsupported cytokine: {value}")
    conditions = ["PBS", *[x for x in selected_cytokines if x != "PBS"]]

    with h5py.File(args.sle_h5ad, "r") as handle:
        needed = [
            "donor_id", "disease", "disease_state", "Processing_Cohort", "cell_type",
            "ct_cov", "sex", "self_reported_ethnicity", "sample_uuid",
        ]
        columns = {key: read_column(handle["obs"], key) for key in needed}
        source_genes = gene_symbols(handle, "raw/var")
        obs = pd.DataFrame(columns)
        obs.index = np.arange(len(obs), dtype=np.int64)
        obs["mapped_cell_type"] = map_cell_types(
            obs["cell_type"].to_numpy(), obs["ct_cov"].to_numpy()
        )
        obs["analysis_state"] = np.where(
            obs["disease"].eq("normal"), "healthy", obs["disease_state"]
        )
        obs = obs[
            obs["Processing_Cohort"].isin(["2.0", "3.0", "4.0"])
            & obs["mapped_cell_type"].isin(selected_cell_types)
            & obs["analysis_state"].isin(["healthy", "managed", "flare"])
        ].copy()

        donors_by_state = {
            "managed": choose_donors(
                obs, "managed", args.n_managed_donors, selected_cell_types,
                args.min_cells_per_donor_celltype,
            ),
            "flare": choose_donors(
                obs, "flare", args.n_flare_donors, selected_cell_types,
                args.min_cells_per_donor_celltype,
            ),
        }
        # Healthy ranking uses the same coverage rule; demographic balance is reported for audit.
        donors_by_state["healthy"] = match_healthy_donors(
            obs,
            donors_by_state["managed"] + donors_by_state["flare"],
            args.n_healthy_donors,
            selected_cell_types,
            args.min_cells_per_donor_celltype,
        )
        donors_by_state = {
            "healthy": donors_by_state["healthy"],
            "managed": donors_by_state["managed"],
            "flare": donors_by_state["flare"],
        }
        selected_rows, sampling = sample_rows(
            obs,
            donors_by_state,
            selected_cell_types,
            args.max_cells_per_donor_celltype,
            args.min_cells_per_donor_celltype,
            args.seed,
        )
        aliases = load_aliases(args.alias_tsv)
        projection, mapping = build_projection(source_genes, model_genes, aliases)
        normalized = extract_normalized_rows(
            handle, selected_rows, projection, args.row_block_size, args.target_sum
        )

    selected_obs = obs.loc[selected_rows].copy()
    selected_obs["source_row"] = selected_rows
    selected_obs.index = [f"sle_{idx}" for idx in selected_rows]
    reference = ad.AnnData(
        X=normalized,
        obs=selected_obs,
        var=pd.DataFrame(index=pd.Index(model_genes, name="gene")),
    )
    reference.var["observed_in_sle"] = mapping["observed"].to_numpy()
    reference.uns["normalization"] = {"method": "normalize_total_log1p", "target_sum": args.target_sum}
    reference.write_h5ad(args.outdir / "reference_real.h5ad", compression="gzip")

    blocks: list[sp.csr_matrix] = []
    obs_blocks: list[pd.DataFrame] = []
    for source_state in ("healthy", "managed"):
        source = reference[reference.obs["analysis_state"].eq(source_state).to_numpy()]
        for condition in conditions:
            blocks.append(source.X.copy().tocsr())
            frame = source.obs.copy()
            frame["external_donor"] = frame["donor_id"].astype(str)
            frame["source_state"] = source_state
            frame["donor"] = (
                "SLEEXT_" + source_state + "_" + frame["donor_id"].astype(str) + "__" +
                frame["mapped_cell_type"].astype(str).str.replace(" ", "_", regex=False)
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
    virtual = ad.AnnData(
        X=virtual_x,
        obs=virtual_obs,
        var=pd.DataFrame(index=pd.Index(model_genes, name="gene")),
    )
    virtual.obsm["X_hvg"] = virtual_x.copy()
    virtual.var["observed_in_sle"] = mapping["observed"].to_numpy()
    virtual.uns["warning"] = (
        "Non-PBS rows are healthy-expression prediction templates, not observed cytokine-treated cells."
    )
    virtual.write_h5ad(dataset_dir / "train_data.h5ad", compression="gzip")

    contexts = sorted(virtual.obs["donor"].astype(str).unique())
    toml_lines = [
        "[datasets]",
        f'sle_state_hvg_pilot = "{dataset_dir}"',
        "",
        "[training]",
        'sle_state_hvg_pilot = "train"',
        "",
        "[zeroshot]",
    ]
    toml_lines.extend(f'"sle_state_hvg_pilot.{context}" = "test"' for context in contexts)
    toml_lines.extend(["", "[fewshot]", ""])
    (args.outdir / "sle_state_external.toml").write_text("\n".join(toml_lines))

    sampling.to_csv(args.outdir / "sampling_manifest.tsv", sep="\t", index=False)
    donor_metadata(obs, donors_by_state).to_csv(
        args.outdir / "selected_donor_metadata.tsv", sep="\t", index=False
    )
    mapping.to_csv(args.outdir / "gene_mapping.tsv", sep="\t", index=False)
    summary = {
        "source_h5ad": str(args.sle_h5ad),
        "seed": args.seed,
        "selected_cell_types": selected_cell_types,
        "conditions": conditions,
        "donors_by_state": donors_by_state,
        "n_reference_cells": reference.n_obs,
        "n_virtual_rows": virtual.n_obs,
        "n_contexts": len(contexts),
        "n_model_genes": len(model_genes),
        "n_observed_model_genes": int(mapping["observed"].sum()),
        "gene_coverage": float(mapping["observed"].mean()),
        "normalization": "raw counts -> normalize_total(1e4) -> log1p",
        "synthetic_rows_are_truth": False,
    }
    (args.outdir / "prepare_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    logging.info("completed: %s", json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
