#!/usr/bin/env python3
"""Prepare matched Parse/SLE count matrices for gene-space ablation.

The three branches share cells and differ only in their frozen gene contract:
observed Parse HVGs, a Healthy/PBS-only balanced gene set, and the full
protein-coding intersection. SLE C4 and all disease cells are excluded from
balanced-gene selection.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

from prepare_sle_state_hvg_pilot import map_cell_types
from sle_validation_utils import gene_symbols, read_column


DEFAULT_CELL_TYPES = "B Naive,CD14 Mono,CD16 Mono,CD4 Memory,CD4 Naive,NK"


def log(message: str) -> None:
    print(f"[{time.strftime('%F %T')}] {message}", flush=True)


def stable_rng(seed: int, values: tuple[str, ...]) -> np.random.Generator:
    digest = hashlib.sha256((str(seed) + "\t" + "\t".join(values)).encode()).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], "little"))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-full", type=Path, required=True)
    parser.add_argument("--parse-base-sample", type=Path, required=True)
    parser.add_argument("--sle-h5ad", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--balanced-n-genes", type=int, default=6000)
    parser.add_argument("--sle-cap-per-donor-state-celltype", type=int, default=500)
    parser.add_argument("--min-detection-fraction", type=float, default=0.005)
    parser.add_argument("--parse-block-rows", type=int, default=50_000)
    parser.add_argument("--sle-block-rows", type=int, default=4096)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def analysis_state(disease: np.ndarray, state: np.ndarray) -> np.ndarray:
    result = np.char.title(state.astype(str))
    result[np.asarray(disease).astype(str) == "normal"] = "Healthy"
    return result


def extract_csr_rows_and_columns(
    h5ad_path: Path,
    matrix_path: str,
    selected_rows: np.ndarray,
    source_columns: np.ndarray,
    block_rows: int,
    label: str,
) -> sparse.csr_matrix:
    """Sequentially read CSR blocks and retain selected rows/columns."""
    with h5py.File(h5ad_path, "r") as handle:
        group = handle[matrix_path]
        shape = tuple(int(v) for v in group.attrs["shape"])
        data_ds = group["data"]
        indices_ds = group["indices"]
        indptr_ds = group["indptr"]
        chunks: list[sparse.csr_matrix] = []
        pointer = 0
        started = time.time()
        for start in range(0, shape[0], block_rows):
            end = min(start + block_rows, shape[0])
            right = int(np.searchsorted(selected_rows, end, side="left"))
            if right > pointer:
                ptr = np.asarray(indptr_ds[start : end + 1], dtype=np.int64)
                left_nnz, right_nnz = int(ptr[0]), int(ptr[-1])
                block = sparse.csr_matrix(
                    (
                        np.asarray(data_ds[left_nnz:right_nnz], dtype=np.float32),
                        np.asarray(indices_ds[left_nnz:right_nnz], dtype=np.int32),
                        ptr - left_nnz,
                    ),
                    shape=(end - start, shape[1]),
                )
                local = selected_rows[pointer:right] - start
                kept = block[local][:, source_columns].tocsr().astype(np.float32, copy=False)
                kept.sort_indices()
                chunks.append(kept)
                pointer = right
            block_number = start // block_rows
            if start == 0 or end == shape[0] or block_number % 20 == 0:
                log(
                    f"{label} scan {end:,}/{shape[0]:,}; extracted={pointer:,}/"
                    f"{len(selected_rows):,}; elapsed={time.time()-started:.1f}s"
                )
    if pointer != len(selected_rows):
        raise RuntimeError(f"{label}: extracted {pointer:,}/{len(selected_rows):,} rows")
    result = sparse.vstack(chunks, format="csr", dtype=np.float32)
    result.sum_duplicates()
    result.sort_indices()
    if result.nnz and not np.allclose(result.data, np.round(result.data)):
        raise ValueError(f"{label}: matrix is not integer raw counts")
    return result


def lognorm_gene_stats(matrix: sparse.csr_matrix) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    library = np.asarray(matrix.sum(axis=1)).ravel().astype(np.float64)
    scale = np.divide(10_000.0, library, out=np.zeros_like(library), where=library > 0)
    values = matrix.multiply(scale[:, None]).tocsr().astype(np.float64)
    values.data = np.log1p(values.data)
    mean = np.asarray(values.mean(axis=0)).ravel()
    mean_sq = np.asarray(values.power(2).mean(axis=0)).ravel()
    variance = np.maximum(mean_sq - mean * mean, 0.0)
    detection = np.asarray(matrix.getnnz(axis=0)).ravel() / max(matrix.shape[0], 1)
    dispersion = variance / np.maximum(mean, 1e-8)
    return detection, mean, dispersion


def percentile(values: np.ndarray, eligible: np.ndarray) -> np.ndarray:
    result = np.zeros(len(values), dtype=np.float64)
    idx = np.flatnonzero(eligible & np.isfinite(values))
    if len(idx):
        result[idx] = rankdata(values[idx], method="average") / len(idx)
    return result


def write_branch(
    branch_dir: Path,
    genes: list[str],
    full_genes: list[str],
    parse_matrix: sparse.csr_matrix,
    parse_obs: pd.DataFrame,
    sle_matrix: sparse.csr_matrix,
    sle_obs: pd.DataFrame,
    metadata: dict[str, object],
    force: bool,
) -> None:
    branch_dir.mkdir(parents=True, exist_ok=True)
    complete = branch_dir / "PREPARE_COMPLETE.json"
    if complete.exists() and not force:
        log(f"Reuse completed branch: {branch_dir.name}")
        return
    lookup = {gene: idx for idx, gene in enumerate(full_genes)}
    columns = np.asarray([lookup[gene] for gene in genes], dtype=np.int64)
    var = pd.DataFrame(index=pd.Index(genes, name="gene"))
    for role, matrix, obs, filename in (
        ("Parse", parse_matrix, parse_obs, "parse_response_retention.h5ad"),
        ("SLE", sle_matrix, sle_obs, "sle_query.h5ad"),
    ):
        output = branch_dir / filename
        local = matrix[:, columns].tocsr().astype(np.float32, copy=False)
        out = ad.AnnData(X=local, obs=obs.copy(), var=var.copy())
        out.uns["gene_space_contract"] = metadata | {
            "branch": branch_dir.name,
            "n_genes": len(genes),
            "role": role,
        }
        tmp = output.with_suffix(".partial.h5ad")
        log(f"Write {role} {out.shape}, nnz={out.X.nnz:,}: {output}")
        out.write_h5ad(tmp, compression="lzf")
        tmp.replace(output)
        del out, local
    (branch_dir / "genes.txt").write_text("\n".join(genes) + "\n")
    payload = metadata | {
        "branch": branch_dir.name,
        "n_genes": len(genes),
        "parse_shape": [int(parse_matrix.shape[0]), len(genes)],
        "sle_shape": [int(sle_matrix.shape[0]), len(genes)],
    }
    complete.write_text(json.dumps(payload, indent=2) + "\n")


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    wanted_types = [v.strip() for v in DEFAULT_CELL_TYPES.split(",")]

    log(f"Read common Parse sampling contract: {args.parse_base_sample}")
    base = ad.read_h5ad(args.parse_base_sample, backed="r")
    parse_obs = base.obs.copy()
    parse_rows = parse_obs["source_row"].to_numpy(dtype=np.int64)
    hvg_genes = base.var_names.astype(str).tolist()
    base.file.close()
    if not np.all(parse_rows[:-1] <= parse_rows[1:]):
        raise ValueError("Parse source rows are not sorted")

    parse_full = ad.read_h5ad(args.parse_full, backed="r")
    parse_genes = parse_full.var_names.astype(str).tolist()
    if not np.array_equal(
        parse_obs.index.astype(str).to_numpy(),
        parse_full.obs_names[parse_rows].astype(str).to_numpy(),
    ):
        raise ValueError("Parse full-protein rows do not align with the frozen sample")
    parse_full.file.close()

    log(f"Read SLE metadata/gene symbols: {args.sle_h5ad}")
    with h5py.File(args.sle_h5ad, "r") as handle:
        sle_genes = np.asarray(gene_symbols(handle, "raw/var"), dtype=str)
        first_sle_column: dict[str, int] = {}
        for idx, gene in enumerate(sle_genes):
            first_sle_column.setdefault(gene, idx)
        keys = [
            "donor_id", "disease", "disease_state", "Processing_Cohort",
            "cell_type", "ct_cov", "sample_uuid", "sex",
        ]
        source_obs = pd.DataFrame({key: read_column(handle["obs"], key) for key in keys})
    source_obs["mapped_cell_type"] = map_cell_types(
        source_obs["cell_type"].astype(str).to_numpy(),
        source_obs["ct_cov"].astype(str).to_numpy(),
    )
    source_obs["analysis_state"] = analysis_state(
        source_obs["disease"].astype(str).to_numpy(),
        source_obs["disease_state"].astype(str).to_numpy(),
    )
    source_obs["source_row"] = np.arange(len(source_obs), dtype=np.int64)
    eligible = source_obs["mapped_cell_type"].isin(wanted_types) & source_obs[
        "analysis_state"
    ].isin(["Healthy", "Managed", "Flare", "Treated"])
    work = source_obs.loc[eligible].copy()
    selected_parts: list[np.ndarray] = []
    sampling_rows: list[dict[str, object]] = []
    for key, positions in work.groupby(
        ["donor_id", "analysis_state", "mapped_cell_type"], observed=True, sort=True
    ).groups.items():
        donor, state, cell_type = map(str, key)
        rows = work.loc[positions, "source_row"].to_numpy(dtype=np.int64)
        cap = args.sle_cap_per_donor_state_celltype
        n_source = len(rows)
        if cap > 0 and n_source > cap:
            rows = stable_rng(args.seed, (donor, state, cell_type)).choice(
                rows, cap, replace=False
            )
        selected_parts.append(np.sort(rows))
        sampling_rows.append({
            "donor": donor, "analysis_state": state, "cell_type": cell_type,
            "n_source": n_source, "n_selected": len(rows),
        })
    sle_rows = np.sort(np.concatenate(selected_parts))
    sle_obs = source_obs.iloc[sle_rows].copy()
    sle_obs.index = pd.Index([f"SLE_{row}" for row in sle_rows], dtype=str)
    sle_obs["donor"] = sle_obs["donor_id"].astype(str)
    sle_obs["cell_type"] = sle_obs["mapped_cell_type"].astype(str)
    cohort = sle_obs["Processing_Cohort"].astype(str).str.removesuffix(".0")
    sle_obs["reference_batch"] = pd.Categorical(
        "SLE_C" + cohort, categories=["SLE_C1", "SLE_C2", "SLE_C3", "SLE_C4"]
    )
    sle_obs["scanvi_label"] = pd.Categorical(
        sle_obs["cell_type"], categories=sorted(wanted_types) + ["Unknown"]
    )
    pd.DataFrame(sampling_rows).to_csv(
        args.outdir / "sle_sampling_manifest.tsv", sep="\t", index=False
    )

    full_genes = [gene for gene in parse_genes if gene in first_sle_column]
    if len(full_genes) < 10_000:
        raise RuntimeError(f"Unexpectedly small full overlap: {len(full_genes):,}")
    parse_lookup = {gene: idx for idx, gene in enumerate(parse_genes)}
    parse_columns = np.asarray([parse_lookup[g] for g in full_genes], dtype=np.int64)
    sle_columns = np.asarray([first_sle_column[g] for g in full_genes], dtype=np.int64)
    observed_hvg = [gene for gene in hvg_genes if gene in first_sle_column]
    log(
        f"Gene contracts: observed_hvg={len(observed_hvg):,}; "
        f"full_overlap={len(full_genes):,}; Parse rows={len(parse_rows):,}; "
        f"SLE rows={len(sle_rows):,}"
    )

    parse_cache = args.outdir / "parse_full_overlap_counts.npz"
    sle_cache = args.outdir / "sle_full_overlap_counts.npz"
    if parse_cache.exists() and not args.force:
        log(f"Load Parse full-overlap cache: {parse_cache}")
        parse_matrix = sparse.load_npz(parse_cache).tocsr()
    else:
        parse_matrix = extract_csr_rows_and_columns(
            args.parse_full, "X", parse_rows, parse_columns,
            args.parse_block_rows, "Parse full protein",
        )
        sparse.save_npz(parse_cache, parse_matrix, compressed=True)
    if sle_cache.exists() and not args.force:
        log(f"Load SLE full-overlap cache: {sle_cache}")
        sle_matrix = sparse.load_npz(sle_cache).tocsr()
    else:
        sle_matrix = extract_csr_rows_and_columns(
            args.sle_h5ad, "raw/X", sle_rows, sle_columns,
            args.sle_block_rows, "SLE raw counts",
        )
        sparse.save_npz(sle_cache, sle_matrix, compressed=True)

    parse_fit = (
        parse_obs["split"].astype(str).eq("train")
        & parse_obs["cytokine"].astype(str).eq("PBS")
    ).to_numpy()
    sle_fit = (
        sle_obs["analysis_state"].astype(str).eq("Healthy")
        & sle_obs["reference_batch"].astype(str).isin(["SLE_C1", "SLE_C2", "SLE_C3"])
    ).to_numpy()
    log(f"Balanced-gene fit cells: Parse PBS={parse_fit.sum():,}; SLE C1-C3 Healthy={sle_fit.sum():,}")
    p_detect, p_mean, p_disp = lognorm_gene_stats(parse_matrix[parse_fit])
    s_detect, s_mean, s_disp = lognorm_gene_stats(sle_matrix[sle_fit])
    eligible_gene = (
        (p_detect >= args.min_detection_fraction)
        & (s_detect >= args.min_detection_fraction)
        & np.isfinite(p_disp)
        & np.isfinite(s_disp)
    )
    p_rank = percentile(np.log1p(p_disp), eligible_gene)
    s_rank = percentile(np.log1p(s_disp), eligible_gene)
    balanced_score = 2.0 * p_rank * s_rank / np.maximum(p_rank + s_rank, 1e-12)
    full_index = {gene: idx for idx, gene in enumerate(full_genes)}
    protected = [gene for gene in observed_hvg if gene in full_index]
    protected_set = set(protected)
    ranked = sorted(
        (gene for gene in full_genes if gene not in protected_set and eligible_gene[full_index[gene]]),
        key=lambda gene: (-balanced_score[full_index[gene]], full_index[gene]),
    )
    target_n = min(args.balanced_n_genes, len(full_genes))
    balanced = protected + ranked[: max(0, target_n - len(protected))]
    if len(balanced) != target_n:
        raise RuntimeError(
            f"Only selected {len(balanced):,}/{target_n:,} balanced genes; "
            "relax --min-detection-fraction"
        )
    # Preserve Parse protein-space order for deterministic downstream models.
    balanced_set = set(balanced)
    balanced = [gene for gene in full_genes if gene in balanced_set]
    stats = pd.DataFrame({
        "gene": full_genes,
        "parse_detection": p_detect,
        "sle_c1c3_healthy_detection": s_detect,
        "parse_log1p_mean": np.log1p(p_mean),
        "sle_log1p_mean": np.log1p(s_mean),
        "parse_dispersion_rank": p_rank,
        "sle_dispersion_rank": s_rank,
        "balanced_score": balanced_score,
        "eligible": eligible_gene,
        "in_observed_hvg": [g in set(observed_hvg) for g in full_genes],
        "in_balanced": [g in balanced_set for g in full_genes],
    })
    stats.to_csv(args.outdir / "balanced_gene_selection.tsv.gz", sep="\t", index=False)

    contract = {
        "parse_full_source": str(args.parse_full),
        "parse_base_sample": str(args.parse_base_sample),
        "sle_source": str(args.sle_h5ad),
        "seed": args.seed,
        "cell_types": wanted_types,
        "c4_used_for_gene_selection": False,
        "disease_used_for_gene_selection": False,
        "balanced_gene_rule": (
            "all observed-HVG genes plus genes ranked by harmonic mean of Parse-train-PBS "
            "and SLE-C1-C3-Healthy normalized-dispersion percentiles"
        ),
        "min_detection_fraction_each_domain": args.min_detection_fraction,
    }
    branches = {
        f"observed_hvg{len(observed_hvg)}": observed_hvg,
        f"balanced{len(balanced)}": balanced,
        f"full_overlap{len(full_genes)}": full_genes,
    }
    for name, genes in branches.items():
        write_branch(
            args.outdir / name, genes, full_genes, parse_matrix, parse_obs,
            sle_matrix, sle_obs, contract, args.force,
        )
    manifest = {
        "status": "complete",
        "branches": {name: len(genes) for name, genes in branches.items()},
        "parse_cells": len(parse_obs),
        "sle_cells": len(sle_obs),
        "parse_balanced_gene_fit_cells": int(parse_fit.sum()),
        "sle_balanced_gene_fit_cells": int(sle_fit.sum()),
        **contract,
    }
    (args.outdir / "PREPARATION_COMPLETE.json").write_text(json.dumps(manifest, indent=2) + "\n")
    log(f"Preparation complete: {json.dumps(manifest)}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"FATAL: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise
