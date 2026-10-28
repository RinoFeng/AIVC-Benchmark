#!/usr/bin/env python3
"""Stream Parse ST+HVG outputs into compact donor/cell-type cytokine deltas."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from prepare_sle_state_hvg_pilot import DEFAULT_CELL_TYPES, DEFAULT_CYTOKINES
from sle_validation_utils import read_column


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state-pred", type=Path, required=True)
    parser.add_argument("--state-real", type=Path, required=True)
    parser.add_argument("--perturbation-mean-pred", type=Path, required=True)
    parser.add_argument("--gene-map", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--cell-types", default=DEFAULT_CELL_TYPES)
    parser.add_argument("--cytokines", default=DEFAULT_CYTOKINES)
    parser.add_argument("--control-pert", default="PBS")
    parser.add_argument("--chunk-rows", type=int, default=32768)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def metadata(path: Path) -> pd.DataFrame:
    with h5py.File(path, "r") as handle:
        return pd.DataFrame({key: read_column(handle["obs"], key) for key in ("donor", "cell_type", "cytokine")})


def stream_means(path: Path, group_ids: np.ndarray, n_groups: int, chunk_rows: int) -> tuple[np.ndarray, np.ndarray]:
    sums: np.ndarray | None = None
    counts = np.zeros(n_groups, dtype=np.int64)
    with h5py.File(path, "r") as handle:
        x = handle["X"]
        if not isinstance(x, h5py.Dataset):
            raise TypeError(f"expected dense HDF5 dataset in {path}, found {type(x)}")
        sums = np.zeros((n_groups, x.shape[1]), dtype=np.float64)
        for start in range(0, x.shape[0], chunk_rows):
            end = min(start + chunk_rows, x.shape[0])
            local_groups = group_ids[start:end]
            wanted = local_groups >= 0
            if wanted.any():
                values = np.asarray(x[start:end], dtype=np.float32)[wanted]
                groups = local_groups[wanted]
                for group_id in np.unique(groups):
                    mask = groups == group_id
                    sums[group_id] += values[mask].sum(axis=0, dtype=np.float64)
                    counts[group_id] += int(mask.sum())
            if start == 0 or end == x.shape[0] or end % 262144 == 0:
                logging.info("%s rows=%d/%d", path.name, end, x.shape[0])
    if np.any(counts == 0):
        raise RuntimeError(f"{int((counts == 0).sum())} selected groups had no cells in {path}")
    return (sums / counts[:, None]).astype(np.float32), counts


def build_group_ids(
    obs: pd.DataFrame,
    key_to_id: dict[tuple[str, str, str], int],
    selected_cell_types: list[str],
    selected_cytokines: list[str],
) -> np.ndarray:
    group_ids = np.full(len(obs), -1, dtype=np.int32)
    selected = obs["cell_type"].astype(str).isin(selected_cell_types) & obs["cytokine"].astype(str).isin(selected_cytokines)
    keys = obs.loc[selected, ["donor", "cell_type", "cytokine"]].astype(str)
    unknown = sorted(set(map(tuple, keys.itertuples(index=False, name=None))) - set(key_to_id))
    if unknown:
        raise ValueError(f"source contains {len(unknown)} unexpected selected groups, e.g. {unknown[:3]}")
    group_ids[selected.to_numpy()] = [key_to_id[tuple(row)] for row in keys.itertuples(index=False, name=None)]
    return group_ids


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s %(message)s")
    args.outdir.mkdir(parents=True, exist_ok=True)
    complete = args.outdir / "P0_PARSE_SIGNATURE_CACHE_COMPLETE.json"
    if complete.exists() and not args.force:
        logging.info("complete output exists; use --force to rebuild")
        return

    gene_map = pd.read_csv(args.gene_map, sep="\t").sort_values("column_index")
    genes = gene_map["gene"].astype(str).tolist()
    selected_cell_types = [x.strip() for x in args.cell_types.split(",") if x.strip()]
    selected_cytokines = [args.control_pert] + [
        x.strip() for x in args.cytokines.split(",") if x.strip() and x.strip() != args.control_pert
    ]
    obs = metadata(args.state_pred)
    selected = obs["cell_type"].astype(str).isin(selected_cell_types) & obs["cytokine"].astype(str).isin(selected_cytokines)
    keys = obs.loc[selected, ["donor", "cell_type", "cytokine"]].astype(str)
    unique = keys.drop_duplicates().sort_values(["donor", "cell_type", "cytokine"]).reset_index(drop=True)
    key_to_id = {tuple(row): idx for idx, row in enumerate(unique.itertuples(index=False, name=None))}

    matrices = {}
    cell_counts = None
    for source, path in (
        ("state_pred", args.state_pred),
        ("parse_real", args.state_real),
        ("perturbation_mean", args.perturbation_mean_pred),
    ):
        logging.info("streaming source=%s path=%s", source, path)
        source_obs = obs if source == "state_pred" else metadata(path)
        group_ids = build_group_ids(source_obs, key_to_id, selected_cell_types, selected_cytokines)
        means, counts = stream_means(path, group_ids, len(unique), args.chunk_rows)
        matrices[source] = means
        if cell_counts is None:
            cell_counts = counts
        elif not np.array_equal(cell_counts, counts):
            raise ValueError(f"selected group counts differ for {source}")

    unique["n_cells"] = cell_counts
    delta_meta = []
    delta_blocks: dict[str, list[np.ndarray]] = {key: [] for key in matrices}
    lookup = {tuple(row): idx for idx, row in enumerate(unique[["donor", "cell_type", "cytokine"]].itertuples(index=False, name=None))}
    for donor in sorted(unique["donor"].unique()):
        for cell_type in selected_cell_types:
            control_idx = lookup.get((donor, cell_type, args.control_pert))
            if control_idx is None:
                continue
            for cytokine in selected_cytokines:
                if cytokine == args.control_pert:
                    continue
                pert_idx = lookup.get((donor, cell_type, cytokine))
                if pert_idx is None:
                    continue
                delta_meta.append({"donor": donor, "cell_type": cell_type, "cytokine": cytokine})
                for source, means in matrices.items():
                    delta_blocks[source].append(means[pert_idx] - means[control_idx])

    delta_meta_frame = pd.DataFrame(delta_meta)
    delta_meta_frame.to_csv(args.outdir / "parse_delta_metadata.tsv", sep="\t", index=False)
    unique.to_csv(args.outdir / "parse_group_metadata.tsv", sep="\t", index=False)
    gene_map.to_csv(args.outdir / "hvg2000_gene_map.tsv", sep="\t", index=False)
    np.savez_compressed(
        args.outdir / "parse_hvg2000_delta_matrices.npz",
        **{key: np.stack(value).astype(np.float32) for key, value in delta_blocks.items()},
    )
    summary = {
        "state_pred": str(args.state_pred),
        "state_real": str(args.state_real),
        "perturbation_mean_pred": str(args.perturbation_mean_pred),
        "n_genes": len(genes),
        "gene_list_sha256": hashlib.sha256(("\n".join(genes) + "\n").encode()).hexdigest(),
        "n_group_means": len(unique),
        "n_delta_rows": len(delta_meta_frame),
        "donors": sorted(unique["donor"].unique().tolist()),
        "cell_types": selected_cell_types,
        "cytokines": selected_cytokines,
        "sources": list(matrices),
    }
    complete.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    logging.info("complete: %s", complete)


if __name__ == "__main__":
    main()
