#!/usr/bin/env python3
"""Build original and adapter-roundtrip held-out Parse inputs for ST+SE stress tests."""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
import torch

from stse_latent_adapter_utils import apply_adapter, inverse_adapter, load_adapter


CONDITIONS = "PBS,IFN-alpha1,IFN-beta,IFN-omega,IFN-gamma,BAFF,APRIL,IL-6,IL-10,IL-21,TNF-alpha,GM-CSF,EGF"


def write_variant(
    root: Path, name: str, latent: np.ndarray, donor: np.ndarray, cell_type: np.ndarray,
    source_rows: np.ndarray, genes: list[str], conditions: list[str],
    batch_categories: list[str], pert_categories: list[str],
) -> dict:
    outdir = root / name
    data_dir = outdir / "state_input"
    data_dir.mkdir(parents=True, exist_ok=True)
    repeat = np.concatenate([np.arange(len(latent)) for _ in conditions])
    condition_values = np.concatenate([np.repeat(condition, len(latent)) for condition in conditions])
    # Sort by donor and condition so consecutive loading sees closed groups only once.
    frame = pd.DataFrame({
        "donor": donor[repeat], "cell_type": cell_type[repeat],
        "cytokine": condition_values, "source_row": source_rows[repeat],
        "latent_row": repeat,
    })
    condition_order = {value: idx for idx, value in enumerate(conditions)}
    frame["_condition_order"] = frame.cytokine.map(condition_order)
    order = frame.sort_values(["donor", "_condition_order", "source_row"], kind="mergesort").index.to_numpy()
    frame = frame.iloc[order].drop(columns="_condition_order").copy()
    frame.index = [f"stress_{idx:08d}" for idx in range(len(frame))]
    frame["donor"] = pd.Categorical(frame.donor.astype(str), categories=sorted(set(donor)))
    frame["cell_type"] = pd.Categorical(frame.cell_type.astype(str), categories=batch_categories)
    frame["cytokine"] = pd.Categorical(frame.cytokine.astype(str), categories=pert_categories)
    output = ad.AnnData(
        X=sp.csr_matrix((len(frame), len(genes)), dtype=np.float32),
        obs=frame,
        var=pd.DataFrame(index=pd.Index(genes)),
    )
    output.var_names.name = None
    output.var["gene_name"] = output.var_names.astype(str)
    output.obsm["X_state"] = latent[repeat][order].astype(np.float32)
    output.uns["log1p"] = {"base": None}
    output.write_h5ad(data_dir / "train_data.h5ad", compression="gzip")
    contexts = sorted(set(donor))
    dataset = f"parse_stse_stress_{name}"
    lines = ["[datasets]", f'{dataset} = "{data_dir.resolve()}"', "", "[training]",
             f'{dataset} = "train"', "", "[zeroshot]",
             *(f'"{dataset}.{context}" = "test"' for context in contexts), "", "[fewshot]", ""]
    (outdir / "stress_state.toml").write_text("\n".join(lines))
    return {"variant": name, "h5ad": str((data_dir / "train_data.h5ad").resolve()), "n_rows": len(frame)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-reference", type=Path, required=True)
    parser.add_argument("--source-run", type=Path, required=True)
    parser.add_argument("--adapter", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--max-cells-per-donor-celltype", type=int, default=64)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    conditions = CONDITIONS.split(",")
    adapter = load_adapter(args.adapter)
    reference = ad.read_h5ad(args.parse_reference)
    values = np.asarray(reference.X, dtype=np.float32)
    obs = reference.obs.copy()
    keep = obs.cytokine.astype(str).eq("PBS").to_numpy()
    values, obs = values[keep], obs.loc[keep].copy()
    donor = obs.donor.astype(str).to_numpy(); cell_type = obs.cell_type.astype(str).to_numpy()
    source_rows = np.arange(len(obs), dtype=np.int64)
    rng = np.random.default_rng(args.seed)
    selected = []
    for key in sorted(set(zip(donor, cell_type))):
        rows = np.flatnonzero((donor == key[0]) & (cell_type == key[1]))
        selected.extend(np.sort(rng.choice(rows, min(len(rows), args.max_cells_per_donor_celltype), replace=False)))
    selected = np.asarray(selected, dtype=np.int64)
    values, donor, cell_type, source_rows = values[selected], donor[selected], cell_type[selected], source_rows[selected]
    stressed = inverse_adapter(values, cell_type, adapter)
    recovered = apply_adapter(stressed, cell_type, adapter)
    relative = np.linalg.norm(recovered - values, axis=1) / np.maximum(np.linalg.norm(values, axis=1), 1e-12)
    with (args.source_run / "var_dims.pkl").open("rb") as handle:
        genes = list(map(str, pickle.load(handle)["gene_names"]))
    batch = list(map(str, torch.load(args.source_run / "batch_onehot_map.torch", map_location="cpu", weights_only=False)))
    perturbations = list(map(str, torch.load(args.source_run / "pert_onehot_map.pt", map_location="cpu", weights_only=False)))
    manifests = [
        write_variant(args.outdir, name, latent, donor, cell_type, source_rows, genes, conditions, batch, perturbations)
        for name, latent in (("original", values), ("recovered", recovered))
    ]
    summary = {
        "adapter": str(args.adapter.resolve()), "method": str(adapter["method"]),
        "design": "held-out Parse PBS -> inverse adapter -> forward adapter -> frozen model",
        "n_input_cells": int(len(values)), "donors": sorted(set(donor)),
        "median_relative_input_recovery_error": float(np.median(relative)),
        "max_relative_input_recovery_error": float(np.max(relative)), "variants": manifests,
    }
    (args.outdir / "model_stress_input_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
