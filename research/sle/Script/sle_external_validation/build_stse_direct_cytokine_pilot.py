#!/usr/bin/env python3
"""Build a balanced ST+SE cytokine-screen pilot with a frozen latent adapter."""

from __future__ import annotations

import argparse
import hashlib
import json
import pickle
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
import torch

from stse_latent_adapter_utils import apply_adapter, load_adapter


DEFAULT_CONDITIONS = (
    "PBS,IFN-alpha1,IFN-beta,IFN-omega,IFN-gamma,BAFF,APRIL,"
    "IL-6,IL-10,IL-21,TNF-alpha,GM-CSF,EGF"
)


def parse_csv(value: str) -> list[str]:
    return [item.strip() for item in value.split(",") if item.strip()]


def categorical(values: list[str] | np.ndarray, categories: list[str]) -> pd.Categorical:
    return pd.Categorical(np.asarray(values, dtype=str), categories=categories)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-h5ad", type=Path, required=True)
    parser.add_argument("--source-run", type=Path, required=True)
    parser.add_argument("--adapter", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--donors", required=True)
    parser.add_argument("--cell-types", required=True)
    parser.add_argument("--conditions", default=DEFAULT_CONDITIONS)
    parser.add_argument(
        "--selected-base-cache",
        type=Path,
        help="Optional cohort-specific cache of the selected healthy basal cells.",
    )
    parser.add_argument("--source-cohort", default="2.0")
    parser.add_argument("--max-cells-per-context", type=int, default=64)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    donors = parse_csv(args.donors)
    cell_types = parse_csv(args.cell_types)
    conditions = parse_csv(args.conditions)
    if not donors or not cell_types or not conditions or conditions[0] != "PBS":
        raise ValueError("donors/cell-types must be nonempty and conditions must start with PBS")
    args.outdir.mkdir(parents=True, exist_ok=True)
    input_dir = args.outdir / "state_input"
    input_dir.mkdir(exist_ok=True)
    output = input_dir / "train_data.h5ad"
    if output.exists() and not args.force:
        raise FileExistsError(f"{output} exists; use --force to rebuild")

    batch_map = torch.load(args.source_run / "batch_onehot_map.torch", map_location="cpu", weights_only=False)
    pert_map = torch.load(args.source_run / "pert_onehot_map.pt", map_location="cpu", weights_only=False)
    batch_categories = list(map(str, batch_map.keys()))
    pert_categories = list(map(str, pert_map.keys()))
    missing_cell_types = sorted(set(cell_types) - set(batch_categories))
    missing_conditions = sorted(set(conditions) - set(pert_categories))
    if missing_cell_types or missing_conditions:
        raise ValueError(
            f"model map mismatch: missing cell types={missing_cell_types}, conditions={missing_conditions}"
        )

    with (args.source_run / "var_dims.pkl").open("rb") as handle:
        var_dims = pickle.load(handle)
    model_genes = list(map(str, var_dims["gene_names"]))
    source = ad.read_h5ad(args.source_h5ad, backed="r")
    if list(map(str, source.var_names)) != model_genes:
        raise ValueError("source gene order differs from the frozen ST+SE output gene order")
    required = {"Processing_Cohort", "analysis_state", "donor_id", "mapped_cell_type"}
    missing = required - set(source.obs.columns)
    if missing:
        raise KeyError(f"source obs missing columns: {sorted(missing)}")

    obs = source.obs.copy()
    cohort = obs["Processing_Cohort"].astype(str).to_numpy()
    state = obs["analysis_state"].astype(str).to_numpy()
    donor = obs["donor_id"].astype(str).to_numpy()
    cell_type = obs["mapped_cell_type"].astype(str).to_numpy()
    rng = np.random.default_rng(args.seed)
    selected_rows: list[int] = []
    sampling_rows: list[dict] = []
    for donor_id in donors:
        for label in cell_types:
            rows = np.flatnonzero(
                (cohort == args.source_cohort)
                & (state == "healthy")
                & (donor == donor_id)
                & (cell_type == label)
            )
            if len(rows) == 0:
                raise RuntimeError(f"no healthy rows for donor={donor_id}, cell_type={label}")
            n = min(len(rows), args.max_cells_per_context)
            chosen = np.sort(rng.choice(rows, size=n, replace=False))
            selected_rows.extend(chosen.tolist())
            sampling_rows.append({
                "donor_id": donor_id, "cell_type": label,
                "n_available": int(len(rows)), "n_selected": int(n),
            })
    selected_rows_array = np.asarray(selected_rows, dtype=np.int64)
    cache_contract = {
        "source_h5ad": str(args.source_h5ad.resolve()),
        "selected_donors": donors,
        "cell_types": cell_types,
        "source_cohort": args.source_cohort,
        "max_cells_per_context": args.max_cells_per_context,
        "seed": args.seed,
        "selected_source_rows": selected_rows_array.tolist(),
    }
    cache_contract_json = json.dumps(cache_contract, sort_keys=True)
    selected = None
    if args.selected_base_cache and args.selected_base_cache.exists():
        cached = ad.read_h5ad(args.selected_base_cache)
        if str(cached.uns.get("stse_selected_base_cache", "")) != cache_contract_json:
            raise ValueError(
                f"selected base cache contract mismatch: {args.selected_base_cache}"
            )
        selected = cached
    if selected is None:
        selected = source[selected_rows_array].to_memory()
        selected.uns["stse_selected_base_cache"] = cache_contract_json
        if args.selected_base_cache:
            args.selected_base_cache.parent.mkdir(parents=True, exist_ok=True)
            selected.write_h5ad(args.selected_base_cache, compression="lzf")
    latent = np.asarray(selected.obsm["X_state"], dtype=np.float32)
    selected_ct = selected.obs["mapped_cell_type"].astype(str).to_numpy()
    adapter = load_adapter(args.adapter)
    adapted = apply_adapter(latent, selected_ct, adapter)
    if not np.isfinite(adapted).all():
        raise RuntimeError("adapter produced non-finite latent values")

    repeat_indices: list[int] = []
    virtual_obs: list[dict] = []
    selected_obs = selected.obs.copy()
    selected_donor = selected_obs["donor_id"].astype(str).to_numpy()
    selected_cell_type = selected_obs["mapped_cell_type"].astype(str).to_numpy()
    selected_source_row = selected_obs["source_row"].astype(int).to_numpy()
    contexts: list[str] = []
    for donor_id in donors:
        for label in cell_types:
            cohort_tag = args.source_cohort.removesuffix(".0")
            context = f"SLEEXT_C{cohort_tag}_healthy_{donor_id}__{label.replace(' ', '_').replace('/', '_')}"
            contexts.append(context)
            local = np.flatnonzero((selected_donor == donor_id) & (selected_cell_type == label))
            for condition in conditions:
                repeat_indices.extend(local.tolist())
                virtual_obs.extend({
                    "donor": context,
                    "external_donor": donor_id,
                    "cell_type": label,
                    "cytokine": condition,
                    "source_row": int(selected_source_row[index]),
                    "Processing_Cohort": args.source_cohort,
                    "analysis_state": "healthy",
                    "adapter_method": str(adapter["method"]),
                } for index in local)
    repeat = np.asarray(repeat_indices, dtype=np.int64)
    expression = selected.X[repeat]
    if not sp.issparse(expression):
        expression = sp.csr_matrix(np.asarray(expression, dtype=np.float32))
    else:
        expression = expression.tocsr().astype(np.float32)
    output_obs = pd.DataFrame(virtual_obs)
    output_obs.index = pd.Index([f"virtual_{index:08d}" for index in range(len(output_obs))])
    output_obs["donor"] = categorical(output_obs["donor"], contexts)
    output_obs["external_donor"] = categorical(output_obs["external_donor"], donors)
    output_obs["cell_type"] = categorical(output_obs["cell_type"], batch_categories)
    output_obs["cytokine"] = categorical(output_obs["cytokine"], pert_categories)
    output_obs["Processing_Cohort"] = categorical(output_obs["Processing_Cohort"], [args.source_cohort])
    output_obs["analysis_state"] = categorical(output_obs["analysis_state"], ["healthy"])

    result = ad.AnnData(X=expression, obs=output_obs, var=pd.DataFrame(index=pd.Index(model_genes)))
    result.var_names.name = None
    result.var["gene_name"] = result.var_names.astype(str)
    result.obsm["X_state"] = adapted[repeat].astype(np.float32)
    result.uns["log1p"] = {"base": None}
    result.uns["stse_external_pilot"] = {
        "source_h5ad": str(args.source_h5ad.resolve()),
        "adapter": str(args.adapter.resolve()),
        "adapter_sha256": sha256(args.adapter),
        "adapter_method": str(adapter["method"]),
        "selected_donors": donors,
        "cell_types": cell_types,
        "conditions": conditions,
        "design": "identical healthy basal cells cloned across PBS and cytokines",
        "seed": args.seed,
    }
    result.write_h5ad(output, compression="gzip")

    cohort_tag = args.source_cohort.removesuffix(".0")
    dataset_name = f"sle_stse_c{cohort_tag}_{str(adapter['method'])}_pilot"
    toml = [
        "[datasets]", f'{dataset_name} = "{input_dir.resolve()}"', "",
        "[training]", f'{dataset_name} = "train"', "", "[zeroshot]",
        *(f'"{dataset_name}.{context}" = "test"' for context in contexts),
        "", "[fewshot]", "",
    ]
    (args.outdir / "sle_state_external.toml").write_text("\n".join(toml))
    pd.DataFrame(sampling_rows).to_csv(args.outdir / "sampling_manifest.tsv", sep="\t", index=False)
    counts = output_obs.groupby(["donor", "cytokine"], observed=True).size()
    summary = {
        "source_h5ad": str(args.source_h5ad.resolve()),
        "adapter": str(args.adapter.resolve()),
        "adapter_method": str(adapter["method"]),
        "selected_donors": donors,
        "n_donors": len(donors), "n_cell_types": len(cell_types),
        "n_conditions": len(conditions), "n_contexts": len(contexts),
        "n_virtual_rows": int(result.n_obs), "n_genes": int(result.n_vars),
        "latent_dim": int(result.obsm["X_state"].shape[1]),
        "min_cells_per_context_condition": int(counts.min()),
        "max_cells_per_context_condition": int(counts.max()),
        "balanced_condition_templates": bool(counts.groupby(level=0).nunique().eq(1).all()),
        "selected_base_cache": str(args.selected_base_cache) if args.selected_base_cache else None,
    }
    (args.outdir / "prepare_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
