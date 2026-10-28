#!/usr/bin/env python3
"""Build a small, balanced ST+HVG inference pilot from prepared SLE inputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp


def replace_with_symlink(source: Path, target: Path) -> None:
    if target.is_symlink() or target.exists():
        target.unlink()
    target.symlink_to(source.resolve())


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-prepared", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--n-donors", type=int, default=3)
    parser.add_argument(
        "--donors",
        default="",
        help="Optional comma-separated healthy donor IDs. Overrides --n-donors ranking.",
    )
    parser.add_argument("--max-cells-per-context", type=int, default=64)
    parser.add_argument(
        "--conditions-file",
        type=Path,
        help=(
            "Optional one-condition-per-line file. PBS must be present; output is rebuilt "
            "from identical PBS basal rows for every listed condition."
        ),
    )
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.n_donors < 1 or args.max_cells_per_context < 1:
        raise ValueError("n-donors and max-cells-per-context must be positive")

    source_input = args.source_prepared / "state_input" / "train_data.h5ad"
    source_reference = args.source_prepared / "reference_real.h5ad"
    source_mapping = args.source_prepared / "gene_mapping.tsv"
    source_summary = args.source_prepared / "prepare_summary.json"
    for path in (source_input, source_reference, source_mapping, source_summary):
        if not path.exists():
            raise FileNotFoundError(path)

    output_input_dir = args.outdir / "state_input"
    output_input = output_input_dir / "train_data.h5ad"
    if output_input.exists() and not args.force:
        raise FileExistsError(f"{output_input} exists; use --force to rebuild")
    args.outdir.mkdir(parents=True, exist_ok=True)
    output_input_dir.mkdir(exist_ok=True)

    adata = ad.read_h5ad(source_input, backed="r")
    required_obs = {"donor", "external_donor", "cell_type", "cytokine", "source_row"}
    missing = required_obs - set(adata.obs.columns)
    if missing:
        raise KeyError(f"prepared input is missing obs columns: {sorted(missing)}")

    obs = adata.obs.copy()
    category_specs = {
        column: (list(obs[column].cat.categories), bool(obs[column].cat.ordered))
        for column in obs.columns
        if isinstance(obs[column].dtype, pd.CategoricalDtype)
    }
    obs["_context"] = obs["donor"].astype(str)
    obs["_donor"] = obs["external_donor"].astype(str)
    obs["_cell_type"] = obs["cell_type"].astype(str)
    obs["_cytokine"] = obs["cytokine"].astype(str)
    pbs = obs[obs["_cytokine"].eq("PBS")]
    if pbs.empty:
        raise RuntimeError("prepared input contains no PBS rows")

    donor_rank = (
        pbs.groupby("_donor", observed=True)
        .agg(n_contexts=("_context", "nunique"), n_basal_cells=("source_row", "size"))
        .reset_index()
        .sort_values(["n_contexts", "n_basal_cells", "_donor"], ascending=[False, False, True])
    )
    requested_donors = [value.strip() for value in args.donors.split(",") if value.strip()]
    if requested_donors:
        available = set(donor_rank["_donor"].astype(str))
        missing_donors = sorted(set(requested_donors) - available)
        if missing_donors:
            raise ValueError(f"requested donors are absent from prepared input: {missing_donors}")
        selected_donors = requested_donors
    else:
        selected_donors = donor_rank.head(args.n_donors)["_donor"].tolist()
    expected_donors = len(requested_donors) if requested_donors else args.n_donors
    if len(selected_donors) < expected_donors:
        raise RuntimeError(f"requested {args.n_donors} donors but found {len(selected_donors)}")

    rng = np.random.default_rng(args.seed)
    selected_source_rows: dict[str, set[int]] = {}
    for context, frame in pbs[pbs["_donor"].isin(selected_donors)].groupby("_context", observed=True):
        source_rows = np.sort(frame["source_row"].astype(int).unique())
        take = min(len(source_rows), args.max_cells_per_context)
        chosen = np.sort(rng.choice(source_rows, size=take, replace=False))
        selected_source_rows[str(context)] = set(map(int, chosen))

    context_values = obs["_context"].to_numpy(dtype=str)
    donor_values = obs["_donor"].to_numpy(dtype=str)
    source_values = obs["source_row"].to_numpy(dtype=np.int64)
    selected_donor_set = set(selected_donors)
    keep = np.fromiter(
        (
            donor in selected_donor_set
            and int(source_row) in selected_source_rows.get(context, set())
            for context, donor, source_row in zip(context_values, donor_values, source_values)
        ),
        dtype=bool,
        count=len(obs),
    )
    pilot = adata[keep].to_memory()
    requested_conditions: list[str] | None = None
    if args.conditions_file:
        requested_conditions = [
            value.strip()
            for value in args.conditions_file.read_text().splitlines()
            if value.strip()
        ]
        if not requested_conditions or requested_conditions[0] != "PBS":
            raise ValueError("conditions-file must be nonempty and start with PBS")
        if len(requested_conditions) != len(set(requested_conditions)):
            raise ValueError("conditions-file contains duplicate conditions")
        categories = set(map(str, category_specs["cytokine"][0]))
        unsupported = sorted(set(requested_conditions) - categories)
        if unsupported:
            raise ValueError(f"conditions-file contains unsupported cytokines: {unsupported}")

        basal_mask = pilot.obs["cytokine"].astype(str).eq("PBS").to_numpy()
        basal = pilot[basal_mask].copy()
        x_blocks = [basal.X.copy() for _ in requested_conditions]
        if sp.issparse(basal.X):
            virtual_x = sp.vstack(x_blocks, format="csr", dtype=np.float32)
        else:
            virtual_x = np.concatenate(
                [np.asarray(block, dtype=np.float32) for block in x_blocks], axis=0
            )
        obs_blocks = []
        for condition in requested_conditions:
            frame = basal.obs.copy()
            frame["cytokine"] = pd.Categorical(
                np.repeat(condition, len(frame)),
                categories=category_specs["cytokine"][0],
                ordered=category_specs["cytokine"][1],
            )
            frame.index = [f"{index}__screen__{condition}" for index in frame.index]
            obs_blocks.append(frame)
        pilot = ad.AnnData(
            X=virtual_x,
            obs=pd.concat(obs_blocks, axis=0),
            var=basal.var.copy(),
        )
        pilot.obsm["X_hvg"] = pilot.X.copy()
    pilot.obs = pilot.obs.copy()
    sort_table = pd.DataFrame({
        "context": pilot.obs["donor"].astype(str).to_numpy(),
        "cytokine": pilot.obs["cytokine"].astype(str).to_numpy(),
        "source_row": pilot.obs["source_row"].astype(np.int64).to_numpy(),
        "position": np.arange(pilot.n_obs, dtype=np.int64),
    })
    order = sort_table.sort_values(
        ["context", "cytokine", "source_row", "position"], kind="mergesort"
    )["position"].to_numpy()
    pilot = pilot[order].copy()
    pilot.obs = pilot.obs.copy()
    for column, (categories, ordered) in category_specs.items():
        pilot.obs[column] = pd.Categorical(
            pilot.obs[column].astype(str), categories=categories, ordered=ordered
        )
    pilot.var = pilot.var.copy()
    pilot.var_names.name = None
    pilot.var["gene_name"] = pilot.var_names.astype(str)
    pilot.uns["log1p"] = {"base": None}

    audit_obs = pilot.obs.assign(
        _context=pilot.obs["donor"].astype(str),
        _cytokine=pilot.obs["cytokine"].astype(str),
        _cell_type=pilot.obs["cell_type"].astype(str),
    )
    counts = audit_obs.groupby(["_context", "_cytokine"], observed=True).size().unstack(fill_value=0)
    if counts.empty or not bool((counts.nunique(axis=1) == 1).all()):
        raise RuntimeError("PBS and cytokine rows do not use balanced basal templates")
    context_cell_types = audit_obs.groupby("_context", observed=True)["_cell_type"].nunique()
    if not bool((context_cell_types == 1).all()):
        raise RuntimeError("at least one context contains multiple cell types")
    group_keys = list(zip(audit_obs["_context"], audit_obs["_cytokine"]))
    closed: set[tuple[str, str]] = set()
    previous: tuple[str, str] | None = None
    for key in group_keys:
        if key != previous:
            if key in closed:
                raise RuntimeError(f"non-consecutive context/cytokine group after sorting: {key}")
            if previous is not None:
                closed.add(previous)
            previous = key

    pilot.uns["sle_st_hvg_delta_pilot"] = {
        "source_prepared": str(args.source_prepared.resolve()),
        "selected_healthy_donors": selected_donors,
        "max_cells_per_context": args.max_cells_per_context,
        "seed": args.seed,
        "design": "identical healthy basal cells cloned across PBS and every cytokine",
        "domain_mode": "unanchored",
    }
    pilot.write_h5ad(output_input, compression="gzip")

    replace_with_symlink(source_reference, args.outdir / "reference_real.h5ad")
    replace_with_symlink(source_mapping, args.outdir / "gene_mapping.tsv")

    contexts = sorted(pilot.obs["donor"].astype(str).unique())
    source_meta = json.loads(source_summary.read_text())
    dataset_name = "sle_state_hvg_c2_managed_vs_healthy_delta_pilot"
    toml_lines = [
        "[datasets]",
        f'{dataset_name} = "{output_input_dir.resolve()}"',
        "",
        "[training]",
        f'{dataset_name} = "train"',
        "",
        "[zeroshot]",
        *(f'"{dataset_name}.{context}" = "test"' for context in contexts),
        "",
        "[fewshot]",
        "",
    ]
    (args.outdir / "sle_state_external.toml").write_text("\n".join(toml_lines))

    for filename in ("selected_donor_metadata.tsv", "sampling_manifest.tsv"):
        source = args.source_prepared / filename
        if not source.exists():
            continue
        frame = pd.read_csv(source, sep="\t")
        donor_col = "donor_id" if "donor_id" in frame else None
        if donor_col:
            frame = frame[frame[donor_col].astype(str).isin(selected_donors)]
        frame.to_csv(args.outdir / filename, sep="\t", index=False)

    summary = {
        **source_meta,
        "pilot": True,
        "source_prepared": str(args.source_prepared.resolve()),
        "selected_healthy_donors": selected_donors,
        "n_selected_healthy_donors": len(selected_donors),
        "max_cells_per_context": args.max_cells_per_context,
        "n_virtual_rows": int(pilot.n_obs),
        "n_contexts": len(contexts),
        "n_conditions": int(pilot.obs["cytokine"].astype(str).nunique()),
        "min_cells_per_context_condition": int(counts.to_numpy().min()),
        "max_cells_per_context_condition": int(counts.to_numpy().max()),
        "balanced_templates": True,
        "consecutive_context_condition_groups": True,
        "domain_mode": "unanchored",
        "conditions": (
            requested_conditions
            if requested_conditions is not None
            else sorted(pilot.obs["cytokine"].astype(str).unique())
        ),
        "conditions_file": str(args.conditions_file.resolve()) if args.conditions_file else None,
    }
    (args.outdir / "prepare_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
