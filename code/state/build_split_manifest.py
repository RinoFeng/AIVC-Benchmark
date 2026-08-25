#!/usr/bin/env python3
"""
Build benchmark split manifests for State-style perturbation experiments.

Supported protocols:
  - in_distribution
  - fewshot
  - zeroshot
  - perturb_holdout

The manifest is protocol-agnostic JSON so it can be validated and reused
outside State. For `fewshot` and `zeroshot`, an optional State-compatible
TOML config is also written.
"""

from __future__ import annotations

import argparse
import json
import math
import random
from pathlib import Path
from typing import Iterable

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build split manifests for benchmark protocols.")
    parser.add_argument("--dataset-name", required=True, help="Logical dataset name, e.g. replogle.")
    parser.add_argument(
        "--metadata-path",
        required=True,
        help="Path to metadata source. Supported: .h5ad, .csv, .csv.gz, .parquet, .tsv, .tsv.gz",
    )
    parser.add_argument("--output-dir", required=True, help="Directory to write manifest and summaries.")
    parser.add_argument(
        "--protocol",
        required=True,
        choices=["in_distribution", "fewshot", "zeroshot", "perturb_holdout"],
    )
    parser.add_argument("--context-col", required=True, help="Context column, e.g. cell_line or donor.")
    parser.add_argument("--pert-col", required=True, help="Perturbation column, e.g. gene or drug.")
    parser.add_argument("--control-pert", default=None, help="Control perturbation label, e.g. non-targeting.")
    parser.add_argument(
        "--batch-col",
        default=None,
        help="Optional batch/source column. Stored in metadata and included in validation coverage checks.",
    )
    parser.add_argument(
        "--min-cells-per-combo",
        type=int,
        default=1,
        help="Minimum cells for a context x perturbation combo to be included.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=0,
        help="Random seed for perturbation/context sampling.",
    )
    parser.add_argument(
        "--state-dataset-dir",
        default=None,
        help="Dataset directory to place in generated State TOML. If omitted, no TOML is written unless "
        "it can be inferred from metadata-path parent.",
    )

    # In-distribution arguments.
    parser.add_argument(
        "--train-frac",
        type=float,
        default=0.7,
        help="Training fraction for in_distribution protocol.",
    )
    parser.add_argument(
        "--id-contexts",
        default=None,
        help="Optional comma-separated contexts for in_distribution. If omitted, use all contexts.",
    )

    # Few-shot arguments.
    parser.add_argument(
        "--target-contexts",
        default=None,
        help="Comma-separated target contexts for fewshot or zeroshot. If omitted for zeroshot, use all contexts.",
    )
    parser.add_argument(
        "--support-frac",
        type=float,
        default=None,
        help="Few-shot support fraction within each target context.",
    )
    parser.add_argument(
        "--val-frac",
        type=float,
        default=0.1,
        help="Validation fraction. For fewshot/perturb_holdout this is applied to remaining held-out perturbations.",
    )

    # Zeroshot arguments.
    parser.add_argument(
        "--val-contexts",
        default=None,
        help="Optional comma-separated contexts to mark as validation in zeroshot protocol.",
    )

    # Perturbation holdout arguments.
    parser.add_argument(
        "--holdout-frac",
        type=float,
        default=None,
        help="Global perturbation holdout fraction for perturb_holdout if --holdout-perts is not provided.",
    )
    parser.add_argument(
        "--holdout-perts",
        default=None,
        help="Optional comma-separated perturbations to hold out globally for perturb_holdout.",
    )

    return parser.parse_args()


def parse_csv_list(value: str | None) -> list[str]:
    if value is None:
        return []
    return [item.strip() for item in value.split(",") if item.strip()]


def infer_state_dataset_dir(metadata_path: Path, explicit: str | None) -> str | None:
    if explicit:
        return explicit
    if metadata_path.suffix == ".h5ad":
        return str(metadata_path.parent)
    return None


def read_obs_table(metadata_path: Path, columns: Iterable[str]) -> pd.DataFrame:
    suffixes = metadata_path.suffixes
    lower_name = metadata_path.name.lower()
    usecols = list(dict.fromkeys(columns))

    if lower_name.endswith(".h5ad"):
        import anndata as ad

        adata = ad.read_h5ad(metadata_path, backed="r")
        missing = [col for col in usecols if col not in adata.obs.columns]
        if missing:
            raise KeyError(f"Missing required columns in obs: {missing}")
        obs = adata.obs.loc[:, usecols].copy()
        obs.index = obs.index.astype(str)
        return obs.reset_index(names="obs_id")

    if lower_name.endswith(".csv") or lower_name.endswith(".csv.gz"):
        return pd.read_csv(metadata_path, usecols=usecols).reset_index(names="obs_id")

    if lower_name.endswith(".tsv") or lower_name.endswith(".tsv.gz"):
        return pd.read_csv(metadata_path, sep="\t", usecols=usecols).reset_index(names="obs_id")

    if lower_name.endswith(".parquet"):
        return pd.read_parquet(metadata_path, columns=usecols).reset_index(names="obs_id")

    raise ValueError(f"Unsupported metadata format: {metadata_path} with suffixes {suffixes}")


def ensure_fraction(name: str, value: float, lower: float = 0.0, upper: float = 1.0) -> None:
    if not (lower < value < upper):
        raise ValueError(f"{name} must satisfy {lower} < value < {upper}, got {value}")


def split_items(items: list[str], first_frac: float, second_frac_of_rest: float, rng: random.Random) -> tuple[list[str], list[str], list[str]]:
    if not items:
        return [], [], []

    values = list(items)
    rng.shuffle(values)

    n_total = len(values)
    n_first = max(1, min(n_total - 1, int(math.floor(n_total * first_frac)))) if n_total > 1 else 1
    remaining = n_total - n_first
    if remaining <= 0:
        return values[:n_first], [], []

    n_second = int(math.floor(remaining * second_frac_of_rest))
    if remaining >= 2 and n_second == 0:
        n_second = 1
    if n_second >= remaining:
        n_second = max(0, remaining - 1)

    first = values[:n_first]
    second = values[n_first : n_first + n_second]
    third = values[n_first + n_second :]
    return first, second, third


def split_obs_ids(obs_ids: list[str], train_frac: float, val_frac: float, rng: random.Random) -> tuple[list[str], list[str], list[str]]:
    if not obs_ids:
        return [], [], []

    values = list(obs_ids)
    rng.shuffle(values)

    n_total = len(values)
    if n_total == 1:
        return values, [], []

    n_train = int(math.floor(n_total * train_frac))
    n_train = max(1, min(n_total - 1, n_train))

    remaining = n_total - n_train
    if remaining == 1:
        return values[:n_train], [], values[n_train:]

    n_val = int(math.floor(n_total * val_frac))
    max_val = remaining - 1
    if n_val <= 0:
        n_val = 1
    n_val = min(n_val, max_val)

    train_ids = values[:n_train]
    val_ids = values[n_train : n_train + n_val]
    test_ids = values[n_train + n_val :]
    return train_ids, val_ids, test_ids


def assign_combo_split(combo: pd.Series, manifest: dict) -> str:
    protocol = manifest["protocol"]
    context = combo["context"]
    perturbation = combo["perturbation"]

    if protocol == "fewshot":
        targets = manifest["splits"]["target_contexts"]
        if context not in targets:
            return "train"
        spec = targets[context]
        if perturbation == manifest["columns"]["control_pert"]:
            return "control"
        if perturbation in spec["support_perts"]:
            return "train"
        if perturbation in spec["val_perts"]:
            return "val"
        if perturbation in spec["test_perts"]:
            return "test"
        return "excluded"

    if protocol == "in_distribution":
        random_split = manifest["splits"]["in_distribution"]
        if context not in random_split["contexts"]:
            return "excluded"
        return "mixed"

    if protocol == "zeroshot":
        zero = manifest["splits"]["zeroshot_contexts"]
        if perturbation == manifest["columns"]["control_pert"] and context in zero.get("test", []) + zero.get("val", []):
            return "control"
        if context in zero.get("val", []):
            return "val"
        if context in zero.get("test", []):
            return "test"
        return "train"

    if protocol == "perturb_holdout":
        holdout = manifest["splits"]["perturbation_holdout"]
        if perturbation == manifest["columns"]["control_pert"]:
            return "control"
        if perturbation in holdout["val_perts"]:
            return "val"
        if perturbation in holdout["test_perts"]:
            return "test"
        return "train"

    raise ValueError(f"Unsupported protocol: {protocol}")


def build_combo_summary(obs: pd.DataFrame, context_col: str, pert_col: str, batch_col: str | None) -> pd.DataFrame:
    group_cols = [context_col, pert_col]
    aggregations = {"obs_id": "size"}
    if batch_col:
        aggregations[batch_col] = pd.Series.nunique

    combo = obs.groupby(group_cols, dropna=False).agg(aggregations).reset_index()
    combo = combo.rename(
        columns={
            context_col: "context",
            pert_col: "perturbation",
            "obs_id": "n_cells",
            batch_col: "n_batches",
        }
    )
    if "n_batches" not in combo.columns:
        combo["n_batches"] = pd.NA
    return combo


def build_fewshot_manifest(
    dataset_name: str,
    obs: pd.DataFrame,
    args: argparse.Namespace,
    output_dir: Path,
) -> dict:
    ensure_fraction("support-frac", args.support_frac)
    if not (0.0 <= args.val_frac < 1.0):
        raise ValueError(f"val-frac must satisfy 0 <= value < 1, got {args.val_frac}")

    contexts = parse_csv_list(args.target_contexts)
    if not contexts:
        raise ValueError("--target-contexts is required for fewshot")

    rng = random.Random(args.seed)
    per_context: dict[str, dict[str, list[str] | float | int]] = {}

    for context in contexts:
        subset = obs[obs[args.context_col].astype(str) == context]
        if subset.empty:
            raise ValueError(f"Target context {context!r} not found in metadata")

        perturbations = subset[args.pert_col].astype(str).unique().tolist()
        if args.control_pert and args.control_pert in perturbations:
            perturbations.remove(args.control_pert)
        perturbations = sorted(perturbations)
        if len(perturbations) < 2:
            raise ValueError(f"Context {context!r} has too few perturbations after control removal")

        support, val, test = split_items(perturbations, args.support_frac, args.val_frac, rng)
        per_context[context] = {
            "support_frac_requested": args.support_frac,
            "support_perts": sorted(support),
            "val_perts": sorted(val),
            "test_perts": sorted(test),
            "n_total_perts": len(perturbations),
            "n_support_perts": len(support),
            "n_val_perts": len(val),
            "n_test_perts": len(test),
        }

    manifest = {
        "manifest_version": 1,
        "dataset_name": dataset_name,
        "protocol": "fewshot",
        "seed": args.seed,
        "source": {"metadata_path": str(Path(args.metadata_path).resolve())},
        "columns": {
            "context_col": args.context_col,
            "pert_col": args.pert_col,
            "batch_col": args.batch_col,
            "control_pert": args.control_pert,
        },
        "filters": {"min_cells_per_combo": args.min_cells_per_combo},
        "splits": {"target_contexts": per_context},
    }
    return manifest


def build_in_distribution_manifest(
    dataset_name: str,
    obs: pd.DataFrame,
    args: argparse.Namespace,
    output_dir: Path,
) -> dict:
    ensure_fraction("train-frac", args.train_frac)
    if not (0.0 < args.val_frac < 1.0):
        raise ValueError(f"val-frac must satisfy 0 < value < 1, got {args.val_frac}")
    if args.train_frac + args.val_frac >= 1.0:
        raise ValueError("train-frac + val-frac must be < 1.0 for in_distribution")

    contexts = parse_csv_list(args.id_contexts)
    if not contexts:
        contexts = sorted(obs[args.context_col].astype(str).unique().tolist())

    missing = sorted(set(contexts) - set(obs[args.context_col].astype(str).unique().tolist()))
    if missing:
        raise ValueError(f"In-distribution contexts not found in metadata: {missing}")

    manifest = {
        "manifest_version": 1,
        "dataset_name": dataset_name,
        "protocol": "in_distribution",
        "seed": args.seed,
        "split_unit": "obs",
        "source": {"metadata_path": str(Path(args.metadata_path).resolve())},
        "columns": {
            "context_col": args.context_col,
            "pert_col": args.pert_col,
            "batch_col": args.batch_col,
            "control_pert": args.control_pert,
        },
        "filters": {"min_cells_per_combo": args.min_cells_per_combo},
        "splits": {
            "in_distribution": {
                "contexts": sorted(contexts),
                "train_frac_requested": args.train_frac,
                "val_frac_requested": args.val_frac,
                "test_frac_requested": 1.0 - args.train_frac - args.val_frac,
                "split_strategy": "random_obs_within_context_perturbation_combo",
            }
        },
    }
    return manifest


def build_zeroshot_manifest(
    dataset_name: str,
    obs: pd.DataFrame,
    args: argparse.Namespace,
    output_dir: Path,
) -> dict:
    all_contexts = sorted(obs[args.context_col].astype(str).unique().tolist())
    target_contexts = parse_csv_list(args.target_contexts) or all_contexts
    val_contexts = parse_csv_list(args.val_contexts)

    missing = sorted(set(target_contexts + val_contexts) - set(all_contexts))
    if missing:
        raise ValueError(f"Contexts not found in metadata: {missing}")

    test_contexts = [ctx for ctx in target_contexts if ctx not in val_contexts]
    train_contexts = [ctx for ctx in all_contexts if ctx not in set(test_contexts + val_contexts)]
    if not test_contexts and not val_contexts:
        raise ValueError("Zeroshot requires at least one val or test context")
    if not train_contexts:
        raise ValueError("Zeroshot split would leave no training contexts")

    manifest = {
        "manifest_version": 1,
        "dataset_name": dataset_name,
        "protocol": "zeroshot",
        "seed": args.seed,
        "source": {"metadata_path": str(Path(args.metadata_path).resolve())},
        "columns": {
            "context_col": args.context_col,
            "pert_col": args.pert_col,
            "batch_col": args.batch_col,
            "control_pert": args.control_pert,
        },
        "filters": {"min_cells_per_combo": args.min_cells_per_combo},
        "splits": {
            "zeroshot_contexts": {
                "train": train_contexts,
                "val": sorted(val_contexts),
                "test": sorted(test_contexts),
            }
        },
    }
    return manifest


def build_perturb_holdout_manifest(
    dataset_name: str,
    obs: pd.DataFrame,
    args: argparse.Namespace,
    output_dir: Path,
) -> dict:
    perturbations = sorted(obs[args.pert_col].astype(str).unique().tolist())
    if args.control_pert and args.control_pert in perturbations:
        perturbations.remove(args.control_pert)

    if args.holdout_perts:
        heldout = sorted(parse_csv_list(args.holdout_perts))
        missing = sorted(set(heldout) - set(perturbations))
        if missing:
            raise ValueError(f"Held-out perturbations not found in metadata: {missing}")
    else:
        if args.holdout_frac is None:
            raise ValueError("perturb_holdout requires either --holdout-perts or --holdout-frac")
        ensure_fraction("holdout-frac", args.holdout_frac)
        rng = random.Random(args.seed)
        heldout = list(perturbations)
        rng.shuffle(heldout)
        n_holdout = max(1, min(len(heldout) - 1, int(math.floor(len(heldout) * args.holdout_frac))))
        heldout = sorted(heldout[:n_holdout])

    rng = random.Random(args.seed)
    heldout_copy = list(heldout)
    rng.shuffle(heldout_copy)
    n_val = int(math.floor(len(heldout_copy) * args.val_frac))
    if len(heldout_copy) >= 2 and n_val == 0:
        n_val = 1
    if n_val >= len(heldout_copy):
        n_val = max(0, len(heldout_copy) - 1)

    val_perts = sorted(heldout_copy[:n_val])
    test_perts = sorted(heldout_copy[n_val:])
    train_perts = sorted(set(perturbations) - set(heldout))

    manifest = {
        "manifest_version": 1,
        "dataset_name": dataset_name,
        "protocol": "perturb_holdout",
        "seed": args.seed,
        "source": {"metadata_path": str(Path(args.metadata_path).resolve())},
        "columns": {
            "context_col": args.context_col,
            "pert_col": args.pert_col,
            "batch_col": args.batch_col,
            "control_pert": args.control_pert,
        },
        "filters": {"min_cells_per_combo": args.min_cells_per_combo},
        "splits": {
            "perturbation_holdout": {
                "train_perts": train_perts,
                "val_perts": val_perts,
                "test_perts": test_perts,
            }
        },
    }
    return manifest


def materialize_combo_summary(obs: pd.DataFrame, manifest: dict, args: argparse.Namespace) -> pd.DataFrame:
    combo = build_combo_summary(obs, args.context_col, args.pert_col, args.batch_col)
    combo = combo[combo["n_cells"] >= args.min_cells_per_combo].copy()
    combo["context"] = combo["context"].astype(str)
    combo["perturbation"] = combo["perturbation"].astype(str)
    combo["split"] = combo.apply(assign_combo_split, axis=1, manifest=manifest)
    combo = combo.sort_values(["split", "context", "perturbation"]).reset_index(drop=True)
    return combo


def materialize_obs_assignments(obs: pd.DataFrame, manifest: dict, args: argparse.Namespace) -> pd.DataFrame:
    if manifest["protocol"] != "in_distribution":
        raise ValueError("obs assignments are only used for in_distribution protocol")

    rng = random.Random(args.seed)
    contexts = set(manifest["splits"]["in_distribution"]["contexts"])
    subset = obs[obs[args.context_col].astype(str).isin(contexts)].copy()
    assignments: list[dict[str, str | int]] = []

    for (context, perturbation), group in subset.groupby([args.context_col, args.pert_col], dropna=False):
        if len(group) < args.min_cells_per_combo:
            continue
        obs_ids = group["obs_id"].astype(str).tolist()
        train_ids, val_ids, test_ids = split_obs_ids(obs_ids, args.train_frac, args.val_frac, rng)
        for split_name, ids in (("train", train_ids), ("val", val_ids), ("test", test_ids)):
            for obs_id in ids:
                assignments.append(
                    {
                        "obs_id": obs_id,
                        "context": str(context),
                        "perturbation": str(perturbation),
                        "split": split_name,
                    }
                )

    assignment_df = pd.DataFrame(assignments)
    if assignment_df.empty:
        raise ValueError("No obs assignments were produced; check context filters or min_cells_per_combo")
    return assignment_df.sort_values(["split", "context", "perturbation", "obs_id"]).reset_index(drop=True)


def summarize_obs_assignments(assignment_df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    combo_counts = (
        assignment_df.groupby(["context", "perturbation", "split"])
        .size()
        .unstack(fill_value=0)
        .reset_index()
    )
    for col in ("train", "val", "test"):
        if col not in combo_counts.columns:
            combo_counts[col] = 0
    combo_counts["n_cells"] = combo_counts[["train", "val", "test"]].sum(axis=1)
    split_cell_counts = assignment_df["split"].value_counts().sort_index().astype(int).to_dict()
    split_combo_counts = {
        split: int((combo_counts[split] > 0).sum())
        for split in ("train", "val", "test")
    }
    summary = {
        "split_cell_counts": split_cell_counts,
        "split_combo_counts": split_combo_counts,
    }
    return combo_counts.sort_values(["context", "perturbation"]).reset_index(drop=True), summary


def summarize_manifest(manifest: dict, combo: pd.DataFrame) -> dict:
    split_counts = combo.groupby("split")["n_cells"].sum().to_dict()
    combo_counts = combo["split"].value_counts(dropna=False).to_dict()
    context_counts = combo.groupby(["split", "context"])["perturbation"].nunique().reset_index()

    context_summary: dict[str, dict[str, int]] = {}
    for _, row in context_counts.iterrows():
        context_summary.setdefault(row["context"], {})[row["split"]] = int(row["perturbation"])

    return {
        "dataset_name": manifest["dataset_name"],
        "protocol": manifest["protocol"],
        "seed": manifest["seed"],
        "split_cell_counts": {k: int(v) for k, v in split_counts.items()},
        "split_combo_counts": {k: int(v) for k, v in combo_counts.items()},
        "context_summary": context_summary,
    }


def render_state_toml(manifest: dict, state_dataset_dir: str) -> str:
    lines = []
    dataset_name = manifest["dataset_name"]

    lines.append("[datasets]")
    lines.append(f'{dataset_name} = "{state_dataset_dir}"')
    lines.append("")
    lines.append("[training]")
    lines.append(f'{dataset_name} = "train"')
    lines.append("")
    lines.append("[zeroshot]")

    if manifest["protocol"] == "zeroshot":
        zero = manifest["splits"]["zeroshot_contexts"]
        for context in zero.get("val", []):
            lines.append(f'"{dataset_name}.{context}" = "val"')
        for context in zero.get("test", []):
            lines.append(f'"{dataset_name}.{context}" = "test"')
    lines.append("")
    lines.append("[fewshot]")

    if manifest["protocol"] == "fewshot":
        for context, spec in manifest["splits"]["target_contexts"].items():
            lines.append("")
            lines.append(f'[fewshot."{dataset_name}.{context}"]')
            val = json.dumps(spec["val_perts"], ensure_ascii=True)
            test = json.dumps(spec["test_perts"], ensure_ascii=True)
            lines.append(f"val = {val}")
            lines.append(f"test = {test}")
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    metadata_path = Path(args.metadata_path)
    required_cols = [args.context_col, args.pert_col]
    if args.batch_col:
        required_cols.append(args.batch_col)
    obs = read_obs_table(metadata_path, required_cols)

    for col in required_cols:
        obs[col] = obs[col].astype(str)

    builders = {
        "in_distribution": build_in_distribution_manifest,
        "fewshot": build_fewshot_manifest,
        "zeroshot": build_zeroshot_manifest,
        "perturb_holdout": build_perturb_holdout_manifest,
    }
    manifest = builders[args.protocol](args.dataset_name, obs, args, output_dir)

    stem = f"{args.dataset_name}_{args.protocol}_seed{args.seed}"
    manifest_path = output_dir / f"{stem}_manifest.json"
    summary_path = output_dir / f"{stem}_summary.json"

    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    if args.protocol == "in_distribution":
        assignment_df = materialize_obs_assignments(obs, manifest, args)
        combo_counts, split_summary = summarize_obs_assignments(assignment_df)
        summary = {
            "dataset_name": manifest["dataset_name"],
            "protocol": manifest["protocol"],
            "seed": manifest["seed"],
            "contexts": manifest["splits"]["in_distribution"]["contexts"],
            **split_summary,
        }
        assignment_path = output_dir / f"{stem}_obs_assignments.csv"
        combo_path = output_dir / f"{stem}_combo_split_counts.csv"
        assignment_df.to_csv(assignment_path, index=False)
        combo_counts.to_csv(combo_path, index=False)
        summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
        print(f"[write] obs_assignments={assignment_path}")
        print(f"[write] combo_split_counts={combo_path}")
    else:
        combo = materialize_combo_summary(obs, manifest, args)
        summary = summarize_manifest(manifest, combo)
        combo_path = output_dir / f"{stem}_combo_summary.csv"
        combo.to_csv(combo_path, index=False)
        summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
        print(f"[write] combo_summary={combo_path}")

    state_dataset_dir = infer_state_dataset_dir(metadata_path, args.state_dataset_dir)
    if state_dataset_dir and args.protocol in {"fewshot", "zeroshot"}:
        toml_path = output_dir / f"{stem}.toml"
        toml_path.write_text(render_state_toml(manifest, state_dataset_dir) + "\n")
        print(f"[write] state_toml={toml_path}")

    print(f"[write] manifest={manifest_path}")
    print(f"[write] summary={summary_path}")
    print(
        "[summary] "
        f"protocol={summary['protocol']} "
        f"split_cells={summary['split_cell_counts']} "
        f"split_combos={summary['split_combo_counts']}"
    )


if __name__ == "__main__":
    main()
