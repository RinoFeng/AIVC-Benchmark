#!/usr/bin/env python3
"""Build original/recovered Parse inputs for a frozen low-dimensional adapter stress test."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from build_parse_hurdle_quantile_model_stress_inputs import write_variant
from lowdim_adapter_utils import inverse_transform_values, load_adapter, transform_values


DEFAULT_CONDITIONS = (
    "PBS,IFN-alpha1,IFN-beta,IFN-omega,IFN-gamma,BAFF,APRIL,"
    "IL-6,IL-10,IL-21,TNF-alpha,GM-CSF,EGF"
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parse-stress-cache", type=Path, required=True)
    parser.add_argument("--adapter", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--all-cytokines", type=Path, required=True)
    parser.add_argument("--all-cell-types", type=Path, required=True)
    parser.add_argument("--conditions", default=DEFAULT_CONDITIONS)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    cache = np.load(args.parse_stress_cache, allow_pickle=False)
    adapter = load_adapter(args.adapter)
    pbs = cache["cytokine"].astype(str) == "PBS"
    original = cache["values"][pbs].astype(np.float32)
    donors = cache["donor"][pbs].astype(str)
    cell_types = cache["cell_type"][pbs].astype(str)
    source_rows = cache["source_row"][pbs].astype(np.int64)
    stressed, inverse_audit = inverse_transform_values(original, cell_types, adapter)
    recovered, forward_audit = transform_values(stressed, cell_types, adapter)
    pd.DataFrame(inverse_audit).to_csv(
        args.outdir / "inverse_stress_audit.tsv", sep="\t", index=False
    )
    pd.DataFrame(forward_audit).to_csv(
        args.outdir / "forward_recovery_audit.tsv", sep="\t", index=False
    )
    input_error = np.linalg.norm(recovered - original, axis=1)
    original_norm = np.linalg.norm(original, axis=1)
    input_summary = {
        "median_relative_input_recovery_error": float(
            np.median(input_error / np.maximum(original_norm, 1e-12))
        ),
        "max_relative_input_recovery_error": float(
            np.max(input_error / np.maximum(original_norm, 1e-12))
        ),
        "fraction_recovered_values_different": float(np.mean(recovered != original)),
        "fraction_stressed_values_negative": float(np.mean(stressed < 0)),
    }
    (args.outdir / "input_recovery_summary.json").write_text(
        json.dumps(input_summary, indent=2, ensure_ascii=False) + "\n"
    )
    conditions = [value.strip() for value in args.conditions.split(",") if value.strip()]
    all_cytokines = [value.strip() for value in args.all_cytokines.read_text().splitlines() if value.strip()]
    all_cell_types = [value.strip() for value in args.all_cell_types.read_text().splitlines() if value.strip()]
    manifests = [
        write_variant(
            values, donors, cell_types, source_rows, cache["genes"], conditions,
            all_cytokines, all_cell_types, variant, args.outdir,
        )
        for values, variant in ((original, "original"), (recovered, "recovered"))
    ]
    summary = {
        "design": "inverse adapter stress followed by forward recovery on held-out Parse PBS",
        "adapter": str(args.adapter), "held_out_donors": sorted(set(donors)),
        "conditions": conditions, "input_recovery": input_summary, "variants": manifests,
    }
    (args.outdir / "model_stress_input_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
