#!/usr/bin/env python3
"""Evaluate frozen adapters against Parse-derived empirical reference gates."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--empirical-gates", type=Path, required=True)
    parser.add_argument("--representation", required=True)
    parser.add_argument("--adapter-root", type=Path, required=True)
    parser.add_argument("--methods", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-clipping-fraction", type=float, default=0.01)
    args = parser.parse_args()

    gates = pd.read_csv(args.empirical_gates, sep="\t")
    match = gates[gates["representation"].eq(args.representation)]
    if len(match) != 1:
        raise ValueError(f"expected one gate row for {args.representation!r}, found {len(match)}")
    gate = match.iloc[0]
    rows = []
    for method in [value.strip() for value in args.methods.split(",") if value.strip()]:
        path = args.adapter_root / method / "independent_validation_summary.json"
        if not path.exists():
            rows.append({"method": method, "status": "missing", "summary_path": str(path)})
            continue
        metrics = json.loads(path.read_text())
        domain_auc = metrics.get("full2058_domain_separability_auc", metrics.get("domain_separability_auc"))
        label_f1 = metrics.get("parse_to_sle_celltype_macro_f1")
        donor_preservation = metrics.get("median_donor_distance_preservation")
        clipping = metrics.get("max_fraction_values_clipped", 0.0)
        checks = {
            "domain_auc_pass": domain_auc is not None and domain_auc <= gate.recommended_domain_auc_upper,
            "label_transfer_pass": label_f1 is not None and label_f1 >= gate.recommended_cell_type_macro_f1_lower,
            "donor_preservation_pass": (
                donor_preservation is not None
                and donor_preservation >= gate.minimum_donor_distance_preservation
            ),
            "clipping_pass": clipping is not None and clipping <= args.max_clipping_fraction,
        }
        rows.append({
            "method": method,
            "status": "evaluated",
            "representation": args.representation,
            "domain_auc": domain_auc,
            "domain_auc_upper": gate.recommended_domain_auc_upper,
            "label_transfer_macro_f1": label_f1,
            "label_transfer_macro_f1_lower": gate.recommended_cell_type_macro_f1_lower,
            "donor_distance_preservation": donor_preservation,
            "donor_distance_preservation_lower": gate.minimum_donor_distance_preservation,
            "max_clipping_fraction": clipping,
            "max_clipping_fraction_upper": args.max_clipping_fraction,
            **checks,
            "empirical_gate_pass": all(checks.values()),
            "summary_path": str(path),
        })
    output = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output, sep="\t", index=False)
    summary = {
        "representation": args.representation,
        "empirical_reference": str(args.empirical_gates),
        "note": (
            "AUROC, label transfer, and donor preservation thresholds are Parse-derived. "
            "Clipping is a separate numerical-safety threshold."
        ),
        "results": output.to_dict(orient="records"),
    }
    args.output.with_suffix(".json").write_text(json.dumps(summary, indent=2) + "\n")
    print(output.to_string(index=False))


if __name__ == "__main__":
    main()
