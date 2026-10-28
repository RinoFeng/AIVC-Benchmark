#!/usr/bin/env python3
"""Freeze a conditional-adversarial candidate without looking at C4 or Parse test."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--candidates", default="scale1,scale5")
    args = parser.parse_args()
    rows = []
    for name in args.candidates.split(","):
        name = name.strip()
        data = json.loads((args.root / name / "selection/candidate_selection_metrics.json").read_text())
        qc = data["c1_c3_fit_qc"]
        rows.append({"name": name, "parse_val_pass": data["validation_pass"],
                     "domain_auroc_fit": qc["domain_auroc"],
                     "cross_domain_knn_fit": qc["cross_domain_knn"],
                     "label_transfer_f1_fit": qc["label_transfer_macro_f1"],
                     "cell_type_purity_fit": qc["cell_type_knn_purity"]})
    eligible = [row for row in rows if row["parse_val_pass"]
                and row["label_transfer_f1_fit"] >= .8
                and row["cell_type_purity_fit"] >= .85]
    eligible.sort(key=lambda row: (row["domain_auroc_fit"], -row["cross_domain_knn_fit"]))
    selected = eligible[0]["name"] if eligible else None
    result = {"selection_rule": "Parse val passes all five frozen 90% floors, C1-C3 F1>=0.8/purity>=0.85; minimize C1-C3 donor-CV domain AUROC, then maximize cross-domain KNN",
              "candidates": rows, "selected": selected,
              "parse_test_and_c4_not_used_for_selection": True}
    (args.root / "FROZEN_SELECTION.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
