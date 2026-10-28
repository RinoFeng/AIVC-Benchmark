#!/usr/bin/env python3
"""Measure frozen C4 domain separability within each shared cell type."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from map_scanvi_gene_space_frozen_c4 import metrics


def one_model(name: str, model: Path) -> list[dict[str, object]]:
    pmeta = pd.read_csv(model / "parse_metadata.tsv.gz", sep="\t", index_col=0)
    smeta = pd.read_csv(model / "sle_healthy_metadata.tsv.gz", sep="\t", index_col=0)
    p = np.load(model / "parse_latent_scanvi.npy", mmap_mode="r")
    s = np.load(model / "sle_healthy_latent_scanvi.npy", mmap_mode="r")
    c4 = smeta.Processing_Cohort.astype(str).str.removesuffix(".0").eq("4").to_numpy()
    pbs = pmeta.cytokine.astype(str).eq("PBS").to_numpy()
    out = []
    for ct in sorted(set(pmeta.cell_type.astype(str)) & set(smeta.cell_type.astype(str))):
        pm = pbs & pmeta.cell_type.astype(str).eq(ct).to_numpy()
        sm = c4 & smeta.cell_type.astype(str).eq(ct).to_numpy()
        result = metrics(np.asarray(p[pm]), pmeta.loc[pm].reset_index(drop=True),
                         np.asarray(s[sm]), smeta.loc[sm].reset_index(drop=True), 1500, 42)
        out.append({"model": name, "cell_type": ct, "n_parse_pbs": int(pm.sum()),
                    "n_sle_c4": int(sm.sum()), **result})
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-model", type=Path, required=True)
    parser.add_argument("--conditional-model", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = one_model("joint_allpert", args.baseline_model)
    rows += one_model("conditional_adv_scale1", args.conditional_model)
    frame = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.out, sep="\t", index=False)
    print(frame[["model", "cell_type", "domain_auroc", "cross_domain_knn", "label_transfer_macro_f1"]].to_string(index=False))
    order = sorted(frame.cell_type.unique())
    x = np.arange(len(order))
    fig, axes = plt.subplots(1, 2, figsize=(15, 5), layout="constrained")
    for offset, (name, label, color) in enumerate((
        ("joint_allpert", "Joint reference", "#24708a"),
        ("conditional_adv_scale1", "Conditional adversary", "#d16a40"),
    )):
        rows = frame[frame.model.eq(name)].set_index("cell_type").loc[order]
        xpos = x + (offset - .5) * .35
        axes[0].scatter(xpos, rows.domain_auroc, s=80, color=color, label=label, zorder=3)
        axes[1].bar(xpos, rows.cross_domain_knn, width=.35, color=color, label=label)
    for ax in axes:
        ax.set_xticks(x, order, rotation=30, ha="right")
        ax.tick_params(labelsize=11)
        ax.grid(axis="y", alpha=.2)
    axes[0].axhline(.85, color="#a42e36", linestyle="--", label="Frozen gate: 0.85")
    axes[0].set_ylim(.83, 1.01)
    axes[0].set_title("C4 domain AUROC within each cell type (lower is better)", fontsize=13)
    axes[1].set_ylim(0, .30)
    axes[1].set_title("C4 cross-domain nearest-neighbor fraction (higher is better)", fontsize=13)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, -.08), ncol=3, frameon=False)
    fig.savefig(args.out.with_suffix(".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
