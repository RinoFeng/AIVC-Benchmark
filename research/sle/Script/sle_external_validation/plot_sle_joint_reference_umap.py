#!/usr/bin/env python3
"""Plot matched Parse PBS/C4 Healthy UMAPs for joint-reference arms."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import umap


def sample(obs: pd.DataFrame, cap: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    parts = []
    for cell_type in sorted(obs.cell_type.astype(str).unique()):
        idx = np.flatnonzero(obs.cell_type.astype(str).eq(cell_type).to_numpy())
        parts.append(rng.choice(idx, min(cap, len(idx)), replace=False))
    return np.sort(np.concatenate(parts))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--control-only", type=Path, required=True)
    parser.add_argument("--all-perturbations", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--cap-per-celltype", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    arms = [("Control-only reference", args.control_only),
            ("Perturbation-preserving reference", args.all_perturbations)]
    fig, axes = plt.subplots(2, 2, figsize=(15, 13))
    fig.subplots_adjust(left=.03, right=.98, top=.91, bottom=.13, hspace=.23, wspace=.02)
    colors = {"B Naive": "#2369a1", "CD14 Mono": "#d16639", "CD16 Mono": "#4b9250",
              "CD4 Memory": "#be4b63", "CD4 Naive": "#8e6aa9", "NK": "#bd9a28"}
    for row, (title, root) in enumerate(arms):
        model = root / "models/latent_128"
        parse_meta = pd.read_csv(model / "parse_metadata.tsv.gz", sep="\t", index_col=0)
        sle_meta = pd.read_csv(model / "sle_healthy_metadata.tsv.gz", sep="\t", index_col=0)
        p_mask = parse_meta.cytokine.astype(str).eq("PBS").to_numpy()
        c4_mask = sle_meta.Processing_Cohort.astype(str).str.removesuffix(".0").eq("4").to_numpy()
        p_obs = parse_meta.loc[p_mask].reset_index(drop=True)
        s_obs = sle_meta.loc[c4_mask].reset_index(drop=True)
        p_idx = sample(p_obs, args.cap_per_celltype, args.seed)
        s_idx = sample(s_obs, args.cap_per_celltype, args.seed)
        p = np.asarray(np.load(model / "parse_latent_scanvi.npy", mmap_mode="r")[p_mask][p_idx])
        s = np.asarray(np.load(model / "sle_healthy_latent_scanvi.npy", mmap_mode="r")[c4_mask][s_idx])
        p_obs, s_obs = p_obs.iloc[p_idx], s_obs.iloc[s_idx]
        xy = umap.UMAP(n_neighbors=30, min_dist=0.25, metric="cosine", random_state=args.seed,
                       transform_seed=args.seed, low_memory=True).fit_transform(np.vstack([p, s]))
        p_xy, s_xy = xy[:len(p)], xy[len(p):]
        ax = axes[row, 0]
        ax.scatter(p_xy[:, 0], p_xy[:, 1], s=3, alpha=.35, color="#2b6f8a", label="Parse PBS", rasterized=True)
        ax.scatter(s_xy[:, 0], s_xy[:, 1], s=3, alpha=.35, color="#d04a3a", label="SLE C4 Healthy", rasterized=True)
        ax.set_title(f"{title}: domain", fontsize=14, weight="bold")
        ax = axes[row, 1]
        for ct, color in colors.items():
            pi = p_obs.cell_type.astype(str).eq(ct).to_numpy()
            si = s_obs.cell_type.astype(str).eq(ct).to_numpy()
            ax.scatter(p_xy[pi, 0], p_xy[pi, 1], s=3, alpha=.25, color=color, rasterized=True)
            ax.scatter(s_xy[si, 0], s_xy[si, 1], s=5, alpha=.65, color=color,
                       marker="x", label=ct, rasterized=True)
        ax.set_title(f"{title}: cell type (x = SLE)", fontsize=14, weight="bold")
        for ax in axes[row]:
            ax.set_xticks([]); ax.set_yticks([])
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.25, .035), ncol=2, frameon=False)
    handles, labels = axes[0, 1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.72, .025), ncol=3, frameon=False)
    fig.suptitle("SLE C4 Healthy vs Parse PBS: joint-reference latent UMAP", fontsize=18, weight="bold", y=.98)
    fig.savefig(args.outdir / "joint_reference_c4_umap.png", dpi=200, bbox_inches="tight")
    fig.savefig(args.outdir / "joint_reference_c4_umap.pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
