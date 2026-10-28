#!/usr/bin/env python3
"""Plot paired before/after UMAPs for frozen C4 mapping across gene spaces."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import umap


BRANCHES = ["observed_hvg1840", "balanced6000", "full_overlap17521"]
LABELS = {
    "observed_hvg1840": "Observed-HVG (1,840)",
    "balanced6000": "Balanced genes (6,000)",
    "full_overlap17521": "Full overlap (17,521)",
}
CELL_COLORS = {
    "B Naive": "#1f77b4",
    "CD14 Mono": "#ff7f0e",
    "CD16 Mono": "#2ca02c",
    "CD4 Memory": "#d62728",
    "CD4 Naive": "#9467bd",
    "NK": "#8c564b",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--cap-per-celltype", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def sample_by_celltype(obs: pd.DataFrame, cap: int, seed: int) -> np.ndarray:
    parts = []
    for number, cell_type in enumerate(sorted(obs.cell_type.astype(str).unique())):
        candidates = np.flatnonzero(obs.cell_type.astype(str).eq(cell_type).to_numpy())
        take = min(cap, len(candidates))
        rng = np.random.default_rng(seed + number * 7919)
        parts.append(np.sort(rng.choice(candidates, take, replace=False)))
    return np.concatenate(parts)


def scatter_domain(ax, ref_xy, sle_xy, title: str) -> None:
    ax.scatter(ref_xy[:, 0], ref_xy[:, 1], s=4, alpha=0.35, c="#2B6F8A", rasterized=True, label="Parse PBS")
    ax.scatter(sle_xy[:, 0], sle_xy[:, 1], s=4, alpha=0.35, c="#D04A3A", rasterized=True, label="SLE C4 Healthy")
    ax.set_title(title, fontsize=13, weight="bold")
    ax.set_xticks([]); ax.set_yticks([])


def scatter_celltype(ax, ref_xy, sle_xy, ref_labels, sle_labels, title: str) -> None:
    for label, color in CELL_COLORS.items():
        r = np.asarray(ref_labels == label)
        q = np.asarray(sle_labels == label)
        ax.scatter(ref_xy[r, 0], ref_xy[r, 1], s=3, alpha=0.22, c=color, marker="o", rasterized=True)
        ax.scatter(sle_xy[q, 0], sle_xy[q, 1], s=5, alpha=0.48, c=color, marker="x", rasterized=True, label=label)
    ax.set_title(title, fontsize=13, weight="bold")
    ax.set_xticks([]); ax.set_yticks([])


def main() -> None:
    cfg = parse_args()
    domain_fig, domain_axes = plt.subplots(3, 2, figsize=(14, 17), constrained_layout=False)
    cell_fig, cell_axes = plt.subplots(3, 2, figsize=(14, 17), constrained_layout=False)

    for row, branch in enumerate(BRANCHES):
        branch_root = cfg.root / branch
        mapping = branch_root / "sle_mapping_shared_encoder"
        ref_obs_all = pd.read_csv(branch_root / "models/latent_cell_metadata.tsv.gz", sep="\t", index_col=0)
        ref_mask = ref_obs_all.cytokine.astype(str).eq("PBS").to_numpy()
        ref_obs = ref_obs_all.loc[ref_mask].reset_index(drop=True)
        ref_all = np.load(branch_root / "models/latent_128/latent_scanvi.npy", mmap_mode="r")
        ref = np.asarray(ref_all[ref_mask], dtype=np.float32)

        sle_obs_all = pd.read_csv(mapping / "sle_query_metadata.tsv.gz", sep="\t", index_col=0)
        c4_mask = (
            sle_obs_all.analysis_state.astype(str).eq("Healthy")
            & sle_obs_all.Processing_Cohort.astype(str).str.removesuffix(".0").eq("4")
        ).to_numpy()
        sle_obs = sle_obs_all.loc[c4_mask].reset_index(drop=True)
        before = np.asarray(np.load(mapping / "sle_latent_before.npy", mmap_mode="r")[c4_mask], dtype=np.float32)
        after = np.asarray(np.load(mapping / "sle_latent_after.npy", mmap_mode="r")[c4_mask], dtype=np.float32)

        ref_idx = sample_by_celltype(ref_obs, cfg.cap_per_celltype, cfg.seed)
        sle_idx = sample_by_celltype(sle_obs, cfg.cap_per_celltype, cfg.seed)
        ref, ref_obs = ref[ref_idx], ref_obs.iloc[ref_idx].reset_index(drop=True)
        before, after = before[sle_idx], after[sle_idx]
        sle_obs = sle_obs.iloc[sle_idx].reset_index(drop=True)

        # One joint embedding per gene-space branch makes left/right axes directly
        # comparable while avoiding independent-panel UMAP rotation artifacts.
        joint = np.vstack([ref, before, after])
        embedding = umap.UMAP(
            n_neighbors=30, min_dist=0.25, metric="cosine", n_components=2,
            random_state=cfg.seed, transform_seed=cfg.seed, low_memory=True,
        ).fit_transform(joint)
        nr, nq = len(ref), len(before)
        ref_xy = embedding[:nr]
        before_xy = embedding[nr:nr + nq]
        after_xy = embedding[nr + nq:]

        scatter_domain(domain_axes[row, 0], ref_xy, before_xy, f"{LABELS[branch]}: before adapter")
        scatter_domain(domain_axes[row, 1], ref_xy, after_xy, f"{LABELS[branch]}: after adapter")
        scatter_celltype(cell_axes[row, 0], ref_xy, before_xy, ref_obs.cell_type.astype(str).to_numpy(), sle_obs.cell_type.astype(str).to_numpy(), f"{LABELS[branch]}: before adapter")
        scatter_celltype(cell_axes[row, 1], ref_xy, after_xy, ref_obs.cell_type.astype(str).to_numpy(), sle_obs.cell_type.astype(str).to_numpy(), f"{LABELS[branch]}: after adapter")

    handles, labels = domain_axes[0, 0].get_legend_handles_labels()
    domain_fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.006), ncol=2, fontsize=12, frameon=False)
    domain_fig.suptitle("Frozen C4 mapping UMAP by data domain", fontsize=20, weight="bold", y=0.99)
    domain_fig.subplots_adjust(top=0.96, bottom=0.04, hspace=0.08, wspace=0.02)
    domain_fig.savefig(cfg.root / "sle_c4_mapping_umap_by_domain.png", dpi=220, bbox_inches="tight")
    plt.close(domain_fig)

    handles, labels = cell_axes[0, 0].get_legend_handles_labels()
    cell_fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.006), ncol=6, fontsize=11, frameon=False)
    cell_fig.suptitle("Frozen C4 mapping UMAP by cell type (circle=Parse, x=SLE)", fontsize=20, weight="bold", y=0.99)
    cell_fig.subplots_adjust(top=0.96, bottom=0.04, hspace=0.08, wspace=0.02)
    cell_fig.savefig(cfg.root / "sle_c4_mapping_umap_by_celltype.png", dpi=220, bbox_inches="tight")
    plt.close(cell_fig)


if __name__ == "__main__":
    main()
