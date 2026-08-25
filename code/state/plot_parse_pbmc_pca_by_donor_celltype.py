#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/data/zyfeng/State/tmp/matplotlib_cache')
Path(os.environ['MPLCONFIGDIR']).mkdir(parents=True, exist_ok=True)

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.metrics import pairwise_distances
from sklearn.preprocessing import StandardScaler


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description='PCA visualization for Parse-PBMC by donor and cell_type.')
    p.add_argument('--adata-path', default='/data/zyfeng/State/Parse_PBMC/data/processed_data/train_data.h5ad')
    p.add_argument('--output-dir', default='/data/zyfeng/State/results/summary/parse_pbmc_pca_donor_celltype')
    p.add_argument('--donor-col', default='donor')
    p.add_argument('--celltype-col', default='cell_type')
    p.add_argument('--pert-col', default='cytokine')
    p.add_argument('--control-pert', default='PBS')
    p.add_argument('--max-cells-per-donor-celltype', type=int, default=1000)
    p.add_argument('--max-total-cells', type=int, default=200000)
    p.add_argument('--n-pcs', type=int, default=20)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--include-treated', action='store_true', help='Default uses all cells. Kept for explicitness only.')
    p.add_argument('--control-only', action='store_true', help='Use only control/PBS cells for PCA, useful for pure context structure.')
    p.add_argument('--standardize', action='store_true', help='Z-score genes before PCA. Default uses log-normalized expression as-is.')
    return p.parse_args()


def log(msg: str) -> None:
    print(f'[{time.strftime("%Y-%m-%d %H:%M:%S")}] {msg}', flush=True)


def choose_stratified_indices(obs: pd.DataFrame, donor_col: str, celltype_col: str, max_per_combo: int, max_total: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    obs_work = obs[[donor_col, celltype_col]].astype(str).copy()
    selected: list[np.ndarray] = []
    for _, idx in obs_work.groupby([donor_col, celltype_col], observed=True, sort=True).groups.items():
        pos = obs.index.get_indexer(idx)
        pos = pos[pos >= 0]
        if pos.size == 0:
            continue
        if max_per_combo > 0 and pos.size > max_per_combo:
            pos = rng.choice(pos, size=max_per_combo, replace=False)
        selected.append(np.asarray(pos, dtype=np.int64))
    if not selected:
        raise ValueError('No cells selected. Check donor/celltype columns and filters.')
    out = np.concatenate(selected)
    if max_total > 0 and out.size > max_total:
        out = rng.choice(out, size=max_total, replace=False)
    return np.sort(out)


def read_rows_to_dense(adata: ad.AnnData, row_idx: np.ndarray, chunk_size: int = 4096) -> np.ndarray:
    n = row_idx.size
    x = np.empty((n, adata.n_vars), dtype=np.float32)
    for start in range(0, n, chunk_size):
        end = min(start + chunk_size, n)
        block = adata.X[row_idx[start:end], :]
        if sparse.issparse(block):
            block = block.toarray()
        x[start:end] = np.asarray(block, dtype=np.float32)
        if end == n or (end // chunk_size) % 10 == 0:
            log(f'[read X] {end:,}/{n:,} sampled cells')
    return x


def save_scatter(df: pd.DataFrame, color_col: str, path: Path, title: str, max_legend: int = 40) -> None:
    labels = df[color_col].astype(str)
    cats = sorted(labels.unique())
    cmap = plt.get_cmap('tab20' if len(cats) <= 20 else 'gist_ncar')
    color_map = {cat: cmap(i / max(1, len(cats) - 1)) for i, cat in enumerate(cats)}

    fig, ax = plt.subplots(figsize=(9, 7))
    for cat in cats:
        sub = df[labels == cat]
        ax.scatter(sub['PC1'], sub['PC2'], s=4, alpha=0.35, color=color_map[cat], label=cat, linewidths=0)
    ax.set_xlabel('PC1')
    ax.set_ylabel('PC2')
    ax.set_title(title)
    ax.grid(alpha=0.2)
    if len(cats) <= max_legend:
        ax.legend(markerscale=3, fontsize=7, bbox_to_anchor=(1.02, 1), loc='upper left', frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=220)
    plt.close(fig)


def save_centroid_plot(scores: pd.DataFrame, group_col: str, path: Path, title: str) -> pd.DataFrame:
    cent = scores.groupby(group_col, observed=True)[['PC1', 'PC2']].mean().reset_index()
    counts = scores[group_col].value_counts().rename_axis(group_col).reset_index(name='n_cells_sampled')
    cent = cent.merge(counts, on=group_col, how='left')
    fig, ax = plt.subplots(figsize=(8, 6))
    size = np.clip(np.sqrt(cent['n_cells_sampled']) * 8, 30, 260)
    ax.scatter(cent['PC1'], cent['PC2'], s=size, alpha=0.8, color='#0b7285')
    for _, row in cent.iterrows():
        ax.text(row['PC1'], row['PC2'], str(row[group_col]), fontsize=8, ha='center', va='center')
    ax.set_xlabel('PC1 centroid')
    ax.set_ylabel('PC2 centroid')
    ax.set_title(title)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(path, dpi=220)
    plt.close(fig)
    return cent


def main() -> None:
    args = parse_args()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    log(f'Opening h5ad backed: {args.adata_path}')
    adata = ad.read_h5ad(args.adata_path, backed='r')
    required = [args.donor_col, args.celltype_col]
    if args.control_only:
        required.append(args.pert_col)
    missing = [c for c in required if c not in adata.obs.columns]
    if missing:
        raise KeyError(f'Missing obs columns: {missing}')

    obs = adata.obs.copy()
    if args.control_only:
        before = obs.shape[0]
        obs = obs[obs[args.pert_col].astype(str) == str(args.control_pert)].copy()
        log(f'Control-only filter: {before:,} -> {obs.shape[0]:,} cells')

    log('Choosing stratified sample by donor x cell_type')
    row_idx = choose_stratified_indices(
        obs,
        donor_col=args.donor_col,
        celltype_col=args.celltype_col,
        max_per_combo=args.max_cells_per_donor_celltype,
        max_total=args.max_total_cells,
        seed=args.seed,
    )
    obs_sample = adata.obs.iloc[row_idx].copy()
    log(f'Sampled {row_idx.size:,} cells; n_vars={adata.n_vars:,}')

    sample_counts = (
        obs_sample.groupby([args.donor_col, args.celltype_col], observed=True)
        .size()
        .reset_index(name='n_cells_sampled')
        .sort_values(['n_cells_sampled', args.donor_col, args.celltype_col], ascending=[False, True, True])
    )
    sample_counts.to_csv(out / 'sample_counts_by_donor_celltype.csv', index=False)

    x = read_rows_to_dense(adata, row_idx)
    adata.file.close()

    if args.standardize:
        log('Standardizing genes before PCA')
        x = StandardScaler(with_mean=True, with_std=True).fit_transform(x).astype(np.float32)

    log(f'Running PCA n_components={args.n_pcs}')
    pca = PCA(n_components=args.n_pcs, svd_solver='randomized', random_state=args.seed)
    pcs = pca.fit_transform(x)
    scores = pd.DataFrame({
        'PC1': pcs[:, 0],
        'PC2': pcs[:, 1],
        'donor': obs_sample[args.donor_col].astype(str).to_numpy(),
        'cell_type': obs_sample[args.celltype_col].astype(str).to_numpy(),
    }, index=obs_sample.index)
    if args.pert_col in obs_sample.columns:
        scores['cytokine'] = obs_sample[args.pert_col].astype(str).to_numpy()
        scores['is_control'] = scores['cytokine'] == str(args.control_pert)
    scores.to_csv(out / 'sample_pca_scores.csv', index=True)

    explained = pd.DataFrame({
        'pc': [f'PC{i+1}' for i in range(args.n_pcs)],
        'explained_variance_ratio': pca.explained_variance_ratio_,
        'cumulative_explained_variance_ratio': np.cumsum(pca.explained_variance_ratio_),
    })
    explained.to_csv(out / 'pca_explained_variance.csv', index=False)

    save_scatter(scores, 'donor', out / 'pca_by_donor.png', 'Parse-PBMC PCA colored by donor')
    save_scatter(scores, 'cell_type', out / 'pca_by_cell_type.png', 'Parse-PBMC PCA colored by cell_type')
    donor_cent = save_centroid_plot(scores, 'donor', out / 'pca_donor_centroids.png', 'Donor centroids in PCA space')
    cell_cent = save_centroid_plot(scores, 'cell_type', out / 'pca_cell_type_centroids.png', 'Cell type centroids in PCA space')
    donor_cent.to_csv(out / 'donor_pc12_centroids.csv', index=False)
    cell_cent.to_csv(out / 'cell_type_pc12_centroids.csv', index=False)

    # Distance matrices on first n_pcs PCs at centroid level.
    for group_col, cent in [('donor', donor_cent), ('cell_type', cell_cent)]:
        full_cent = scores.groupby(group_col, observed=True).mean(numeric_only=True)
        pc_cols = [f'PC{i+1}' for i in range(args.n_pcs)]
        pc_df = pd.DataFrame(pcs, columns=pc_cols, index=scores.index)
        pc_df[group_col] = scores[group_col].to_numpy()
        full_cent = pc_df.groupby(group_col, observed=True)[pc_cols].mean()
        dist = pd.DataFrame(pairwise_distances(full_cent, metric='euclidean'), index=full_cent.index, columns=full_cent.index)
        dist.to_csv(out / f'{group_col}_centroid_distance_pca{args.n_pcs}.csv')

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(np.arange(1, args.n_pcs + 1), np.cumsum(pca.explained_variance_ratio_), marker='o', color='black')
    ax.set_xlabel('Number of PCs')
    ax.set_ylabel('Cumulative explained variance ratio')
    ax.set_title('PCA explained variance')
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / 'pca_explained_variance.png', dpi=220)
    plt.close(fig)

    summary = {
        'adata_path': args.adata_path,
        'output_dir': str(out),
        'n_obs_total': int(adata.n_obs),
        'n_vars': int(adata.n_vars),
        'n_cells_sampled': int(row_idx.size),
        'max_cells_per_donor_celltype': args.max_cells_per_donor_celltype,
        'max_total_cells': args.max_total_cells,
        'control_only': args.control_only,
        'standardize': args.standardize,
        'n_pcs': args.n_pcs,
        'pc1_variance_ratio': float(pca.explained_variance_ratio_[0]),
        'pc2_variance_ratio': float(pca.explained_variance_ratio_[1]),
        'pc20_cumulative_variance_ratio': float(np.cumsum(pca.explained_variance_ratio_)[min(args.n_pcs, 20)-1]),
    }
    (out / 'pca_run_summary.json').write_text(json.dumps(summary, indent=2))
    log(f'Finished. Outputs under {out}')


if __name__ == '__main__':
    main()
