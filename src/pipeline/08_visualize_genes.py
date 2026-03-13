#!/usr/bin/env python3
"""
Stage 8: Visualize Genes

Plot top genes on the fitted trajectory.
If visualization.genes_to_plot is non-empty, those specific genes are used.
Otherwise, the top N genes from gene correlations are used.

Inputs:  data/{project}/{celltype}_donor.h5ad
         results/{project}/{celltype}/{celltype}_gene_correlations.csv
         results/{project}/{celltype}/{celltype}_trajectory.csv
Outputs: results/{project}/{celltype}/{celltype}_top_genes_trajectory.png
Config:  analysis.cell_type, visualization.genes_to_plot, visualization.n_genes_to_plot
"""
import argparse
import yaml
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from covaris.config import get_cell_type
from src.pipeline._paths import get_results_dir, get_processed_dir
import numpy as np
import pandas as pd
import scanpy as sc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, help='Path to pipeline.yaml')
    args = parser.parse_args()

    with open(args.config) as f:
        config = yaml.safe_load(f)

    project = config['project_name']
    cell_type_raw = get_cell_type(config, sanitize=False)  # For display
    cell_type = get_cell_type(config)
    processed_dir = get_processed_dir(project)
    results_dir = get_results_dir(project, cell_type)
    processed_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    vis_config = config.get('visualization', {})
    genes_to_plot = vis_config.get('genes_to_plot', [])
    n_genes_to_plot = vis_config.get('n_genes_to_plot', 10)

    donor_path = processed_dir / f"{cell_type}_donor.h5ad"
    corr_path = results_dir / f"{cell_type}_gene_correlations.csv"
    traj_path = results_dir / f"{cell_type}_trajectory.csv"
    out_path = results_dir / f"{cell_type}_top_genes_trajectory.png"

    print(f"[Stage 8] Loading donor AnnData: {donor_path}")
    donor_adata = sc.read_h5ad(donor_path)
    print(f"  Donors: {donor_adata.n_obs}, Genes: {donor_adata.n_vars}")

    # Determine which genes to plot
    if genes_to_plot:
        genes = [g for g in genes_to_plot if g in donor_adata.var_names]
        missing = [g for g in genes_to_plot if g not in donor_adata.var_names]
        if missing:
            print(f"  Warning: genes not found in donor AnnData: {missing}")
    else:
        corr_df = pd.read_csv(corr_path)
        genes = corr_df.dropna(subset=['correlation']).head(n_genes_to_plot)['gene'].tolist()

    print(f"  Plotting {len(genes)} genes: {genes}")

    # Add trajectory score to obs if the trajectory CSV is available
    color_keys = genes[:]
    if traj_path.exists():
        traj = pd.read_csv(traj_path, index_col=0).iloc[:, 0]
        donor_adata.obs['trajectory_score'] = traj.reindex(donor_adata.obs_names).values
        color_keys = ['trajectory_score'] + genes
        print("  Trajectory score added to donor_adata.obs")
    else:
        print(f"  No trajectory file found at {traj_path}; plotting genes only.")

    # Build figure using matplotlib directly
    n_plots = len(color_keys)
    ncols = min(3, n_plots)
    nrows = (n_plots + ncols - 1) // ncols

    pca_coords = donor_adata.obsm['X_covaris_pca'][:, :2]

    fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 4 * nrows), squeeze=False)

    for idx, key in enumerate(color_keys):
        ax = axes.flat[idx]

        if key == 'trajectory_score':
            values = donor_adata.obs['trajectory_score'].values
            title = 'Trajectory Score'
        else:
            gene_idx = donor_adata.var_names.get_loc(key)
            X = donor_adata.X[:, gene_idx]
            if hasattr(X, 'toarray'):
                values = X.toarray().flatten()
            else:
                values = np.asarray(X).flatten()
            title = key

        # Clip to p10–p90 for colour scale
        vmin = np.nanpercentile(values, 10)
        vmax = np.nanpercentile(values, 90)
        scat = ax.scatter(
            pca_coords[:, 0], pca_coords[:, 1],
            c=values, cmap='viridis', s=60, alpha=0.85,
            vmin=vmin, vmax=vmax,
        )
        plt.colorbar(scat, ax=ax, shrink=0.8)
        ax.set_title(title, fontsize=11)
        ax.set_xlabel('PC1')
        ax.set_ylabel('PC2')

    # Hide unused subplots
    for idx in range(len(color_keys), nrows * ncols):
        axes.flat[idx].set_visible(False)

    fig.suptitle(f"{cell_type_raw} — Top Genes on Trajectory", fontsize=13)
    plt.tight_layout()
    plt.savefig(out_path, dpi=120, bbox_inches='tight')
    plt.close()

    print(f"[Stage 8] Done. Saved figure to: {out_path}")


if __name__ == '__main__':
    main()
