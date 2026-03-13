#!/usr/bin/env python3
"""
Stage 5: Create Donor AnnData

Create donor-level AnnData from cell-level subset + similarity matrix.

Inputs:  data/{project}/{celltype}_subset.h5ad
         results/{project}/{celltype}/{celltype}_adjusted.csv
Outputs: data/{project}/{celltype}_donor.h5ad
Config:  analysis.cell_type
"""
import argparse
import yaml
from pathlib import Path

import pandas as pd
import scanpy as sc

from covaris.organize_data import initialize_donor_adata
from covaris.config import get_cell_type
from src.pipeline._paths import get_results_dir, get_processed_dir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, help='Path to pipeline.yaml')
    args = parser.parse_args()

    with open(args.config) as f:
        config = yaml.safe_load(f)

    project = config['project_name']
    cell_type = get_cell_type(config)
    processed_dir = get_processed_dir(project)
    results_dir = get_results_dir(project, cell_type)
    processed_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    subset_path = processed_dir / f"{cell_type}_subset.h5ad"
    # Use adjusted.csv if covariate adjustment was done, otherwise use matrix.csv
    if 'covariate_adjustment' in config:
        matrix_path = results_dir / f"{cell_type}_adjusted.csv"
    else:
        matrix_path = results_dir / f"{cell_type}_matrix.csv"
    out_path = processed_dir / f"{cell_type}_donor.h5ad"

    print(f"[Stage 5] Loading subset: {subset_path}")
    adata = sc.read_h5ad(subset_path)
    print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    print(f"  Loading similarity matrix: {matrix_path}")
    S = pd.read_csv(matrix_path, index_col=0)
    print(f"  Similarity matrix shape: {S.shape}")

    print("  Creating donor-level AnnData...")
    donor_adata = initialize_donor_adata(adata, S, cell_type)
    print(f"  Donors: {donor_adata.n_obs}, Genes: {donor_adata.n_vars}")
    print(f"  .obsp['covaris']: {donor_adata.obsp['covaris'].shape}")
    print(f"  .obsm['X_covaris_pca']: {donor_adata.obsm['X_covaris_pca'].shape}")

    donor_adata.write_h5ad(out_path)
    print(f"[Stage 5] Done. Saved donor AnnData to: {out_path}")


if __name__ == '__main__':
    main()
