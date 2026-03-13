#!/usr/bin/env python3
"""
Stage 6: Rank Genes

Rank genes by correlation with shape conformity using KL divergence.

Inputs:  data/{project}/{celltype}_subset.h5ad
         results/{project}/{celltype}/{celltype}_adjusted.csv
Outputs: results/{project}/{celltype}/{celltype}_gene_correlations.csv
         results/{project}/{celltype}/gene_dict_{celltype}.json
Config:  analysis.cell_type
"""
import argparse
import json
import yaml
from pathlib import Path

import pandas as pd
import scanpy as sc

from covaris.feature_detection import rank_genes_by_correlation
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
    corr_out = results_dir / f"{cell_type}_gene_correlations.csv"
    dict_out = results_dir / f"gene_dict_{cell_type}.json"

    print(f"[Stage 6] Loading subset: {subset_path}")
    adata = sc.read_h5ad(subset_path)
    print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    print(f"  Loading similarity matrix: {matrix_path}")
    S = pd.read_csv(matrix_path, index_col=0)

    print(f"  Ranking {adata.n_vars:,} genes by KL divergence correlation...")
    results = rank_genes_by_correlation(
        adata,
        S,
        donor_id_col='donor_id',
        alpha=0.5,
        n_positive_bins=9,
        zero_bin=True,
        show_progress=True,
    )

    results.to_csv(corr_out, index=False)
    print(f"  Saved gene correlations to: {corr_out}")

    top_genes = results.dropna(subset=['correlation']).head(100)['gene'].tolist()
    with open(dict_out, 'w') as f:
        json.dump(top_genes, f, indent=2)
    print(f"  Saved top {len(top_genes)} genes to: {dict_out}")

    print(f"\n  Top 10 genes:")
    print(results.head(10)[['gene', 'correlation']].to_string(index=False))
    print(f"\n[Stage 6] Done.")


if __name__ == '__main__':
    main()
