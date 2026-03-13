#!/usr/bin/env python3
"""
Stage 1: Load and Subset

Load h5ad and optionally subset to a cell type.

If cell_type is 'all_cells' or null, uses all cells without subsetting.
Otherwise, subsets to the specified cell type.

Inputs:  config['input']['h5ad_path']
Outputs: data/{project}/{celltype}_subset.h5ad
Config:  analysis.cell_type (optional, default='all_cells'),
         analysis.celltype_col (required if cell_type != 'all_cells'),
         analysis.donor_id_col
"""
import argparse
import sys
import yaml
from pathlib import Path

import pandas as pd
import scanpy as sc

from covaris.config import get_cell_type


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, help='Path to pipeline.yaml')
    args = parser.parse_args()

    with open(args.config) as f:
        config = yaml.safe_load(f)

    project = config['project_name']
    processed_dir = Path('data') / project
    results_dir = Path('results') / project
    processed_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    h5ad_path = config['input']['h5ad_path']
    donor_id_col = config['analysis']['donor_id_col']
    cell_type_raw = get_cell_type(config, sanitize=False)  # For filtering
    cell_type = get_cell_type(config)  # Sanitized for paths

    out_path = processed_dir / f"{cell_type}_subset.h5ad"

    print(f"[Stage 1] Loading: {h5ad_path}")
    adata = sc.read_h5ad(h5ad_path)
    print(f"  Full data: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    # Interactive cell type selection if not specified
    if cell_type_raw is None or cell_type_raw == '':
        celltype_col = config.get('analysis', {}).get('celltype_col', 'cell_type')
        if celltype_col not in adata.obs.columns:
            raise ValueError(f"Column '{celltype_col}' not found in adata.obs. "
                             f"Available columns: {list(adata.obs.columns)}")

        unique_types = adata.obs[celltype_col].unique()
        print(f"\n--- Available cell types in '{celltype_col}' ---")
        for i, ct in enumerate(sorted(unique_types), 1):
            n = (adata.obs[celltype_col] == ct).sum()
            print(f"  {i}. {ct} ({n:,} cells)")
        print(f"  0. All cells")

        while True:
            try:
                choice = input(f"\nSelect cell type (0-{len(unique_types)}): ").strip()
                idx = int(choice)
                if idx == 0:
                    cell_type_raw = 'all_cells'
                    cell_type = 'all_cells'
                    break
                elif 1 <= idx <= len(unique_types):
                    cell_type_raw = sorted(unique_types)[idx - 1]
                    cell_type = cell_type_raw.replace(' ', '_').replace('-', '_')
                    break
                else:
                    print(f"Invalid choice. Please enter 0-{len(unique_types)}.")
            except (ValueError, KeyboardInterrupt):
                print("\nOperation cancelled.")
                sys.exit(1)

        print(f"Selected: {cell_type_raw}")

    # Optional cell type subsetting
    if cell_type == 'all_cells':
        print("  Skipping cell type subsetting - using all cells")
        subset = adata.copy()
    else:
        celltype_col = config['analysis']['celltype_col']
        print(f"  Subsetting to {celltype_col} == {cell_type_raw!r} ...")
        subset = adata[adata.obs[celltype_col] == cell_type_raw].copy()
        # Sanitize cell type values in output for consistency
        subset.obs[celltype_col] = (
            subset.obs[celltype_col]
            .astype(str)
            .str.replace(' ', '_')
            .str.replace('-', '_')
        )

    print(f"  Subset: {subset.n_obs:,} cells x {subset.n_vars:,} genes")

    if subset.n_obs == 0:
        if cell_type != 'all_cells':
            raise ValueError(
                f"No cells found for cell_type={cell_type!r} in column {celltype_col!r}. "
                f"Run 00_explore_data.py to check available cell types."
            )
        raise ValueError("No cells found in the input file.")

    # covaris internals (initialize_donor_adata, aggregate_all_genes) require
    # a column named exactly 'donor_id'.  Rename if the config uses a different name.
    if donor_id_col != 'donor_id':
        print(f"  Renaming obs column '{donor_id_col}' -> 'donor_id'")
        subset.obs['donor_id'] = subset.obs[donor_id_col]

    n_donors = subset.obs['donor_id'].nunique()
    print(f"  Unique donors: {n_donors}")

    subset.write_h5ad(out_path)
    print(f"[Stage 1] Done. Wrote: {out_path}")


if __name__ == '__main__':
    main()
