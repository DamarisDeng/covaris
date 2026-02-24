#!/usr/bin/env python3
"""
Create a small demo dataset from the full h5ad file.
Subsets to 10 donors and 500 genes for the ETP cell type.

Usage (from full dataset):
    python scripts/create_demo_dataset.py \\
        --input raw_data/bmtl_500247x3000_annotated.h5ad \\
        --metadata raw_data/metadata.csv \\
        --output-dir data/demo

Usage (synthetic, when full dataset is unavailable):
    python scripts/create_demo_dataset.py --synthetic --output-dir data/demo
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad


def subset_real_data(input_path: str, metadata_path: str, output_dir: Path) -> None:
    import scanpy as sc

    print(f"Loading {input_path} ...")
    adata = sc.read_h5ad(input_path)
    print(f"  Full data: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    # Subset to ETP
    etp = adata[adata.obs['predicted_labels_coarse'] == 'ETP'].copy()
    print(f"  ETP cells: {etp.n_obs:,}")

    # Pick 10 random donors
    rng = np.random.default_rng(42)
    all_donors = sorted(etp.obs['donor_id'].unique())
    demo_donors = sorted(rng.choice(all_donors, size=10, replace=False).tolist())
    etp = etp[etp.obs['donor_id'].isin(demo_donors)].copy()
    print(f"  After donor subset: {etp.n_obs:,} cells, {len(demo_donors)} donors")

    # Pick 500 highly variable genes
    sc.pp.highly_variable_genes(etp, n_top_genes=500, flavor='seurat')
    etp = etp[:, etp.var['highly_variable']].copy()
    print(f"  After gene subset: {etp.n_obs:,} cells x {etp.n_vars} genes")

    out_h5ad = output_dir / 'demo_10donors_500genes.h5ad'
    etp.write_h5ad(out_h5ad)
    print(f"  Saved: {out_h5ad}")

    # Subset metadata
    meta = pd.read_csv(metadata_path)
    demo_meta = meta[meta['donor_id'].isin(demo_donors)]
    out_meta = output_dir / 'demo_metadata.csv'
    demo_meta.to_csv(out_meta, index=False)
    print(f"  Saved: {out_meta}")


def create_synthetic_data(output_dir: Path) -> None:
    rng = np.random.default_rng(42)

    n_donors = 10
    n_cells_per_donor = 150
    n_genes = 500

    donor_ids = [f'DEMO{i:04d}' for i in range(1, n_donors + 1)]

    # Build obs
    obs_donor = []
    for d in donor_ids:
        obs_donor.extend([d] * n_cells_per_donor)
    obs = pd.DataFrame({
        'donor_id': obs_donor,
        'predicted_labels_coarse': ['ETP'] * (n_donors * n_cells_per_donor),
    })

    # Build var
    var = pd.DataFrame(index=[f'GENE{i:04d}' for i in range(n_genes)])

    # Sparse expression: ~20 % genes expressed per cell, log-normal positive values
    n_cells = n_donors * n_cells_per_donor
    row_idx, col_idx, vals = [], [], []
    for i in range(n_cells):
        n_expressed = rng.binomial(n_genes, 0.20)
        genes = rng.choice(n_genes, size=n_expressed, replace=False)
        expression = rng.lognormal(mean=0.5, sigma=1.0, size=n_expressed).astype(np.float32)
        row_idx.extend([i] * n_expressed)
        col_idx.extend(genes.tolist())
        vals.extend(expression.tolist())

    import scipy.sparse as sp
    X = sp.csr_matrix((vals, (row_idx, col_idx)), shape=(n_cells, n_genes), dtype=np.float32)

    adata = ad.AnnData(X=X, obs=obs, var=var)
    out_h5ad = output_dir / 'demo_10donors_500genes.h5ad'
    adata.write_h5ad(out_h5ad)
    print(f"Saved synthetic h5ad: {out_h5ad}  ({adata.shape})")

    # Metadata
    meta = pd.DataFrame({
        'donor_id': donor_ids,
        'age': rng.integers(20, 70, size=n_donors),
        'sex': rng.choice(['M', 'F'], size=n_donors),
        'batch': rng.choice(['batch1', 'batch2'], size=n_donors),
    })
    out_meta = output_dir / 'demo_metadata.csv'
    meta.to_csv(out_meta, index=False)
    print(f"Saved metadata: {out_meta}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', help='Path to full h5ad file')
    parser.add_argument('--metadata', help='Path to full metadata CSV')
    parser.add_argument('--output-dir', default='data/demo', help='Output directory')
    parser.add_argument('--synthetic', action='store_true',
                        help='Generate synthetic demo data (no full dataset required)')
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if args.synthetic:
        print("Creating synthetic demo dataset ...")
        create_synthetic_data(output_dir)
    elif args.input:
        if not args.metadata:
            parser.error("--metadata is required when --input is provided")
        subset_real_data(args.input, args.metadata, output_dir)
    else:
        parser.error("Provide either --input (full dataset) or --synthetic")


if __name__ == '__main__':
    main()
