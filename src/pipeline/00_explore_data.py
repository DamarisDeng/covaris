#!/usr/bin/env python3
"""
Stage 0: Explore Data

Inspect h5ad structure before configuring the pipeline.

Inputs:  config['input']['h5ad_path']
Outputs: Terminal output only
Config:  input.h5ad_path
"""
import argparse
import yaml
import scanpy as sc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, help='Path to pipeline.yaml')
    args = parser.parse_args()

    with open(args.config) as f:
        config = yaml.safe_load(f)

    h5ad_path = config['input']['h5ad_path']
    print(f"[Stage 0] Exploring: {h5ad_path}")

    adata = sc.read_h5ad(h5ad_path)
    print(f"\nDataset: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    # All obs columns with dtype and unique count
    print("\n--- obs columns ---")
    for col in adata.obs.columns:
        n_unique = adata.obs[col].nunique()
        print(f"  {col}: dtype={adata.obs[col].dtype}, {n_unique} unique values")

    # Cell type columns: object dtype with multiple unique values
    celltype_candidates = [
        col for col in adata.obs.columns
        if adata.obs[col].dtype == object and adata.obs[col].nunique() > 1
    ]
    if celltype_candidates:
        print("\n--- Cell type candidates (object columns) ---")
        for col in celltype_candidates:
            counts = adata.obs[col].value_counts()
            print(f"\n  {col} ({len(counts)} unique values):")
            for ct, n in counts.items():
                print(f"    {ct!r}: {n:,} cells")

    # Donor ID candidates
    donor_candidates = [
        col for col in adata.obs.columns
        if any(kw in col.lower() for kw in ('donor', 'sample', 'subject', 'individual', 'patient'))
    ]
    if donor_candidates:
        print("\n--- Donor ID candidates ---")
        for col in donor_candidates:
            unique_ids = sorted(adata.obs[col].astype(str).unique())
            print(f"  {col}: {len(unique_ids)} unique IDs")
            print(f"    First 5: {unique_ids[:5]}")

    print(f"\n--- Genes ---")
    print(f"  Total: {adata.n_vars:,}")
    if len(adata.var.columns) > 0:
        print(f"  var columns: {list(adata.var.columns)}")

    print("\n[Stage 0] Done. Use the above info to fill in pipeline.yaml.")


if __name__ == '__main__':
    main()
