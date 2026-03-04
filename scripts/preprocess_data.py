#!/usr/bin/env python3
"""
Preprocess Single-Cell RNA-seq Data

Performs quality control filtering, normalization, and highly variable gene (HVG) selection
on single-cell RNA-seq data stored in h5ad format.

Steps:
1. Load raw h5ad file
2. Calculate QC metrics (mitochondrial content, gene counts, UMI counts)
3. Apply QC filters
4. Normalize (CPM 10k + log1p)
5. Select highly variable genes (HVGs)
6. Save preprocessed data

Usage:
    python scripts/preprocess_data.py \\
        --input raw_data/follicular_lymphoma/follicular_lymphoma.h5ad \\
        --output raw_data/follicular_lymphoma/follicular_lymphoma_preprocessed.h5ad \\
        --mt-threshold 20.0 \\
        --min-genes 200 \\
        --max-genes 6000 \\
        --n-hvg 2000
"""
import argparse
from pathlib import Path

import numpy as np
import scanpy as sc


def calculate_qc_metrics(adata: sc.AnnData) -> sc.AnnData:
    """Calculate QC metrics if not already present."""
    # Check if mt (mitochondrial) ratio already exists
    if 'pct_counts_mt' not in adata.obs.columns:
        # Identify mitochondrial genes (start with 'MT-')
        adata.var['mt'] = adata.var_names.str.startswith('MT-')
        if adata.var['mt'].sum() == 0:
            # Try alternative mitochondrial gene patterns
            adata.var['mt'] = adata.var_names.str.startswith('mt')
        sc.pp.calculate_qc_metrics(
            adata,
            qc_vars=['mt'],
            percent_top=None,
            log1p=False,
            inplace=True
        )
    return adata


def apply_qc_filters(
    adata: sc.AnnData,
    mt_threshold: float,
    min_genes: int,
    max_genes: int,
    min_umis: int = None,
    max_umis: int = None,
) -> sc.AnnData:
    """Apply QC filters to remove low-quality cells.

    Args:
        adata: Input AnnData object
        mt_threshold: Maximum mitochondrial percentage (e.g., 20.0 for 20%)
        min_genes: Minimum number of genes detected per cell
        max_genes: Maximum number of genes detected per cell (potential doublets)
        min_umis: Minimum number of UMIs per cell (optional)
        max_umis: Maximum number of UMIs per cell (optional)

    Returns:
        Filtered AnnData object
    """
    print(f"\n[QC Filtering] Initial: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    # Print QC stats before filtering
    if 'pct_counts_mt' in adata.obs:
        mt_median = adata.obs['pct_counts_mt'].median()
        print(f"  Mitochondrial % (median): {mt_median:.2f}")
    if 'n_genes_by_counts' in adata.obs:
        gene_median = adata.obs['n_genes_by_counts'].median()
        print(f"  Genes per cell (median): {gene_median:.0f}")

    # Build filter mask
    filter_mask = np.ones(adata.n_obs, dtype=bool)

    # Mitochondrial filter
    if 'pct_counts_mt' in adata.obs:
        mt_fail = adata.obs['pct_counts_mt'] > mt_threshold
        filter_mask &= ~mt_fail
        print(f"  MT > {mt_threshold}%: {mt_fail.sum():,} cells removed")

    # Gene count filters
    if 'n_genes_by_counts' in adata.obs:
        min_genes_fail = adata.obs['n_genes_by_counts'] < min_genes
        filter_mask &= ~min_genes_fail
        print(f"  Genes < {min_genes}: {min_genes_fail.sum():,} cells removed")

        if max_genes is not None:
            max_genes_fail = adata.obs['n_genes_by_counts'] > max_genes
            filter_mask &= ~max_genes_fail
            print(f"  Genes > {max_genes}: {max_genes_fail.sum():,} cells removed")

    # UMI filters (optional)
    if min_umis is not None and 'total_counts' in adata.obs:
        min_umi_fail = adata.obs['total_counts'] < min_umis
        filter_mask &= ~min_umi_fail
        print(f"  UMIs < {min_umis}: {min_umi_fail.sum():,} cells removed")

    if max_umis is not None and 'total_counts' in adata.obs:
        max_umi_fail = adata.obs['total_counts'] > max_umis
        filter_mask &= ~max_umi_fail
        print(f"  UMIs > {max_umis}: {max_umi_fail.sum():,} cells removed")

    # Apply filter
    n_removed = (~filter_mask).sum()
    adata_filtered = adata[filter_mask].copy()

    print(f"  Total cells removed: {n_removed:,}")
    print(f"  Remaining: {adata_filtered.n_obs:,} cells x {adata_filtered.n_vars:,} genes")

    return adata_filtered


def normalize_data(
    adata: sc.AnnData,
    target_sum: int = 10000,
    log_transform: bool = True,
) -> sc.AnnData:
    """Normalize gene expression data.

    Performs CPM (counts per million) normalization to target sum,
    followed by log1p transformation.

    Args:
        adata: Input AnnData object
        target_sum: Target sum for normalization (default 10000 for CPM10k)
        log_transform: Whether to apply log1p transform

    Returns:
        Normalized AnnData object
    """
    print(f"\n[Normalization] CPM {target_sum/1000:.0f}k" +
          (f" + log1p" if log_transform else ""))

    # Store raw counts in a layer
    adata.layers['counts'] = adata.X.copy()

    # Normalize to target sum (CPM)
    sc.pp.normalize_total(adata, target_sum=target_sum)

    # Log transform
    if log_transform:
        sc.pp.log1p(adata)

    print(f"  Normalized data stored in adata.X")
    print(f"  Raw counts stored in adata.layers['counts']")

    return adata


def select_hvgs(
    adata: sc.AnnData,
    n_top_genes: int = 2000,
    flavor: str = 'seurat_v3',
    batch: str = None,
) -> sc.AnnData:
    """Select highly variable genes.

    Args:
        adata: Input AnnData object
        n_top_genes: Number of highly variable genes to select
        flavor: Method to use ('seurat_v3', 'seurat', 'cell_ranger')
        batch: Batch variable for batch-aware HVG selection (optional)

    Returns:
        AnnData object with HVG annotation in var['highly_variable']
    """
    print(f"\n[HVG Selection] Selecting top {n_top_genes} genes")
    print(f"  Method: {flavor}")

    if flavor == 'seurat_v3' and batch is not None:
        if batch in adata.obs.columns:
            print(f"  Batch variable: {batch}")
            sc.pp.highly_variable_genes(
                adata,
                n_top_genes=n_top_genes,
                flavor=flavor,
                batch_key=batch
            )
        else:
            print(f"  Warning: batch column '{batch}' not found, using unbatched selection")
            sc.pp.highly_variable_genes(
                adata,
                n_top_genes=n_top_genes,
                flavor=flavor
            )
    else:
        sc.pp.highly_variable_genes(
            adata,
            n_top_genes=n_top_genes,
            flavor=flavor
        )

    n_hvg = adata.var['highly_variable'].sum()
    print(f"  Selected: {n_hvg} highly variable genes")

    return adata


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        '--input', '-i',
        required=True,
        help='Path to input h5ad file'
    )
    parser.add_argument(
        '--output', '-o',
        required=True,
        help='Path to output h5ad file'
    )
    parser.add_argument(
        '--mt-threshold',
        type=float,
        default=20.0,
        help='Maximum mitochondrial percentage (default: 20.0)'
    )
    parser.add_argument(
        '--min-genes',
        type=int,
        default=200,
        help='Minimum genes per cell (default: 200)'
    )
    parser.add_argument(
        '--max-genes',
        type=int,
        default=6000,
        help='Maximum genes per cell, potential doublets (default: 6000)'
    )
    parser.add_argument(
        '--min-umis',
        type=int,
        default=None,
        help='Minimum UMIs per cell (default: None)'
    )
    parser.add_argument(
        '--max-umis',
        type=int,
        default=None,
        help='Maximum UMIs per cell (default: None)'
    )
    parser.add_argument(
        '--n-hvg',
        type=int,
        default=2000,
        help='Number of highly variable genes to select (default: 2000)'
    )
    parser.add_argument(
        '--target-sum',
        type=int,
        default=10000,
        help='Target sum for CPM normalization (default: 10000)'
    )
    parser.add_argument(
        '--hvg-flavor',
        choices=['seurat_v3', 'seurat', 'cell_ranger'],
        default='seurat_v3',
        help='HVG selection method (default: seurat_v3)'
    )
    parser.add_argument(
        '--batch',
        default=None,
        help='Batch variable for batch-aware HVG selection (default: None)'
    )
    parser.add_argument(
        '--skip-normalization',
        action='store_true',
        help='Skip normalization if data is already normalized'
    )
    parser.add_argument(
        '--no-log',
        action='store_true',
        help='Skip log transformation after normalization'
    )

    args = parser.parse_args()

    # Validate input file exists
    input_path = Path(args.input)
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    # Create output directory if needed
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Print configuration
    print("=" * 60)
    print("Preprocessing Configuration")
    print("=" * 60)
    print(f"Input:  {input_path}")
    print(f"Output: {output_path}")
    print(f"\nQC Thresholds:")
    print(f"  Mitochondrial %: <= {args.mt_threshold}")
    print(f"  Genes per cell: {args.min_genes} - {args.max_genes}")
    if args.min_umis:
        print(f"  Min UMIs: {args.min_umis}")
    if args.max_umis:
        print(f"  Max UMIs: {args.max_umis}")
    print(f"\nNormalization:")
    if args.skip_normalization:
        print(f"  Skipping normalization")
    else:
        print(f"  CPM target: {args.target_sum}")
        print(f"  Log transform: {not args.no_log}")
    print(f"\nHVG Selection:")
    print(f"  Number of genes: {args.n_hvg}")
    print(f"  Method: {args.hvg_flavor}")
    if args.batch:
        print(f"  Batch variable: {args.batch}")
    print("=" * 60)

    # Load data
    print(f"\n[Loading] {input_path}")
    adata = sc.read_h5ad(input_path)
    print(f"  Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    # Step 1: Calculate QC metrics
    adata = calculate_qc_metrics(adata)

    # Step 2: Apply QC filters
    adata = apply_qc_filters(
        adata,
        mt_threshold=args.mt_threshold,
        min_genes=args.min_genes,
        max_genes=args.max_genes,
        min_umis=args.min_umis,
        max_umis=args.max_umis,
    )

    # Step 3: Normalize
    if not args.skip_normalization:
        adata = normalize_data(
            adata,
            target_sum=args.target_sum,
            log_transform=not args.no_log,
        )

    # Step 4: Select HVGs
    adata = select_hvgs(
        adata,
        n_top_genes=args.n_hvg,
        flavor=args.hvg_flavor,
        batch=args.batch,
    )

    # Save output
    print(f"\n[Saving] {output_path}")
    adata.write_h5ad(output_path)
    print(f"  Saved: {output_path}")

    # Summary
    print("\n" + "=" * 60)
    print("Preprocessing Summary")
    print("=" * 60)
    print(f"Output: {output_path}")
    print(f"Final: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
    if 'highly_variable' in adata.var.columns:
        n_hvg = adata.var['highly_variable'].sum()
        print(f"HVGs: {n_hvg} genes")
    print("=" * 60)


if __name__ == '__main__':
    main()
