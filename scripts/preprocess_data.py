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
5. Select highly variable genes (HVGs) and filter to HVGs only
6. Clean up preprocessing columns
7. Save preprocessed data

Usage:
    python scripts/preprocess_data.py \\
        --input raw_data/follicular_lymphoma/follicular_lymphoma.h5ad \\
        --output raw_data/follicular_lymphoma/follicular_lymphoma_preprocessed.h5ad \\
        --mt-threshold 20.0 \\
        --min-genes 200 \\
        --max-genes 6000 \\
        --n-hvg 2000

    # Keep all genes (mark HVGs but don't filter)
    python scripts/preprocess_data.py \\
        --input raw.h5ad --output preprocessed.h5ad \\
        --keep-all-genes
"""
import argparse
from pathlib import Path

import numpy as np
import scanpy as sc
import yaml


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
    verbose: bool = True,
) -> sc.AnnData:
    """Apply QC filters to remove low-quality cells.

    Args:
        adata: Input AnnData object
        mt_threshold: Maximum mitochondrial percentage (e.g., 20.0 for 20%)
        min_genes: Minimum number of genes detected per cell
        max_genes: Maximum number of genes detected per cell (potential doublets)
        min_umis: Minimum number of UMIs per cell (optional)
        max_umis: Maximum number of UMIs per cell (optional)
        verbose: If True, print minimal progress messages

    Returns:
        Filtered AnnData object
    """
    if verbose:
        print(f"  {adata.n_obs:,} cells × {adata.n_vars:,} genes")

    # Build filter mask
    filter_mask = np.ones(adata.n_obs, dtype=bool)
    n_removed = 0

    # Mitochondrial filter
    if 'pct_counts_mt' in adata.obs:
        mt_fail = adata.obs['pct_counts_mt'] > mt_threshold
        filter_mask &= ~mt_fail
        n_removed += mt_fail.sum()

    # Gene count filters
    if 'n_genes_by_counts' in adata.obs:
        min_genes_fail = adata.obs['n_genes_by_counts'] < min_genes
        filter_mask &= ~min_genes_fail
        n_removed += min_genes_fail.sum()

        if max_genes is not None:
            max_genes_fail = adata.obs['n_genes_by_counts'] > max_genes
            filter_mask &= ~max_genes_fail
            n_removed += max_genes_fail.sum()

    # UMI filters (optional)
    if min_umis is not None and 'total_counts' in adata.obs:
        min_umi_fail = adata.obs['total_counts'] < min_umis
        filter_mask &= ~min_umi_fail
        n_removed += min_umi_fail.sum()

    if max_umis is not None and 'total_counts' in adata.obs:
        max_umi_fail = adata.obs['total_counts'] > max_umis
        filter_mask &= ~max_umi_fail
        n_removed += max_umi_fail.sum()

    # Apply filter
    adata_filtered = adata[filter_mask].copy()

    if verbose:
        print(f"  QC filtering: {n_removed} cells removed")
        print(f"  {adata_filtered.n_obs:,} cells × {adata_filtered.n_vars:,} genes")

    return adata_filtered


def normalize_data(
    adata: sc.AnnData,
    target_sum: int = 10000,
    log_transform: bool = True,
    verbose: bool = True,
) -> sc.AnnData:
    """Normalize gene expression data.

    Performs CPM (counts per million) normalization to target sum,
    followed by log1p transformation.

    Args:
        adata: Input AnnData object
        target_sum: Target sum for normalization (default 10000 for CPM10k)
        log_transform: Whether to apply log1p transform
        verbose: If True, print minimal progress messages

    Returns:
        Normalized AnnData object
    """
    # Store raw counts in a layer
    adata.layers['counts'] = adata.X.copy()

    # Normalize to target sum (CPM)
    sc.pp.normalize_total(adata, target_sum=target_sum)

    # Log transform
    if log_transform:
        sc.pp.log1p(adata)

    if verbose:
        norm_type = f"CPM {target_sum/1000:.0f}k + log1p" if log_transform else f"CPM {target_sum/1000:.0f}k"
        print(f"  Normalized ({norm_type})")

    return adata


def select_hvgs(
    adata: sc.AnnData,
    n_top_genes: int = 2000,
    flavor: str = 'seurat_v3',
    batch: str = None,
    verbose: bool = True,
) -> sc.AnnData:
    """Select highly variable genes.

    Args:
        adata: Input AnnData object
        n_top_genes: Number of highly variable genes to select
        flavor: Method to use ('seurat_v3', 'seurat', 'cell_ranger')
        batch: Batch variable for batch-aware HVG selection (optional)
        verbose: If True, print minimal progress messages

    Returns:
        AnnData object with HVG annotation in var['highly_variable']
    """
    if flavor == 'seurat_v3' and batch is not None:
        if batch in adata.obs.columns:
            sc.pp.highly_variable_genes(
                adata,
                n_top_genes=n_top_genes,
                flavor=flavor,
                batch_key=batch
            )
        else:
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
    if verbose:
        print(f"  HVG selection: {n_hvg:,} genes")

    return adata


def cleanup_var_columns(adata: sc.AnnData, keep: list = None) -> sc.AnnData:
    """Remove preprocessing-related columns from adata.var.

    Args:
        adata: Input AnnData object
        keep: List of column names to preserve (default: None, removes all preprocessing columns)

    Returns:
        AnnData object with cleaned var columns
    """
    keep = keep or []

    columns_to_drop = ['mt', 'highly_variable', 'mean_counts',
                       'dispersions', 'dispersions_norm', 'highly_variable_rank',
                       'highly_variable_nbatches', 'highly_variable_intersection']

    for col in columns_to_drop:
        if col in adata.var.columns and col not in keep:
            del adata.var[col]

    return adata


def load_config_from_yaml(config_path: str) -> dict:
    """Load preprocessing settings from pipeline.yaml config.

    Args:
        config_path: Path to pipeline.yaml config file

    Returns:
        Dictionary of preprocessing parameters
    """
    with open(config_path) as f:
        config = yaml.safe_load(f)

    preprocess_config = config.get('preprocess', {})

    return {
        'input': preprocess_config.get('raw_h5ad_path', ''),
        'output': preprocess_config.get('raw_h5ad_path', '').rsplit('.', 1)[0] + '_preprocessed.h5ad',
        'mt_threshold': preprocess_config.get('mt_threshold', 20.0),
        'min_genes': preprocess_config.get('min_genes', 200),
        'max_genes': preprocess_config.get('max_genes', 6000),
        'n_hvg': preprocess_config.get('n_hvg', 2000),
        'target_sum': 10000,
        'hvg_flavor': 'seurat_v3',
        'keep_all_genes': False,
    }


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        '--config', '-c',
        help='Path to pipeline.yaml config file (provides defaults for all options)'
    )
    parser.add_argument(
        '--input', '-i',
        help='Path to input h5ad file (overrides config)'
    )
    parser.add_argument(
        '--output', '-o',
        help='Path to output h5ad file (overrides config)'
    )
    parser.add_argument(
        '--mt-threshold',
        type=float,
        help='Maximum mitochondrial percentage (default: 20.0)'
    )
    parser.add_argument(
        '--min-genes',
        type=int,
        help='Minimum genes per cell (default: 200)'
    )
    parser.add_argument(
        '--max-genes',
        type=int,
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
    parser.add_argument(
        '--keep-all-genes',
        action='store_true',
        help='Keep all genes (mark HVGs but do not filter to HVGs only)'
    )
    parser.add_argument(
        '--verbose',
        action='store_true',
        default=True,
        help='Print progress messages (default: True)'
    )

    args = parser.parse_args()

    # Load defaults from config if provided
    config_defaults = {}
    if args.config:
        config_defaults = load_config_from_yaml(args.config)

    # Merge: CLI args override config defaults
    input_path = Path(args.input or config_defaults.get('input', ''))
    output_path = Path(args.output or config_defaults.get('output', ''))
    mt_threshold = args.mt_threshold if args.mt_threshold is not None else config_defaults.get('mt_threshold', 20.0)
    min_genes = args.min_genes if args.min_genes is not None else config_defaults.get('min_genes', 200)
    max_genes = args.max_genes if args.max_genes is not None else config_defaults.get('max_genes', 6000)
    n_hvg = args.n_hvg if args.n_hvg is not None else config_defaults.get('n_hvg', 2000)

    # Validate input file exists
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    # Create output directory if needed
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Load data
    if args.verbose:
        print(f"Preprocessing: {input_path.name}")
    adata = sc.read_h5ad(input_path)
    if args.verbose:
        print(f"  Loading: {adata.n_obs:,} cells × {adata.n_vars:,} genes")

    # Step 1: Calculate QC metrics
    adata = calculate_qc_metrics(adata)

    # Step 2: Apply QC filters
    adata = apply_qc_filters(
        adata,
        mt_threshold=mt_threshold,
        min_genes=min_genes,
        max_genes=max_genes,
        min_umis=args.min_umis,
        max_umis=args.max_umis,
        verbose=args.verbose,
    )

    # Step 3: Normalize
    if not args.skip_normalization:
        adata = normalize_data(
            adata,
            target_sum=args.target_sum,
            log_transform=not args.no_log,
            verbose=args.verbose,
        )

    # Step 4: Select HVGs
    adata = select_hvgs(
        adata,
        n_top_genes=n_hvg,
        flavor=args.hvg_flavor,
        batch=args.batch,
        verbose=args.verbose,
    )

    # Step 4.5: Filter to keep only HVGs (optional)
    if not args.keep_all_genes:
        adata = adata[:, adata.var['highly_variable']].copy()
        if args.verbose:
            print(f"  Filtered to HVGs only")

    # Step 4.6: Clean up preprocessing columns
    keep_columns = ['highly_variable'] if args.keep_all_genes else None
    adata = cleanup_var_columns(adata, keep=keep_columns)

    # Save output
    adata.write_h5ad(output_path)
    if args.verbose:
        print(f"  Saved: {output_path}")
        if args.keep_all_genes:
            print(f"  Final: {adata.n_obs:,} cells × {adata.n_vars:,} genes (all genes)")
        else:
            print(f"  Final: {adata.n_obs:,} cells × {adata.n_vars:,} genes (HVGs)")


if __name__ == '__main__':
    main()
