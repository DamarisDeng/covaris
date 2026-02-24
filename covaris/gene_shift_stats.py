"""
Gene shift statistics module for correlating donor-level gene expression
statistics with donor coordinate values.

This module provides functionality to identify genes whose donor-level expression
patterns correlate with external donor coordinates (e.g., trajectory scores,
PC1 values, age, or other continuous metadata).
"""

import warnings
import numpy as np
import pandas as pd
from scipy.stats import pearsonr
from typing import Optional, List
from tqdm import tqdm


def compute_gene_shift_stats(
    adata,
    genes,
    donor_coord,
    donor_id_col: str = "donor_id",
    eps_zero: float = 1e-5,
    tail_q: float = 0.9,
    show_progress: bool = True,
) -> pd.DataFrame:
    """Compute per-gene correlations between donor-level statistics and donor_coord.

    For each gene, computes donor-level statistics (mean expression, variance,
    tail mass) and correlates each with the donor coordinate vector across donors.

    Parameters
    ----------
    adata : AnnData
        Single-cell AnnData object with expression data
    genes : list of str or None
        Genes to analyze. If None, analyzes all genes in adata.var_names
    donor_coord : array-like
        Donor coordinate values (e.g., trajectory scores, PC1 values, age).
        Must be aligned with sorted unique donor_ids in adata.
    donor_id_col : str, default='donor_id'
        Column name in adata.obs containing donor IDs
    eps_zero : float, default=1e-5
        Threshold for considering expression as non-zero
    tail_q : float, default=0.9
        Quantile threshold for tail mass computation (fraction of cells with
        expression above this quantile within each donor)
    show_progress : bool, default=True
        Whether to display a progress bar

    Returns
    -------
    DataFrame
        DataFrame with columns:
        - 'gene': gene name
        - 'mean_correlation': correlation of donor-level mean expression with donor_coord
        - 'var_correlation': correlation of donor-level variance with donor_coord
        - 'tail_correlation': correlation of donor-level tail mass with donor_coord
        - 'n_donors': number of donors with data for this gene
        - 'mean_pvalue': p-value for mean correlation
        - 'var_pvalue': p-value for variance correlation
        - 'tail_pvalue': p-value for tail correlation
        Sorted by mean_correlation (ascending).

    Raises
    ------
    ValueError
        If donor_id_col is not found in adata.obs
        If donor_coord length doesn't match number of unique donors

    Examples
    --------
    >>> import scanpy as sc
    >>> import covaris
    >>> import numpy as np
    >>> adata = sc.read_h5ad('data.h5ad')
    >>> donors = sorted(adata.obs['donor_id'].unique())
    >>> donor_scores = np.random.randn(len(donors))  # Example: PC1 values
    >>> results = covaris.compute_gene_shift_stats(
    ...     adata,
    ...     genes=['CD3D', 'CD8A'],
    ...     donor_coord=donor_scores
    ... )
    >>> results.head()
       gene  mean_correlation  var_correlation  tail_correlation  n_donors
    0  CD8D           -0.324           -0.112            -0.287        74
    1  CD3D           -0.187            0.045            -0.153        74
    """
    # Validate inputs
    if donor_id_col not in adata.obs.columns:
        raise ValueError(f"Column '{donor_id_col}' not found in adata.obs")

    # Get sorted unique donor IDs
    donors = sorted(adata.obs[donor_id_col].astype(str).unique())
    n_donors = len(donors)

    # Convert donor_coord to numpy array
    donor_coord = np.asarray(donor_coord)

    # Validate donor_coord length
    if len(donor_coord) != n_donors:
        raise ValueError(
            f"donor_coord length ({len(donor_coord)}) doesn't match "
            f"number of unique donors ({n_donors})"
        )

    # Default to all genes if None
    if genes is None:
        genes = adata.var_names.tolist()

    results = []

    gene_iter = tqdm(genes, desc="Computing gene shift stats") if show_progress else genes

    for gene in gene_iter:
        if gene not in adata.var_names:
            warnings.warn(f"Gene '{gene}' not found in adata.var_names, skipping.")
            continue

        # Get gene expression data
        gene_idx = adata.var_names.get_loc(gene)
        gene_expr = adata.X[:, gene_idx]

        # Handle sparse matrices
        if hasattr(gene_expr, "toarray"):
            gene_expr = gene_expr.toarray().flatten()
        else:
            gene_expr = np.asarray(gene_expr).flatten()

        # Create DataFrame for per-donor computation
        expr_df = pd.DataFrame({
            'expression': gene_expr,
            'donor_id': adata.obs[donor_id_col].astype(str).values
        })

        # Compute per-donor statistics
        donor_stats = []
        for donor in donors:
            donor_expr = expr_df[expr_df['donor_id'] == donor]['expression'].values

            if len(donor_expr) == 0:
                # Donor has no cells for this gene
                continue

            # Mean expression
            mean_val = np.mean(donor_expr)

            # Variance
            var_val = np.var(donor_expr, ddof=1) if len(donor_expr) > 1 else 0.0

            # Tail mass: fraction above donor-specific quantile
            if len(donor_expr) > 1:
                # Compute quantile threshold only on positive values
                positive_expr = donor_expr[donor_expr > eps_zero]
                if len(positive_expr) > 1:
                    threshold = np.percentile(positive_expr, tail_q * 100)
                    tail_mass = np.mean(donor_expr > threshold)
                else:
                    tail_mass = 0.0
            else:
                tail_mass = 0.0

            donor_stats.append({
                'donor_id': donor,
                'mean': mean_val,
                'variance': var_val,
                'tail_mass': tail_mass
            })

        if len(donor_stats) < 3:
            # Not enough donors for meaningful correlation
            results.append({
                'gene': gene,
                'mean_correlation': np.nan,
                'var_correlation': np.nan,
                'tail_correlation': np.nan,
                'n_donors': len(donor_stats),
                'mean_pvalue': np.nan,
                'var_pvalue': np.nan,
                'tail_pvalue': np.nan,
            })
            continue

        # Convert to arrays for correlation
        stats_df = pd.DataFrame(donor_stats)
        donor_ids_in_stats = stats_df['donor_id'].tolist()

        # Map donor IDs to indices for aligning with donor_coord
        donor_to_idx = {donor: i for i, donor in enumerate(donors)}
        coord_indices = [donor_to_idx[d] for d in donor_ids_in_stats]
        coord_values = donor_coord[coord_indices]

        # Compute correlations
        mean_corr, mean_pval = _safe_correlation(stats_df['mean'].values, coord_values)
        var_corr, var_pval = _safe_correlation(stats_df['variance'].values, coord_values)
        tail_corr, tail_pval = _safe_correlation(stats_df['tail_mass'].values, coord_values)

        results.append({
            'gene': gene,
            'mean_correlation': mean_corr,
            'var_correlation': var_corr,
            'tail_correlation': tail_corr,
            'n_donors': len(donor_stats),
            'mean_pvalue': mean_pval,
            'var_pvalue': var_pval,
            'tail_pvalue': tail_pval,
        })

    # Create DataFrame and sort
    df = pd.DataFrame(results)
    df = df.sort_values('mean_correlation').reset_index(drop=True)

    return df


def _safe_correlation(x: np.ndarray, y: np.ndarray) -> tuple:
    """Safely compute Pearson correlation, handling edge cases.

    Parameters
    ----------
    x, y : array-like
        Arrays to correlate

    Returns
    -------
    correlation : float
        Pearson correlation coefficient, or np.nan if computation fails
    pvalue : float
        Two-tailed p-value, or np.nan if computation fails
    """
    # Mask out NaN/Inf values
    mask = np.isfinite(x) & np.isfinite(y)
    x_valid = x[mask]
    y_valid = y[mask]

    if len(x_valid) < 3:
        return np.nan, np.nan

    # Check for constant inputs
    if np.std(x_valid) == 0 or np.std(y_valid) == 0:
        return np.nan, np.nan

    try:
        corr, pval = pearsonr(x_valid, y_valid)
        return corr, pval
    except Exception:
        return np.nan, np.nan
