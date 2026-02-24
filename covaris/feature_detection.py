"""
Feature detection module for identifying genes that correlate with sample-level similarity.

This module implements symmetric KL divergence-based feature prioritization:
- For each gene g, construct a sample-sample dissimilarity matrix Dg based on
  symmetric KL divergence between gene expression distributions across samples
- Compute correlation rho_g = corr(vec(Dg), vec(S)) where S is the sample-level
  similarity matrix
- Rank genes by |rho_g| to identify those most aligned with population structure

Key improvements for robustness and interpretability:
- Epsilon-based zero detection (eps_zero=1e-5) for handling near-zero values
- Zero bin as explicit first element in histogram (not encoded in bin edges)
- Pseudocount smoothing with alpha=0.5 (Jeffreys prior)
- Log-scale bins for positive expression to handle single-cell zero-inflation
- Per-donor coverage metrics to avoid confounding by different cell counts
- Modular design separating coverage computation, histogram construction, and divergence
"""

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import entropy, pearsonr
from tqdm import tqdm
from typing import Optional, Tuple


# =============================================================================
# Layer 1: Histogram Construction (Binning Strategy)
# =============================================================================

def construct_expression_bins(
    expr_values,
    n_positive_bins: int = 9,
    zero_bin: bool = True,
    max_positive: Optional[float] = None,
    min_positive_floor: float = 1e-3,
    eps_zero: float = 1e-5
) -> np.ndarray:
    """Construct bins for zero-inflated single-cell expression.

    Creates a histogram bin structure designed for single-cell expression data,
    which is characterized by zero-inflation (many cells with no expression)
    and heavy-tailed positive expression spanning orders of magnitude.

    Structure:
    - Bin edges for POSITIVE values only (log-spaced)
    - Zero handling is done separately in build_histogram()

    Parameters
    ----------
    expr_values : array-like
        Expression values across all cells (for determining range)
    n_positive_bins : int, default=9
        Number of bins for positive expression
    zero_bin : bool, default=True
        Whether to treat zero as its own bin (recommended for scRNA-seq data)
    max_positive : float, optional
        Maximum value for last positive bin (default: 99th percentile of data)
    min_positive_floor : float, default=1e-3
        Minimum floor for first positive bin (prevents log(0) issues)
    eps_zero : float, default=1e-5
        Threshold for zero detection (values <= eps_zero are excluded from bin edges)

    Returns
    -------
    bin_edges : ndarray
        Bin edges for positive expression values only

    Examples
    --------
    >>> expr = np.array([0, 0, 0.1, 0.5, 1.0, 5.0, 10.0])
    >>> edges = construct_expression_bins(expr, n_positive_bins=3, zero_bin=True)
    >>> len(edges)
    4  # log-spaced edges for positive values only
    """
    expr_values = np.asarray(expr_values)
    positive_values = expr_values[expr_values > eps_zero]

    if len(positive_values) == 0:
        # All zeros - return simple bins
        return np.array([0, 1])

    if max_positive is None:
        # Use 99th percentile to be robust to outliers
        max_positive = np.percentile(positive_values, 99)

    if zero_bin:
        # Log-spaced bins for positive values only
        # Zero handling is done separately in build_histogram()
        min_positive = max(np.min(positive_values), min_positive_floor)
        positive_edges = np.logspace(
            np.log10(min_positive),
            np.log10(max_positive),
            n_positive_bins + 1
        )
        return positive_edges
    else:
        # All bins linear from 0
        return np.linspace(0, max_positive, n_positive_bins + 1)


def build_histogram(expr: np.ndarray, bin_edges: np.ndarray, eps_zero: float = 1e-5) -> np.ndarray:
    """Build histogram counts with explicit zero bin.

    Returns a 1D array where:
    - counts[0] = number of values with expr <= eps_zero
    - counts[1:] = histogram of values with expr > eps_zero using bin_edges

    Parameters
    ----------
    expr : array-like
        Expression values
    bin_edges : ndarray
        Bin edges for POSITIVE values only (does not include zero threshold)
    eps_zero : float, default=1e-5
        Threshold for zero bin (values <= eps_zero go in bin 0)

    Returns
    -------
    counts : ndarray
        Raw histogram counts (not normalized). First bin is zero count.
    """
    expr = np.asarray(expr)

    # Compute zero bin: values <= eps_zero
    zero_mask = expr <= eps_zero
    n_zeros = zero_mask.sum()

    # Build histogram on positive values only
    positive_expr = expr[~zero_mask]
    positive_counts, _ = np.histogram(positive_expr, bins=bin_edges, density=False)

    # Prepend zero bin
    return np.concatenate([[n_zeros], positive_counts])


# =============================================================================
# Layer 2: Smoothing and Divergence Computation
# =============================================================================

def smooth_histogram(counts: np.ndarray, alpha: float = 0.5) -> np.ndarray:
    """Apply Dirichlet prior (additive/Laplace smoothing) to histogram counts.

    Uses pseudocount smoothing instead of post-normalization epsilon. This is
    equivalent to placing a Dirichlet(alpha, ..., alpha) prior on the distribution,
    which has a principled Bayesian interpretation.

    Formula: smoothed_p[i] = (counts[i] + alpha) / (sum(counts) + alpha * n_bins)

    Parameters
    ----------
    counts : ndarray
        Raw histogram bin counts (not probabilities)
    alpha : float, default=0.5
        Pseudocount per bin (alpha=0.5 is Jeffreys prior, alpha=1 is Laplace smoothing)

    Returns
    -------
    probs : ndarray
        Smoothed probability distribution that sums to 1

    Examples
    --------
    >>> counts = np.array([10, 2, 0, 0])
    >>> smooth_histogram(counts, alpha=0.5)
    array([0.75, 0.179, 0.036, 0.036])  # All bins now have non-zero probability
    """
    smoothed = counts + alpha
    return smoothed / smoothed.sum()


def symmetric_kl_divergence_from_histograms(
    hist1: np.ndarray,
    hist2: np.ndarray,
    alpha: float = 0.5
) -> float:
    """Compute symmetric KL divergence between two histograms using pseudocount smoothing.

    The symmetric KL divergence is defined as:
        D(p || q) + D(q || p)
    where D is the standard Kullback-Leibler divergence.

    Pseudocount smoothing ensures KL is always defined even when some bins have
    zero counts in one or both histograms.

    Parameters
    ----------
    hist1 : ndarray
        Raw histogram counts for sample 1
    hist2 : ndarray
        Raw histogram counts for sample 2
    alpha : float, default=0.5
        Pseudocount per bin (Jeffreys prior)

    Returns
    -------
    float
        Symmetric KL divergence value. Returns np.nan if both histograms are empty.

    Examples
    --------
    >>> h1 = np.array([10, 2, 1, 0])  # 4 bins
    >>> h2 = np.array([5, 5, 2, 1])
    >>> symmetric_kl_divergence_from_histograms(h1, h2, alpha=0.5)
    0.123...
    """
    # Check if both are empty
    if hist1.sum() == 0 and hist2.sum() == 0:
        return np.nan

    # Apply pseudocount smoothing
    p = smooth_histogram(hist1, alpha=alpha)
    q = smooth_histogram(hist2, alpha=alpha)

    # Compute symmetric KL divergence
    kl_pq = entropy(p, q)
    kl_qp = entropy(q, p)

    return kl_pq + kl_qp


def symmetric_kl_divergence(
    expr1: np.ndarray,
    expr2: np.ndarray,
    alpha: float = 0.5,
    n_positive_bins: int = 9,
    zero_bin: bool = True,
    eps_zero: float = 1e-5
) -> float:
    """Compute symmetric KL divergence between two empirical expression distributions.

    This is a convenience function that combines bin construction, histogram building,
    and divergence computation. For more control, use the component functions directly.

    .. note::
        This function uses pair-specific bins (constructed from concatenated expr1 and expr2).
        It is intended for diagnostics and debugging only. The main ranking pipeline uses
        gene-level shared bins via `compute_gene_dissimilarity_matrix()`.

    Parameters
    ----------
    expr1 : array-like
        Single-cell expression values for a gene in sample 1
    expr2 : array-like
        Single-cell expression values for a gene in sample 2
    alpha : float, default=0.5
        Pseudocount per bin (Jeffreys prior)
    n_positive_bins : int, default=9
        Number of bins for positive expression
    zero_bin : bool, default=True
        Whether to treat zero as its own bin
    eps_zero : float, default=1e-5
        Threshold for zero bin (values <= eps_zero go in bin 0)

    Returns
    -------
    float
        Symmetric KL divergence value. Returns np.nan if both samples are empty.

    Examples
    --------
    >>> expr1 = np.array([0, 0, 0.1, 0.5, 1.0, 2.0, 5.0])
    >>> expr2 = np.array([0, 0.1, 0.3, 0.4, 0.8, 1.5, 3.0])
    >>> symmetric_kl_divergence(expr1, expr2)
    0.123...
    """
    expr1 = np.asarray(expr1)
    expr2 = np.asarray(expr2)

    # Handle empty arrays
    if len(expr1) == 0 or len(expr2) == 0:
        return np.nan

    # Construct shared bins from combined data
    combined_expr = np.concatenate([expr1, expr2])
    bin_edges = construct_expression_bins(
        combined_expr,
        n_positive_bins=n_positive_bins,
        zero_bin=zero_bin,
        eps_zero=eps_zero
    )

    # Build histograms with eps_zero threshold
    hist1 = build_histogram(expr1, bin_edges, eps_zero=eps_zero)
    hist2 = build_histogram(expr2, bin_edges, eps_zero=eps_zero)

    # Compute symmetric KL divergence with smoothing
    return symmetric_kl_divergence_from_histograms(hist1, hist2, alpha=alpha)


# =============================================================================
# Layer 3: Gene-Level Dissimilarity Matrix
# =============================================================================

def get_donor_to_index_mapping(adata, donor_id_col: str = 'donor_id') -> Tuple[list, dict]:
    """Get sorted list of unique donor IDs and mapping to matrix indices.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    donor_id_col : str, default='donor_id'
        Column name in adata.obs containing donor/sample IDs

    Returns
    -------
    donors : list
        Sorted list of unique donor IDs
    donor_to_idx : dict
        Dictionary mapping donor ID to matrix index
    """
    donors = sorted(adata.obs[donor_id_col].unique().astype(str))
    donor_to_idx = {donor: i for i, donor in enumerate(donors)}
    return donors, donor_to_idx


def _precompute_donor_indices(
    adata,
    donor_id_col: str = 'donor_id'
) -> Tuple[list, dict, dict]:
    """Precompute cell indices for each donor to avoid repeated filtering.

    This is an internal optimization function used by compute_gene_dissimilarity_matrix
    and compute_gene_coverage_metrics to avoid pandas DataFrame operations.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    donor_id_col : str, default='donor_id'
        Column name in adata.obs containing donor/sample IDs

    Returns
    -------
    donors : list
        Sorted list of unique donor IDs
    donor_to_idx : dict
        Dictionary mapping donor ID to matrix index
    cell_indices_by_donor : dict
        Dictionary mapping donor ID to numpy array of cell indices
    """
    donor_ids = adata.obs[donor_id_col].astype(str).values
    donors = sorted(np.unique(donor_ids))
    donor_to_idx = {donor: i for i, donor in enumerate(donors)}

    # Precompute cell indices for each donor
    cell_indices_by_donor = {
        donor: np.where(donor_ids == donor)[0]
        for donor in donors
    }

    return donors, donor_to_idx, cell_indices_by_donor


def _build_donor_histogram_counts(
    gene_expr: np.ndarray,
    cell_indices_by_donor: dict,
    donors: list,
    bin_edges: np.ndarray,
    eps_zero: float = 1e-5
) -> np.ndarray:
    """Build per-donor histogram count matrix C (N_donors × N_bins).

    For each donor, computes a histogram of gene expression with:
    - Bin 0: count of values <= eps_zero (zeros)
    - Bins 1+: histogram of positive values using bin_edges

    This avoids repeated histogram construction per donor pair.

    Parameters
    ----------
    gene_expr : ndarray, shape (n_cells,)
        Gene expression values for all cells
    cell_indices_by_donor : dict
        Dictionary mapping donor ID to numpy array of cell indices
    donors : list
        Sorted list of donor IDs (determines row order)
    bin_edges : ndarray
        Bin edges for positive expression values (length = n_positive_bins + 1)
    eps_zero : float, default=1e-5
        Threshold for zero bin (values <= eps_zero go in bin 0)

    Returns
    -------
    C : ndarray, shape (n_donors, n_bins)
        Count matrix where C[i, j] is the count for donor i in bin j
        Bin 0 = zero count, Bins 1+ = positive expression bins
        n_bins = 1 (zero) + len(bin_edges) - 1 (positive bins)
    """
    n_donors = len(donors)
    # np.histogram returns len(bin_edges) - 1 counts
    n_positive_bins = len(bin_edges) - 1
    n_bins = n_positive_bins + 1  # +1 for zero bin

    # Initialize count matrix
    C = np.zeros((n_donors, n_bins), dtype=np.float64)

    for i, donor in enumerate(donors):
        indices = cell_indices_by_donor[donor]
        donor_expr = gene_expr[indices]

        # Count zeros (bin 0)
        zero_mask = donor_expr <= eps_zero
        C[i, 0] = zero_mask.sum()

        # Histogram positive values (bins 1+)
        positive_expr = donor_expr[~zero_mask]
        if len(positive_expr) > 0:
            positive_counts, _ = np.histogram(positive_expr, bins=bin_edges, density=False)
            C[i, 1:] = positive_counts

    return C


def _compute_symmetric_kl_matrix(P: np.ndarray) -> np.ndarray:
    """Compute symmetric KL matrix from probability matrix using vectorized ops.

    Given probability matrix P (N donors × B bins), computes the symmetric KL
    divergence matrix Dg where Dg[i,j] = KL(P[i] || P[j]) + KL(P[j] || P[i]).

    Uses vectorized matrix operations instead of Python loops over pairs.

    Derivation:
    - KL(i||j) = sum_b P[i,b] * log(P[i,b] / P[j,b])
    - Let L = log(P), then KL(i||j) = sum_b P[i,b] * (L[i,b] - L[j,b])
  - Let u[i] = sum_b P[i,b] * L[i,b] (negative entropy of i)
  - Let A[i,j] = sum_b P[i,b] * L[j,b] (cross-entropy)
  - KL(i||j) = u[i] - A[i,j]
  - symKL[i,j] = (u[i] - A[i,j]) + (u[j] - A[j,i])

    Parameters
    ----------
    P : ndarray, shape (n_donors, n_bins)
        Probability matrix where P[i,j] > 0 for all i, j

    Returns
    -------
    Dg : ndarray, shape (n_donors, n_donors)
        Symmetric KL divergence matrix with diagonal = 0
    """
    L = np.log(P)  # element-wise log (safe: P has no zeros due to smoothing)

    # u[i] = sum_b P[i,b] * log(P[i,b]) = negative entropy
    u = np.sum(P * L, axis=1)  # shape (n_donors,)

    # A[i,j] = sum_b P[i,b] * log(P[j,b]) = cross-entropy
    A = P @ L.T  # shape (n_donors, n_donors)

    # KL(i||j) = u[i] - A[i,j]
    # symKL[i,j] = KL(i||j) + KL(j||i) = u[i] - A[i,j] + u[j] - A[j,i]
    u_col = u.reshape(-1, 1)  # column vector
    u_row = u.reshape(1, -1)   # row vector
    Dg = (u_col - A) + (u_row - A.T)

    # Set diagonal to 0 (same sample has zero divergence to itself)
    np.fill_diagonal(Dg, 0.0)

    return Dg


def compute_gene_coverage_metrics(
    adata,
    gene: str,
    donor_id_col: str = 'donor_id',
    eps_zero: float = 1e-5,
    _cell_indices_by_donor: Optional[dict] = None,
    _donors: Optional[list] = None
) -> dict:
    """Compute donor-level coverage metrics for a gene.

    Metrics are computed per-donor to avoid confounding by different cell counts.

    Parameters
    ----------
    adata : AnnData
        Single-cell AnnData object
    gene : str
        Gene name (must be in adata.var_names)
    donor_id_col : str, default='donor_id'
        Column name in adata.obs containing donor IDs
    eps_zero : float, default=1e-5
        Threshold for considering expression as non-zero
    _cell_indices_by_donor : dict, optional
        Precomputed cell indices by donor (internal optimization)
    _donors : list, optional
        Precomputed donor list (internal optimization)

    Returns
    -------
    dict
        Coverage metrics:
        - 'n_donors': Total number of donors
        - 'n_donors_expressed': Number of donors with any expression > eps_zero
        - 'frac_donors_expressed': Fraction of donors with expression
        - 'median_frac_nonzero': Median of (nonzero cells / total cells) per donor
        - 'iqr_frac_nonzero': IQR of per-donor nonzero fractions
        - 'median_nonzero_cells': Median number of nonzero cells per donor

    Raises
    ------
    KeyError
        If gene is not found in adata.var_names
    ValueError
        If donor_id_col is not found in adata.obs

    Examples
    --------
    >>> import scanpy as sc
    >>> adata = sc.read_h5ad('data.h5ad')
    >>> metrics = compute_gene_coverage_metrics(adata, 'CD3D')
    >>> metrics['frac_donors_expressed']
    0.95
    """
    # Validate inputs
    if gene not in adata.var_names:
        raise KeyError(f"Gene '{gene}' not found in adata.var_names")
    if donor_id_col not in adata.obs.columns:
        raise ValueError(f"Column '{donor_id_col}' not found in adata.obs")

    # Get gene expression data
    gene_idx = adata.var_names.get_loc(gene)
    gene_expr = adata.X[:, gene_idx]

    # Handle sparse matrices
    if hasattr(gene_expr, "toarray"):
        gene_expr = gene_expr.toarray().flatten()
    else:
        gene_expr = np.asarray(gene_expr).flatten()

    # Use precomputed indices if provided, otherwise compute
    if _cell_indices_by_donor is None or _donors is None:
        _, _, _cell_indices_by_donor = _precompute_donor_indices(adata, donor_id_col)
        _donors = sorted(_cell_indices_by_donor.keys())

    # Compute per-donor metrics without pandas groupby
    n_cells_list = []
    n_nonzero_cells_list = []
    frac_nonzero_list = []

    for donor in _donors:
        indices = _cell_indices_by_donor[donor]
        donor_expr = gene_expr[indices]
        n_cells = len(donor_expr)
        n_nonzero = (donor_expr > eps_zero).sum()
        frac_nonzero = n_nonzero / n_cells if n_cells > 0 else 0.0

        n_cells_list.append(n_cells)
        n_nonzero_cells_list.append(n_nonzero)
        frac_nonzero_list.append(frac_nonzero)

    # Summarize across donors
    n_donors = len(_donors)
    n_nonzero_cells_arr = np.array(n_nonzero_cells_list)
    n_donors_expressed = (n_nonzero_cells_arr > 0).sum()
    frac_donors_expressed = n_donors_expressed / n_donors

    frac_nonzero_vals = np.array(frac_nonzero_list)
    median_frac_nonzero = np.median(frac_nonzero_vals)
    q25, q75 = np.percentile(frac_nonzero_vals, [25, 75])
    iqr_frac_nonzero = q75 - q25

    median_nonzero_cells = np.median(n_nonzero_cells_arr)

    return {
        'n_donors': n_donors,
        'n_donors_expressed': n_donors_expressed,
        'frac_donors_expressed': frac_donors_expressed,
        'median_frac_nonzero': median_frac_nonzero,
        'iqr_frac_nonzero': iqr_frac_nonzero,
        'median_nonzero_cells': median_nonzero_cells
    }


def compute_gene_dissimilarity_matrix(
    adata,
    gene: str,
    donor_id_col: str = 'donor_id',
    alpha: float = 0.5,
    n_positive_bins: int = 9,
    zero_bin: bool = True,
    eps_zero: float = 1e-5,
    _cell_indices_by_donor: Optional[dict] = None,
    _donors: Optional[list] = None
) -> np.ndarray:
    """Construct the gene-specific sample-sample dissimilarity matrix Dg.

    For a given gene g, constructs an N x N matrix where N is the number of
    samples (donors). Entry (i, j) contains the symmetric KL divergence between
    the empirical expression distributions of gene g in samples i and j.

    Uses:
    - Zero bin + log-scale positive bins for single-cell data
    - Pseudocount smoothing with alpha=0.5 (Jeffreys prior)
    - Epsilon threshold for zero detection (eps_zero)
    - Vectorized matrix operations for performance (no Python loops over pairs)

    Parameters
    ----------
    adata : AnnData
        Single-cell AnnData object with expression data
    gene : str
        Gene name (must be in adata.var_names)
    donor_id_col : str, default='donor_id'
        Column name in adata.obs containing sample IDs
    alpha : float, default=0.5
        Pseudocount per bin (Jeffreys prior)
    n_positive_bins : int, default=9
        Number of bins for positive expression
    zero_bin : bool, default=True
        Whether to treat zero as its own bin
    eps_zero : float, default=1e-5
        Threshold for zero bin (values <= eps_zero go in bin 0)
    _cell_indices_by_donor : dict, optional
        Precomputed cell indices by donor (internal optimization)
    _donors : list, optional
        Precomputed donor list (internal optimization)

    Returns
    -------
    Dg : ndarray, shape (n_donors, n_donors)
        Symmetric dissimilarity matrix of symmetric KL divergences
        Diagonal entries are 0 (same sample has zero divergence)

    Raises
    ------
    KeyError
        If gene is not found in adata.var_names
    ValueError
        If donor_id_col is not found in adata.obs

    Examples
    --------
    >>> import scanpy as sc
    >>> adata = sc.read_h5ad('data.h5ad')
    >>> Dg = compute_gene_dissimilarity_matrix(adata, 'CD3D')
    >>> Dg.shape
    (74, 74)
    """
    # Validate inputs
    if gene not in adata.var_names:
        raise KeyError(f"Gene '{gene}' not found in adata.var_names")
    if donor_id_col not in adata.obs.columns:
        raise ValueError(f"Column '{donor_id_col}' not found in adata.obs")

    # Get donor mapping (use precomputed if provided)
    if _cell_indices_by_donor is None or _donors is None:
        _donors, _, _cell_indices_by_donor = _precompute_donor_indices(adata, donor_id_col)

    n_donors = len(_donors)

    # Get gene expression data
    gene_idx = adata.var_names.get_loc(gene)
    gene_expr = adata.X[:, gene_idx]

    # Handle sparse matrices
    if hasattr(gene_expr, "toarray"):
        gene_expr = gene_expr.toarray().flatten()
    else:
        gene_expr = np.asarray(gene_expr).flatten()

    # Construct shared bin edges from all expression data for this gene
    bin_edges = construct_expression_bins(
        gene_expr,
        n_positive_bins=n_positive_bins,
        zero_bin=zero_bin,
        eps_zero=eps_zero
    )

    # Build per-donor histogram count matrix C (N_donors × N_bins)
    C = _build_donor_histogram_counts(
        gene_expr, _cell_indices_by_donor, _donors, bin_edges, eps_zero
    )

    # Apply pseudocount smoothing: P = (C + alpha) / row_sum(C + alpha)
    C_smooth = C + alpha
    P = C_smooth / C_smooth.sum(axis=1, keepdims=True)

    # Compute symmetric KL matrix using vectorized operations
    Dg = _compute_symmetric_kl_matrix(P)

    return Dg


# =============================================================================
# Layer 4: Matrix Utilities
# =============================================================================

def vectorize_upper_triangular(matrix: np.ndarray, k: int = 1) -> np.ndarray:
    """Extract upper triangular entries from a symmetric matrix.

    Parameters
    ----------
    matrix : ndarray
        Square symmetric matrix
    k : int, default=1
        Offset from diagonal. k=1 excludes the diagonal, k=0 includes it

    Returns
    -------
    ndarray
        1D array containing the upper triangular entries

    Examples
    --------
    >>> M = np.array([[1, 2, 3], [2, 4, 5], [3, 5, 6]])
    >>> vectorize_upper_triangular(M)
    array([2, 3, 5])
    """
    return matrix[np.triu_indices_from(matrix, k=k)]


def compute_gene_correlation(
    Dg: np.ndarray,
    S,
    remove_diagonal: bool = True
) -> Tuple[float, int]:
    """Compute correlation between gene dissimilarity and sample similarity matrices.

    Computes rho_g = corr(vec(Dg), vec(S)) where vec extracts the upper
    triangular entries (excluding diagonal by default).

    Parameters
    ----------
    Dg : ndarray, shape (n, n)
        Gene dissimilarity matrix
    S : ndarray or DataFrame, shape (n, n)
        Sample similarity matrix. If DataFrame, will be converted to numpy array
    remove_diagonal : bool, default=True
        Whether to exclude diagonal entries when vectorizing

    Returns
    -------
    correlation : float
        Pearson correlation coefficient. Returns np.nan if insufficient valid data
    n_valid_pairs : int
        Number of valid (non-NaN, non-Inf) pairs used in correlation

    Examples
    --------
    >>> Dg = np.random.rand(10, 10)
    >>> Dg = (Dg + Dg.T) / 2  # Make symmetric
    >>> np.fill_diagonal(Dg, 0)
    >>> S = 1 - Dg  # Similarity is inverse of dissimilarity
    >>> rho, n = compute_gene_correlation(Dg, S)
    """
    # Convert DataFrame to numpy array if needed
    if isinstance(S, pd.DataFrame):
        S = S.values

    # Ensure matrices are same shape
    if Dg.shape != S.shape:
        raise ValueError(f"Matrix shape mismatch: Dg is {Dg.shape}, S is {S.shape}")

    # Vectorize upper triangular entries
    k = 1 if remove_diagonal else 0
    vec_Dg = vectorize_upper_triangular(Dg, k=k)
    vec_S = vectorize_upper_triangular(S, k=k)

    # Mask out NaN or Inf values
    mask = np.isfinite(vec_Dg) & np.isfinite(vec_S)

    n_valid_pairs = mask.sum()

    if n_valid_pairs < 2:
        return np.nan, n_valid_pairs

    # Compute Pearson correlation
    try:
        correlation, _ = pearsonr(vec_Dg[mask], vec_S[mask])
    except Exception:
        correlation = np.nan

    return correlation, n_valid_pairs


# =============================================================================
# Layer 5: Main Entry Point
# =============================================================================

def rank_genes_by_correlation(
    adata,
    similarity_matrix,
    genes: Optional[list] = None,
    donor_id_col: str = 'donor_id',
    alpha: float = 0.5,
    n_positive_bins: int = 9,
    zero_bin: bool = True,
    eps_zero: float = 1e-5,
    include_coverage: bool = False,
    show_progress: bool = True
) -> pd.DataFrame:
    """Rank genes by correlation between their dissimilarity and sample similarity.

    For each gene g:
    1. Compute the gene-specific dissimilarity matrix Dg using symmetric KL divergence
    2. Compute correlation rho_g = corr(vec(Dg), vec(S))
    3. Store (gene, correlation, n_valid_pairs)
    4. Optionally compute coverage metrics

    Genes are returned sorted by correlation value (most negative first, as
    negative correlation indicates the gene's distributional variation aligns
    with sample similarity).

    Parameters
    ----------
    adata : AnnData
        Single-cell AnnData object
    similarity_matrix : ndarray or DataFrame, shape (n_donors, n_donors)
        Sample-sample similarity matrix S. If DataFrame, index should match donor IDs
    genes : list of str, optional
        Genes to analyze. If None, analyzes all genes in adata.var_names
    donor_id_col : str, default='donor_id'
        Column name in adata.obs containing sample IDs
    alpha : float, default=0.5
        Pseudocount per bin (Jeffreys prior)
    n_positive_bins : int, default=9
        Number of bins for positive expression
    zero_bin : bool, default=True
        Whether to treat zero as its own bin
    eps_zero : float, default=1e-5
        Threshold for zero bin (values <= eps_zero go in bin 0)
    include_coverage : bool, default=False
        Whether to include coverage metrics in results
    show_progress : bool, default=True
        Whether to display a progress bar

    Returns
    -------
    DataFrame
        DataFrame with columns:
        - 'gene': gene name
        - 'correlation': correlation coefficient rho_g
        - 'n_valid_pairs': number of valid pairs used in computation
        If include_coverage=True, also includes:
        - 'n_donors': Total number of donors
        - 'n_donors_expressed': Number of donors with expression > eps_zero
        - 'frac_donors_expressed': Fraction of donors with expression
        - 'median_frac_nonzero': Median of (nonzero cells / total cells) per donor
        - 'iqr_frac_nonzero': IQR of per-donor nonzero fractions
        - 'median_nonzero_cells': Median number of nonzero cells per donor
        Sorted by correlation (ascending)

    Examples
    --------
    >>> import scanpy as sc
    >>> import covaris
    >>> adata = sc.read_h5ad('data.h5ad')
    >>> S = pd.read_csv('results/celltype/ETP_measures_adjusted.csv', index_col=0)
    >>> results = rank_genes_by_correlation(adata, S, genes=['CD3D', 'CD8A'])
    >>> results.head()
       gene  correlation  n_valid_pairs
    0  CD8D   -0.523             2701
    1  CD3D   -0.412             2701
    >>> results_with_cov = rank_genes_by_correlation(
    ...     adata, S, genes=['CD3D', 'CD8A'], include_coverage=True
    ... )
    """
    if genes is None:
        genes = adata.var_names.tolist()

    # Precompute donor cell indices once (for all genes)
    donors, _, cell_indices_by_donor = _precompute_donor_indices(adata, donor_id_col)

    # Convert DataFrame to numpy array if needed
    if isinstance(similarity_matrix, pd.DataFrame):
        # Reorder to match donor order in adata
        similarity_matrix = similarity_matrix.loc[donors, donors].values

    results = []

    gene_iter = tqdm(genes, desc="Computing gene correlations") if show_progress else genes

    for gene in gene_iter:
        try:
            Dg = compute_gene_dissimilarity_matrix(
                adata,
                gene,
                donor_id_col=donor_id_col,
                alpha=alpha,
                n_positive_bins=n_positive_bins,
                zero_bin=zero_bin,
                eps_zero=eps_zero,
                _cell_indices_by_donor=cell_indices_by_donor,
                _donors=donors
            )
            correlation, n_valid = compute_gene_correlation(Dg, similarity_matrix)

            result = {
                'gene': gene,
                'correlation': correlation,
                'n_valid_pairs': n_valid
            }

            if include_coverage:
                coverage = compute_gene_coverage_metrics(
                    adata, gene, donor_id_col=donor_id_col, eps_zero=eps_zero,
                    _cell_indices_by_donor=cell_indices_by_donor,
                    _donors=donors
                )
                result.update(coverage)

            results.append(result)
        except KeyError:
            # Gene not found in var_names - skip
            continue

    # Create DataFrame and sort by correlation
    df = pd.DataFrame(results)
    df = df.sort_values('correlation').reset_index(drop=True)

    return df
