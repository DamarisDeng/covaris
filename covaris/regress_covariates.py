"""
Covariate Adjustment via Similarity Regression

This module implements covariate adjustment directly at the similarity matrix level
to remove the influence of known nuisance covariates on sample-sample similarity.

Method:
    For each pair of samples (i,j), construct a covariate difference vector Z_ij.
    Continuous covariates: absolute difference |x_i - x_j|
    Categorical covariates: mismatch indicator 1{x_i != x_j}

    Fit: S_ij = alpha + beta' * Z_ij + epsilon_ij
    Residual: S_res_ij = S_ij - (alpha_hat + beta_hat' * Z_ij)
"""

import numpy as np
import pandas as pd
from itertools import combinations
from typing import List, Tuple, Dict, Optional, Union
from sklearn.linear_model import LinearRegression
from sklearn.decomposition import PCA
import warnings


def infer_covariate_types(
    metadata: pd.DataFrame,
    sample_col: str,
    exclude_cols: List[str] = None,
    verbose: bool = True
) -> Dict[str, List[str]]:
    """
    Automatically infer continuous vs categorical covariates from data types.

    Parameters
    ----------
    metadata : pd.DataFrame
        Metadata DataFrame with samples as rows
    sample_col : str
        Name of the column containing sample IDs
    exclude_cols : list of str, optional
        Columns to exclude from covariate detection
    verbose : bool, default True
        Whether to print the detected covariate types

    Returns
    -------
    dict
        Dictionary with keys 'continuous' and 'categorical', each containing
        a list of column names
    """
    if exclude_cols is None:
        exclude_cols = []

    # Get all columns except sample_col and excluded columns
    candidate_cols = [col for col in metadata.columns
                      if col not in [sample_col] + exclude_cols]

    continuous = []
    categorical = []

    for col in candidate_cols:
        dtype = metadata[col].dtype
        # Numeric types (int, float) are continuous
        if pd.api.types.is_numeric_dtype(dtype):
            continuous.append(col)
        # Object/string types are categorical
        else:
            categorical.append(col)

    if verbose:
        print(f"Covariate adjustment settings:")
        print(f"  Sample ID column: {sample_col}")
        print(f"  Continuous ({len(continuous)}): {continuous if continuous else 'None'}")
        print(f"  Categorical ({len(categorical)}): {categorical if categorical else 'None'}")

    return {'continuous': continuous, 'categorical': categorical}


def aggregate_metadata(
    metadata: Union[str, pd.DataFrame],
    sample_col: str = "Donor",
    continuous_cols: List[str] = None,
    categorical_cols: List[str] = None
) -> pd.DataFrame:
    """
    Aggregate duplicate sample rows to a single row per sample.

    The metadata file may have multiple rows per sample. This function
    aggregates to get one row per unique sample.

    Parameters
    ----------
    metadata : str or pd.DataFrame
        Path to metadata CSV file or DataFrame
    sample_col : str, default "Donor"
        Name of the column containing sample IDs
    continuous_cols : list of str, optional
        Names of continuous covariate columns. If None, will auto-detect.
    categorical_cols : list of str, optional
        Names of categorical covariate columns. If None, will auto-detect.

    Returns
    -------
    pd.DataFrame
        Aggregated metadata with one row per sample
    """
    if isinstance(metadata, str):
        df = pd.read_csv(metadata)
    else:
        df = metadata.copy()

    # Auto-detect column types if not specified
    if continuous_cols is None or categorical_cols is None:
        inferred = infer_covariate_types(df, sample_col, verbose=False)
        if continuous_cols is None:
            continuous_cols = inferred['continuous']
        if categorical_cols is None:
            categorical_cols = inferred['categorical']

    # Build aggregation dictionary
    agg_dict = {}
    for col in continuous_cols:
        if col in df.columns:
            agg_dict[col] = 'mean'
    for col in categorical_cols:
        if col in df.columns:
            agg_dict[col] = 'first'

    # Handle any remaining columns (aggregate with mean if numeric, first otherwise)
    for col in df.columns:
        if col not in [sample_col] + list(agg_dict.keys()):
            if pd.api.types.is_numeric_dtype(df[col]):
                agg_dict[col] = 'mean'
            else:
                agg_dict[col] = 'first'

    # Aggregate by sample
    aggregated = df.groupby(sample_col, as_index=False).agg(agg_dict)

    # Round continuous columns to reasonable precision
    for col in continuous_cols:
        if col in aggregated.columns:
            aggregated[col] = aggregated[col].round(2)

    return aggregated


def build_covariate_differences(
    metadata: pd.DataFrame,
    samples: List[str],
    sample_col: str = "Donor",
    continuous_covariates: List[str] = None,
    categorical_covariates: List[str] = None
) -> pd.DataFrame:
    """
    Build pairwise covariate difference matrix Z_ij.

    For each unordered pair (i,j) where i < j:
    - Continuous covariates: Z_ij[k] = |x_i[k] - x_j[k]|
    - Categorical covariates: Z_ij[k] = 1{x_i[k] != x_j[k]}

    Parameters
    ----------
    metadata : pd.DataFrame
        Metadata with one row per sample
    samples : list of str
        List of sample IDs in the same order as the similarity matrix
    sample_col : str, default "Donor"
        Name of the column containing sample IDs
    continuous_covariates : list of str, optional
        List of continuous covariate names. If None, uses empty list.
    categorical_covariates : list of str, optional
        List of categorical covariate names. If None, uses empty list.

    Returns
    -------
    pd.DataFrame
        Covariate difference matrix with columns:
        - donor1, donor2: pair of sample IDs
        - covariate columns: computed differences
    """
    if continuous_covariates is None:
        continuous_covariates = []
    if categorical_covariates is None:
        categorical_covariates = []

    # Create a lookup dictionary for sample metadata
    metadata_dict = metadata.set_index(sample_col).to_dict('index')

    # Build list of pairs and their covariate differences
    pairs_data = []

    for i, sample1 in enumerate(samples):
        for j, sample2 in enumerate(samples):
            if i >= j:
                continue

            row = {'donor1': sample1, 'donor2': sample2}

            # Get metadata for both samples
            meta1 = metadata_dict.get(sample1, {})
            meta2 = metadata_dict.get(sample2, {})

            # Continuous covariates: absolute difference
            for cov in continuous_covariates:
                val1 = meta1.get(cov, np.nan)
                val2 = meta2.get(cov, np.nan)
                row[cov] = abs(val1 - val2) if not (np.isnan(val1) or np.isnan(val2)) else np.nan

            # Categorical covariates: mismatch indicator
            for cov in categorical_covariates:
                val1 = meta1.get(cov, None)
                val2 = meta2.get(cov, None)
                row[cov] = 1 if val1 != val2 else 0

            pairs_data.append(row)

    return pd.DataFrame(pairs_data)


def regress_similarity(
    similarity_matrix: pd.DataFrame,
    covariate_differences: pd.DataFrame,
    covariate_cols: List[str] = None
) -> Tuple[pd.DataFrame, LinearRegression, np.ndarray]:
    """
    Fit linear regression: S_ij = alpha + beta' * Z_ij.

    Parameters
    ----------
    similarity_matrix : pd.DataFrame
        N x N symmetric similarity matrix with sample IDs as index/columns
    covariate_differences : pd.DataFrame
        Covariate differences for each pair (columns: donor1, donor2, covariates)
    covariate_cols : list of str, optional
        List of covariate column names to use in regression.
        If None, uses all columns except donor1, donor2.

    Returns
    -------
    residual_matrix : pd.DataFrame
        Residual similarity matrix after removing covariate effects
    model : sklearn.linear_model.LinearRegression
        Fitted regression model
    fitted_values : np.ndarray
        Fitted similarity values from the regression
    """
    if covariate_cols is None:
        covariate_cols = [col for col in covariate_differences.columns
                         if col not in ['donor1', 'donor2']]

    if len(covariate_cols) == 0:
        warnings.warn("No covariates specified. Returning original similarity matrix.")
        return similarity_matrix.copy(), None, np.ones(len(covariate_differences))

    # Prepare regression data
    Z = covariate_differences[covariate_cols].values

    # Get similarity values for each pair
    S = []
    for _, row in covariate_differences.iterrows():
        donor1, donor2 = row['donor1'], row['donor2']
        s_val = similarity_matrix.loc[donor1, donor2]
        S.append(s_val)
    S = np.array(S)

    # Handle missing values in covariates
    mask = ~np.isnan(Z).any(axis=1)
    Z_clean = Z[mask]
    S_clean = S[mask]

    if len(Z_clean) == 0:
        warnings.warn("No valid data after removing NaN values. Returning original similarity matrix.")
        return similarity_matrix.copy(), None, np.ones(len(covariate_differences))

    # Fit linear regression
    model = LinearRegression()
    model.fit(Z_clean, S_clean)

    # Get fitted values for all pairs (use 0 for missing covariates)
    Z_filled = np.nan_to_num(Z, nan=0.0)
    fitted_values = model.predict(Z_filled)

    # Compute residuals
    residuals = S - fitted_values

    # Build residual similarity matrix
    donors = similarity_matrix.index.tolist()
    residual_matrix = pd.DataFrame(
        np.eye(len(donors)),
        index=donors,
        columns=donors
    )

    idx = 0
    for i, donor1 in enumerate(donors):
        for j, donor2 in enumerate(donors):
            if i >= j:
                continue
            residual_matrix.loc[donor1, donor2] = residuals[idx]
            residual_matrix.loc[donor2, donor1] = residuals[idx]
            idx += 1

    # Ensure symmetry
    residual_matrix = (residual_matrix + residual_matrix.T) / 2

    return residual_matrix, model, fitted_values


def adjust_similarity(
    similarity_matrix: Union[pd.DataFrame, np.ndarray, str],
    metadata: Union[pd.DataFrame, str],
    covariate_cols: Union[Dict[str, List[str]], List[str]] = None,
    sample_col: str = "Donor",
    verbose: bool = True
) -> Tuple[pd.DataFrame, Dict]:
    """
    Compute covariate-adjusted similarity matrix.

    Main function that performs the full covariate adjustment pipeline:
    1. Load and aggregate metadata if needed
    2. Build covariate difference matrix
    3. Fit regression model
    4. Compute residual similarity matrix

    Parameters
    ----------
    similarity_matrix : pd.DataFrame, np.ndarray, or str
        Similarity matrix or path to CSV file
    metadata : pd.DataFrame or str
        Metadata DataFrame or path to CSV file
    covariate_cols : dict, list, or None, default None
        Covariates to use for adjustment:
        - dict: {'continuous': [...], 'categorical': [...]}
        - list: treat all as continuous covariates
        - None: auto-detect from metadata dtypes
    sample_col : str, default "Donor"
        Name of the column containing sample IDs
    verbose : bool, default True
        Whether to print covariate settings

    Returns
    -------
    adjusted_similarity : pd.DataFrame
        Covariate-adjusted similarity matrix
    summary : dict
        Summary dictionary containing:
        - model: fitted LinearRegression model (or None if no covariates)
        - coefficients: dict of covariate -> coefficient
        - intercept: intercept value
        - r_squared: R^2 of the regression
        - n_pairs: number of sample pairs used
        - covariates: dict with 'continuous' and 'categorical' lists

    Examples
    --------
    >>> # Auto-detect covariate types (recommended)
    >>> adjusted_sim, summary = adjust_similarity(
    ...     similarity_matrix,
    ...     'metadata.csv',
    ...     sample_col='sample_id'
    ... )
    Covariate adjustment settings:
      Sample ID column: sample_id
      Continuous (3): ['age', 'weight', 'height']
      Categorical (2): ['sex', 'batch']

    >>> # Explicitly specify covariates
    >>> adjusted_sim, summary = adjust_similarity(
    ...     similarity_matrix,
    ...     'metadata.csv',
    ...     covariate_cols={'continuous': ['age', 'weight'],
    ...                    'categorical': ['sex', 'batch']},
    ...     sample_col='sample_id'
    ... )
    """
    # Load similarity matrix
    if isinstance(similarity_matrix, str):
        sim_df = pd.read_csv(similarity_matrix, index_col=0)
    elif isinstance(similarity_matrix, np.ndarray):
        sim_df = pd.DataFrame(similarity_matrix)
    else:
        sim_df = similarity_matrix.copy()

    # Load and aggregate metadata
    if isinstance(metadata, str):
        metadata_df = aggregate_metadata(metadata, sample_col=sample_col)
    else:
        metadata_df = metadata.copy()

    # Determine covariates to use
    if covariate_cols is None:
        # Auto-detect from metadata
        inferred = infer_covariate_types(metadata_df, sample_col, verbose=verbose)
        continuous_covs = inferred['continuous']
        categorical_covs = inferred['categorical']
    elif isinstance(covariate_cols, dict):
        # User specified dict with continuous/categorical
        continuous_covs = covariate_cols.get('continuous', [])
        categorical_covs = covariate_cols.get('categorical', [])
        if verbose:
            print(f"Covariate adjustment settings:")
            print(f"  Sample ID column: {sample_col}")
            print(f"  Continuous ({len(continuous_covs)}): {continuous_covs if continuous_covs else 'None'}")
            print(f"  Categorical ({len(categorical_covs)}): {categorical_covs if categorical_covs else 'None'}")
    elif isinstance(covariate_cols, list):
        # User specified list, treat all as continuous
        continuous_covs = covariate_cols
        categorical_covs = []
        if verbose:
            print(f"Covariate adjustment settings:")
            print(f"  Sample ID column: {sample_col}")
            print(f"  Continuous ({len(continuous_covs)}): {continuous_covs}")
            print(f"  Categorical (0): None")
    else:
        raise TypeError(f"covariate_cols must be dict, list, or None, got {type(covariate_cols)}")

    # Get sample list from similarity matrix
    samples = sim_df.index.tolist()

    # Build covariate differences
    cov_diff = build_covariate_differences(
        metadata_df,
        samples,
        sample_col=sample_col,
        continuous_covariates=continuous_covs,
        categorical_covariates=categorical_covs
    )

    # Get covariate column names
    covariate_cols_list = continuous_covs + categorical_covs

    # Fit regression and compute residuals
    adjusted_sim, model, fitted = regress_similarity(
        sim_df,
        cov_diff,
        covariate_cols=covariate_cols_list if covariate_cols_list else None
    )

    # Build summary
    if model is not None and len(covariate_cols_list) > 0:
        summary = {
            'model': model,
            'coefficients': dict(zip(covariate_cols_list, model.coef_)),
            'intercept': model.intercept_,
            'r_squared': model.score(
                cov_diff[covariate_cols_list].fillna(0).values,
                np.array([sim_df.loc[r.donor1, r.donor2]
                          for _, r in cov_diff.iterrows()])
            ),
            'n_pairs': len(cov_diff),
            'covariates': {
                'continuous': continuous_covs,
                'categorical': categorical_covs
            }
        }
    else:
        summary = {
            'model': None,
            'coefficients': {},
            'intercept': 0,
            'r_squared': 0,
            'n_pairs': len(cov_diff),
            'covariates': {
                'continuous': continuous_covs,
                'categorical': categorical_covs
            }
        }

    return adjusted_sim, summary


def pca_from_similarity(
    similarity_matrix: pd.DataFrame,
    n_components: int = 2
) -> pd.DataFrame:
    """
    Compute PCA embedding from similarity matrix.

    Parameters
    ----------
    similarity_matrix : pd.DataFrame
        Similarity matrix with sample IDs as index/columns
    n_components : int, default 2
        Number of principal components to compute

    Returns
    -------
    pd.DataFrame
        DataFrame with sample IDs as index and PC columns
    """
    pca = PCA(n_components=n_components)
    embedding = pca.fit_transform(similarity_matrix.values)

    result = pd.DataFrame(
        embedding,
        index=similarity_matrix.index,
        columns=[f'PC{i+1}' for i in range(n_components)]
    )

    return result, pca


def compare_embeddings(
    original_similarity: pd.DataFrame,
    adjusted_similarity: pd.DataFrame,
    n_components: int = 2
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict]:
    """
    Compare PCA embeddings from original and adjusted similarity matrices.

    Parameters
    ----------
    original_similarity : pd.DataFrame
        Original similarity matrix
    adjusted_similarity : pd.DataFrame
        Covariate-adjusted similarity matrix
    n_components : int, default 2
        Number of principal components

    Returns
    -------
    original_embedding : pd.DataFrame
        PCA embedding from original similarity
    adjusted_embedding : pd.DataFrame
        PCA embedding from adjusted similarity
    comparison : dict
        Comparison statistics including variance explained by each PC
    """
    orig_emb, orig_pca = pca_from_similarity(original_similarity, n_components)
    adj_emb, adj_pca = pca_from_similarity(adjusted_similarity, n_components)

    comparison = {
        'original_variance_explained': orig_pca.explained_variance_ratio_.tolist(),
        'adjusted_variance_explained': adj_pca.explained_variance_ratio_.tolist(),
        'original_variance': orig_pca.explained_variance_.tolist(),
        'adjusted_variance': adj_pca.explained_variance_.tolist()
    }

    return orig_emb, adj_emb, comparison
