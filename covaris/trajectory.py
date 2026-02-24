"""Trajectory analysis using MorphoGAM via Docker.

This module provides a Python wrapper around the MorphoGAM Docker container
for fitting principal curves through 2D PCA embeddings.

The Docker approach uses the R MorphoGAM package's CurveFinder algorithm,
which normalizes trajectory scores to [0, 1] and handles non-linear
trajectories robustly.
"""

import os
import subprocess
import tempfile
import pandas as pd
import numpy as np
from typing import Optional


def _check_docker_available() -> bool:
    """Check if Docker is available and the MorphoGAM image exists.

    Returns:
        True if Docker and morphogam-trajectory image are available.
    """
    try:
        result = subprocess.run(
            ["docker", "images", "morphogam-trajectory"],
            capture_output=True,
            text=True
        )
        return "morphogam-trajectory" in result.stdout
    except FileNotFoundError:
        return False


def _run_morphogam_docker(
    points: np.ndarray,
    donor_ids: np.ndarray,
    image_name: str = "morphogam-trajectory:latest"
) -> np.ndarray:
    """Run MorphoGAM via Docker to fit principal curve.

    Parameters
    ----------
    points : np.ndarray, shape (n, 2)
        2D PCA coordinates
    donor_ids : np.ndarray, shape (n,)
        Donor IDs corresponding to each point
    image_name : str, default="morphogam-trajectory:latest"
        Docker image name for MorphoGAM

    Returns
    -------
    trajectory_scores : np.ndarray, shape (n,)
        Normalized trajectory scores in [0, 1]
    """
    # Create temporary files for Docker volume mounting
    with tempfile.TemporaryDirectory() as tmpdir:
        # Create input CSV
        input_df = pd.DataFrame({
            'donor_id': donor_ids,
            'PC1': points[:, 0],
            'PC2': points[:, 1]
        })
        input_path = os.path.join(tmpdir, 'input.csv')
        output_path = os.path.join(tmpdir, 'output.csv')

        input_df.to_csv(input_path, index=False)

        # Run Docker container
        # Mount tmpdir to /data in container
        cmd = [
            "docker", "run", "--rm",
            "-v", f"{tmpdir}:/data",
            image_name,
            "/data/input.csv",
            "/data/output.csv"
        ]

        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True
        )

        if result.returncode != 0:
            raise RuntimeError(
                f"MorphoGAM Docker failed:\n{result.stderr}"
            )

        # Read output
        if not os.path.exists(output_path):
            raise RuntimeError(
                f"MorphoGAM Docker did not produce output file"
            )

        output_df = pd.read_csv(output_path)

        # Ensure output matches input order
        merged = input_df[['donor_id']].merge(
            output_df,
            on='donor_id',
            how='left'
        )

        if merged['trajectory_score'].isna().any():
            raise RuntimeError(
                "Some donors missing from MorphoGAM output"
            )

        return merged['trajectory_score'].values


def fit_trajectory(
    points: np.ndarray,
    donor_ids: Optional[np.ndarray] = None,
    image_name: str = "morphogam-trajectory:latest",
    check_docker: bool = True
) -> np.ndarray:
    """Fit principal curve trajectory through 2D points using MorphoGAM.

    This is a convenience wrapper that runs MorphoGAM via Docker.
    Trajectory scores are normalized to [0, 1].

    Parameters
    ----------
    points : np.ndarray, shape (n_samples, 2)
        2D point coordinates (e.g., PC1, PC2)
    donor_ids : np.ndarray, optional, shape (n_samples,)
        Donor IDs for each point. If None, uses integer indices.
    image_name : str, default="morphogam-trajectory:latest"
        Docker image name for MorphoGAM
    check_docker : bool, default=True
        Whether to check Docker availability before running

    Returns
    -------
    trajectory_scores : np.ndarray, shape (n_samples,)
        Normalized trajectory scores in [0, 1]

    Raises
    ------
    RuntimeError
        If Docker or morphogam-trajectory image is not available
    """
    if check_docker and not _check_docker_available():
        raise RuntimeError(
            "Docker image 'morphogam-trajectory:latest' not found. "
            "Please build it using: docker build -f docker/Dockerfile.morphogam -t morphogam-trajectory:latest ."
        )

    if points.ndim != 2 or points.shape[1] != 2:
        raise ValueError(f"points must be shape (n, 2), got {points.shape}")

    n = len(points)
    if donor_ids is None:
        donor_ids = np.arange(n, dtype=object)

    return _run_morphogam_docker(points, donor_ids, image_name)


def fit_trajectory_from_pca(
    pca_df: pd.DataFrame,
    image_name: str = "morphogam-trajectory:latest"
) -> pd.Series:
    """Fit principal curve trajectory from PCA DataFrame.

    Convenience wrapper that extracts PC1, PC2 from a PCA DataFrame
    and returns trajectory scores indexed by donor ID.

    Parameters
    ----------
    pca_df : pd.DataFrame
        DataFrame with PC1, PC2 columns and donor IDs as index.
        Typically from `covaris.pca_from_similarity()`.
    image_name : str, default="morphogam-trajectory:latest"
        Docker image name for MorphoGAM

    Returns
    -------
    trajectory_scores : pd.Series
        Series indexed by donor ID with trajectory scores in [0, 1]

    Example
    -------
    >>> adjusted_sim = pd.read_csv('results/celltype/ETP_measures_adjusted.csv', index_col=0)
    >>> pca_df, _ = covaris.pca_from_similarity(adjusted_sim, n_components=2)
    >>> trajectory = fit_trajectory_from_pca(pca_df)
    """
    points = pca_df[['PC1', 'PC2']].values
    donor_ids = pca_df.index.values

    scores = fit_trajectory(points, donor_ids, image_name)

    return pd.Series(scores, index=donor_ids, name='trajectory_score')


def visualize_trajectory(
    pca_df: pd.DataFrame,
    trajectory_scores: pd.Series,
    ax=None,
    figsize=(10, 8),
    title="Trajectory Analysis",
    cmap="viridis",
    show_donor_labels: bool = False,
    n_labels: int = 10
):
    """Visualize trajectory analysis on PCA embedding.

    Parameters
    ----------
    pca_df : pd.DataFrame
        DataFrame with PC1, PC2 columns
    trajectory_scores : pd.Series
        Trajectory scores indexed by donor ID
    ax : matplotlib Axes, optional
        Existing axes to plot on
    figsize : tuple, default=(10, 8)
        Figure size if creating new figure
    title : str, default="Trajectory Analysis"
        Plot title
    cmap : str, default="viridis"
        Colormap for trajectory scores
    show_donor_labels : bool, default=False
        Whether to annotate some donor IDs
    n_labels : int, default=10
        Number of donors to label (if show_donor_labels=True)

    Returns
    -------
    ax : matplotlib Axes
    """
    import matplotlib.pyplot as plt

    if ax is None:
        plt.subplots(figsize=figsize)
        ax = plt.gca()

    # Get points and scores aligned
    common = pca_df.index.intersection(trajectory_scores.index)
    points = pca_df.loc[common, ['PC1', 'PC2']].values
    scores = trajectory_scores.loc[common].values

    # Scatter colored by trajectory score
    scatter = ax.scatter(
        points[:, 0], points[:, 1],
        c=scores, cmap=cmap,
        s=100, alpha=0.8,
        edgecolors='black', linewidth=0.5
    )

    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax)
    cbar.set_label('Trajectory Score')

    # Optional donor labels
    if show_donor_labels and n_labels > 0:
        # Show labels for donors at extremes of trajectory
        sorted_idx = np.argsort(scores)
        n_show = min(n_labels, len(sorted_idx))
        for idx in np.concatenate([sorted_idx[:n_show//2], sorted_idx[-n_show//2:]]):
            donor = common[idx]
            ax.annotate(
                donor,
                (points[idx, 0], points[idx, 1]),
                fontsize=8,
                alpha=0.7
            )

    ax.set_xlabel('PC1')
    ax.set_ylabel('PC2')
    ax.set_title(title)
    ax.grid(True, alpha=0.3)

    return ax

