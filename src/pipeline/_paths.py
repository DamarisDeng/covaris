"""
Shared path resolution utilities for the pipeline.
Centralizes output directory structure to avoid duplication.
"""
from pathlib import Path


def get_results_dir(project: str, cell_type: str) -> Path:
    """
    Get the results directory for a given project and cell type.

    Returns: results/{project}/{cell_type}/
    """
    return Path('results') / project / cell_type


def get_processed_dir(project: str) -> Path:
    """
    Get the processed data directory for a given project.

    Returns: data/{project}/
    """
    return Path('data') / project
