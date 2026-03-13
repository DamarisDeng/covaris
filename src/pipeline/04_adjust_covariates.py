#!/usr/bin/env python3
"""
Stage 4: Adjust Covariates

Adjust similarity matrix for covariates (age, sex, batch, etc.).
If the 'covariate_adjustment' section is absent from config, the matrix is
copied to adjusted.csv unchanged so downstream steps have a consistent input.

Inputs:  results/{project}/{celltype}/{celltype}_matrix.csv
         config['input']['metadata_path']
Outputs: results/{project}/{celltype}/{celltype}_adjusted.csv
Config:  covariate_adjustment.covariates, covariate_adjustment.categorical_covariates
"""
import argparse
import shutil
import yaml
from pathlib import Path

import pandas as pd

from covaris.regress_covariates import adjust_similarity
from covaris.config import get_cell_type
from src.pipeline._paths import get_results_dir, get_processed_dir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, help='Path to pipeline.yaml')
    args = parser.parse_args()

    with open(args.config) as f:
        config = yaml.safe_load(f)

    project = config['project_name']
    cell_type = get_cell_type(config)
    processed_dir = get_processed_dir(project)
    results_dir = get_results_dir(project, cell_type)
    processed_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    matrix_path = results_dir / f"{cell_type}_matrix.csv"
    out_path = results_dir / f"{cell_type}_adjusted.csv"

    if 'covariate_adjustment' not in config:
        print("[Stage 4] No 'covariate_adjustment' section in config. Skipping adjustment.")
        shutil.copy(matrix_path, out_path)
        print(f"[Stage 4] Done. Copied {matrix_path} -> {out_path}")
        return

    cov_config = config['covariate_adjustment']
    metadata_path = config['input']['metadata_path']
    sample_col = cov_config.get('sample_col', 'Donor')
    continuous_covs = cov_config.get('covariates', [])
    categorical_covs = cov_config.get('categorical_covariates', [])

    print(f"[Stage 4] Loading matrix: {matrix_path}")
    matrix = pd.read_csv(matrix_path, index_col=0)
    print(f"  Matrix shape: {matrix.shape}")
    print(f"  Loading metadata: {metadata_path}")
    print(f"  Sample column: {sample_col!r}")
    print(f"  Continuous covariates: {continuous_covs}")
    print(f"  Categorical covariates: {categorical_covs}")

    covariate_cols = {
        'continuous': continuous_covs,
        'categorical': categorical_covs,
    }

    adjusted, summary = adjust_similarity(
        matrix,
        metadata_path,
        covariate_cols=covariate_cols,
        sample_col=sample_col,
    )

    print(f"  R² of covariate regression: {summary['r_squared']:.4f}")
    if summary['coefficients']:
        print(f"  Coefficients: {summary['coefficients']}")

    adjusted.to_csv(out_path)
    print(f"[Stage 4] Done. Saved adjusted matrix to: {out_path}")


if __name__ == '__main__':
    main()
