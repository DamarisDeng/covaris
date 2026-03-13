#!/usr/bin/env python3
"""
Stage 7: Fit Trajectory

Fit trajectory using MorphoGAM via Docker.
Requires Docker with the morphogam-trajectory:latest image available.

Inputs:  data/{project}/{celltype}_donor.h5ad
Outputs: results/{project}/{celltype}/{celltype}_trajectory.csv
Config:  analysis.cell_type
"""
import argparse
import yaml
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

from covaris.trajectory import fit_trajectory_from_pca, _check_docker_available
from covaris.config import get_cell_type
from src.pipeline._paths import get_results_dir, get_processed_dir

DOCKER_IMAGE = 'morphogam-trajectory:latest'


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

    donor_path = processed_dir / f"{cell_type}_donor.h5ad"
    out_path = results_dir / f"{cell_type}_trajectory.csv"

    if not _check_docker_available():
        print(
            f"[Stage 7] ERROR: Docker image '{DOCKER_IMAGE}' not found.\n"
            f"  Build it with:\n"
            f"    docker build -f docker/Dockerfile.morphogam -t {DOCKER_IMAGE} ."
        )
        raise SystemExit(1)

    print(f"[Stage 7] Loading donor AnnData: {donor_path}")
    donor_adata = sc.read_h5ad(donor_path)
    print(f"  Donors: {donor_adata.n_obs}")

    pca_coords = donor_adata.obsm['X_covaris_pca'][:, :2]
    donor_ids = np.asarray(donor_adata.obs_names)

    pca_df = pd.DataFrame(pca_coords, index=donor_ids, columns=['PC1', 'PC2'])
    pca_df.index.name = 'donor_id'

    print(f"  Fitting trajectory with MorphoGAM ({DOCKER_IMAGE})...")
    trajectory = fit_trajectory_from_pca(pca_df, image_name=DOCKER_IMAGE)

    trajectory.to_frame().to_csv(out_path)
    print(f"[Stage 7] Done. Saved trajectory to: {out_path}")


if __name__ == '__main__':
    main()
