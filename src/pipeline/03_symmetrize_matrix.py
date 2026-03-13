#!/usr/bin/env python3
"""
Stage 3: Symmetrize Matrix

Convert pairwise measures to a symmetric donor-by-donor matrix.

Inputs:  results/{project}/{celltype}/{celltype}_measures.csv
Outputs: results/{project}/{celltype}/{celltype}_matrix.csv
Config:  analysis.cell_type
"""
import argparse
import yaml
from pathlib import Path

import pandas as pd

from covaris.organize_data import measure2matrix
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
    in_path = results_dir / f"{cell_type}_measures.csv"
    out_path = results_dir / f"{cell_type}_matrix.csv"

    print(f"[Stage 3] Loading measures: {in_path}")
    measures = pd.read_csv(in_path)
    print(f"  {len(measures)} pairwise measures")

    print("  Symmetrizing...")
    matrix = measure2matrix(measures, key='donor')
    print(f"  Matrix shape: {matrix.shape}")

    matrix.to_csv(out_path)
    print(f"[Stage 3] Done. Saved matrix to: {out_path}")


if __name__ == '__main__':
    main()
