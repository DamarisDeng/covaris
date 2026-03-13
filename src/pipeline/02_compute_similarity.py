#!/usr/bin/env python3
"""
Stage 2: Compute Similarity

Compute pairwise shape conformity measures between all donors.
Supports resumability: already-computed pairs are loaded from disk and skipped.

Inputs:  data/{project}/{celltype}_subset.h5ad
Outputs: results/{project}/{celltype}/{celltype}_measures.csv
Config:  analysis.cell_type
"""
import argparse
import yaml
from pathlib import Path
from itertools import combinations

import pandas as pd
import scanpy as sc
from tqdm import tqdm

from covaris.calculate_metrics import shape_conformity_measure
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
    subset_path = processed_dir / f"{cell_type}_subset.h5ad"
    out_path = results_dir / f"{cell_type}_measures.csv"

    print(f"[Stage 2] Loading subset: {subset_path}")
    adata = sc.read_h5ad(subset_path)
    print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    donor_ids = sorted(adata.obs['donor_id'].unique())
    all_pairs = list(combinations(donor_ids, 2))
    print(f"  Donors: {len(donor_ids)}, Total pairs: {len(all_pairs)}")

    # Resumability: reload previously computed pairs
    existing_rows = []
    processed_pairs = set()
    if out_path.exists():
        existing_df = pd.read_csv(out_path)
        processed_pairs = set(zip(existing_df['donor1'], existing_df['donor2']))
        existing_rows = existing_df.to_dict('records')
        print(f"  Resuming: {len(processed_pairs)} pairs already computed")

    pairs_to_compute = [p for p in all_pairs if p not in processed_pairs]
    print(f"  Computing {len(pairs_to_compute)} remaining pairs...")

    new_rows = []
    for donor1, donor2 in tqdm(pairs_to_compute, desc="Shape conformity"):
        adata1 = adata[adata.obs['donor_id'] == donor1]
        adata2 = adata[adata.obs['donor_id'] == donor2]
        s = shape_conformity_measure(adata1, adata2, r=30, n_oversamples=15, n_iter=5, rs=0)
        new_rows.append({'donor1': donor1, 'donor2': donor2, 's': s})

    all_rows = existing_rows + new_rows
    pd.DataFrame(all_rows).to_csv(out_path, index=False)
    print(f"[Stage 2] Done. Saved {len(all_rows)} pairs to: {out_path}")


if __name__ == '__main__':
    main()
