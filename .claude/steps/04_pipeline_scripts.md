# Step 4: Pipeline Scripts (src/pipeline/)

## Goal
Write 9 pipeline scripts (00-08) that orchestrate the existing `covaris` package functions. **No new scientific logic** — scripts only handle config loading, path derivation, I/O, and calling existing functions.

## Shared Script Template
Every script follows this pattern:
```python
#!/usr/bin/env python3
"""
Stage N: <Description>

Inputs:  <input files>
Outputs: <output files>
Config:  <config keys used>
"""
import argparse
import yaml
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, help='Path to pipeline.yaml')
    args = parser.parse_args()

    with open(args.config) as f:
        config = yaml.safe_load(f)

    project = config['project_name']
    processed_dir = Path('data') / project
    results_dir = Path('results') / project
    processed_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    # ... call covaris functions, write outputs ...

if __name__ == '__main__':
    main()
```

## Script Details

### 00_explore_data.py
**Purpose**: Helper to inspect h5ad structure before configuring the pipeline.
- **Input**: `config['input']['h5ad_path']`
- **Output**: Terminal output only (no files)
- **Logic**: Load h5ad with scanpy, print cell types, counts per type, metadata columns, donor IDs, gene count
- **Priority**: Write this first — users need it to fill in config

### 01_load_and_subset.py
**Purpose**: Load h5ad and subset to the configured cell type.
- **Input**: `config['input']['h5ad_path']`
- **Output**: `data/{project}/{celltype}_subset.h5ad`
- **Config keys**: `analysis.cell_type`, `analysis.celltype_col`, `analysis.donor_id_col`
- **Logic**: `scanpy.read_h5ad()`, filter `.obs[celltype_col] == cell_type`, write subset

### 02_compute_similarity.py
**Purpose**: Compute pairwise shape conformity measures between all donors.
- **Input**: `data/{project}/{celltype}_subset.h5ad`
- **Output**: `results/{project}/{celltype}_measures.csv`
- **Covaris function**: `covaris.calculate_metrics.shape_conformity_measure` (or equivalent)
- **Notes**: This is the most compute-intensive step. Should support resumability if possible (check existing function signatures).

### 03_symmetrize_matrix.py
**Purpose**: Convert pairwise measures to a symmetric donor-by-donor matrix.
- **Input**: `results/{project}/{celltype}_measures.csv`
- **Output**: `results/{project}/{celltype}_matrix.csv`
- **Covaris function**: `covaris.calculate_metrics.measure2matrix` (or equivalent)

### 04_adjust_covariates.py
**Purpose**: Adjust similarity matrix for covariates (age, sex, batch, etc.).
- **Input**: `results/{project}/{celltype}_matrix.csv`, `config['input']['metadata_path']`
- **Output**: `results/{project}/{celltype}_adjusted.csv`
- **Covaris function**: `covaris.regress_covariates.adjust_similarity` (or equivalent)
- **Config keys**: `covariate_adjustment.covariates`, `covariate_adjustment.categorical_covariates`
- **Notes**: **Skip entirely** if `covariate_adjustment` section is absent from config. In that case, copy matrix.csv → adjusted.csv (or symlink) so downstream steps have a consistent input.

### 05_create_donor_adata.py
**Purpose**: Create donor-level AnnData from cell-level subset + similarity matrix.
- **Input**: `data/{project}/{celltype}_subset.h5ad`, `results/{project}/{celltype}_adjusted.csv`
- **Output**: `data/{project}/{celltype}_donor.h5ad`
- **Covaris function**: `covaris.organize_data.initialize_donor_adata` (or equivalent)

### 06_rank_genes.py
**Purpose**: Rank genes by correlation with shape conformity using KL divergence.
- **Input**: `data/{project}/{celltype}_subset.h5ad`, `results/{project}/{celltype}_adjusted.csv`
- **Output**: `results/{project}/{celltype}_gene_correlations.csv`, `results/{project}/gene_dict_{celltype}.json`
- **Covaris function**: `covaris.feature_detection.rank_genes_by_correlation` (or equivalent)

### 07_fit_trajectory.py
**Purpose**: Fit trajectory using MorphoGAM via Docker.
- **Input**: `data/{project}/{celltype}_donor.h5ad`
- **Output**: `results/{project}/{celltype}_trajectory.csv`
- **Covaris function**: `covaris.trajectory.fit_trajectory` (or equivalent)
- **Notes**: Requires Docker. Script should check if Docker is available and print a helpful message if not. Hardcode `docker_image: morphogam-trajectory:latest`.

### 08_visualize_genes.py
**Purpose**: Plot top genes on the fitted trajectory.
- **Input**: `data/{project}/{celltype}_donor.h5ad`, gene correlations, trajectory
- **Output**: `results/{project}/{celltype}_top_genes_trajectory.png`
- **Config keys**: `visualization.genes_to_plot`, `visualization.n_genes_to_plot`
- **Logic**: If `genes_to_plot` is non-empty, use those genes. Otherwise, use top N from gene correlations.

## Implementation Notes
- Before writing each script, **read the corresponding covaris module** to find exact function names and signatures
- Read the **notebook** (`notebooks/full_pipeline_analysis.ipynb`) to see how functions are called in practice
- Match the notebook's calling conventions exactly — no changes to scientific behavior
- Each script should print a clear status message on start and completion
