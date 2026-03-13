# Covaris

**Shape conformity analysis for single-cell RNA-seq data.**
Covaris measures how similarly different donors' cells occupy gene expression space, ranks genes that drive donor divergence, and fits a trajectory across the donor population.

## Requirements

- Python 3.9+, [uv](https://docs.astral.sh/uv/)
- Docker (required only for trajectory fitting in Stage 7)
- 16 GB+ RAM (for full datasets)

## Quick Start

```bash
# 1. First-time setup (downloads pre-built Docker image, installs dependencies)
#    Or use 'make docker-build' to build from source instead
make setup

# 2. Copy and fill in the config template
cp config/pipeline.yaml.template config/pipeline.yaml

# 3. Place your raw h5ad file in raw_data/
#    Edit config: set preprocess.raw_h5ad_path

# 4. Preprocess the data (QC filtering, normalization, HVG selection)
make preprocess

# 5. Inspect the preprocessed data to find column names
make explore

# 6. Edit config/pipeline.yaml: set analysis section

# 7. Run the full pipeline
make all
```

**Already have preprocessed h5ad?** Skip step 4 and set `input.h5ad_path` directly. See [docs/ADDING_DATASETS.md](docs/ADDING_DATASETS.md) for details.

Results land in `results/<project_name>/`.

## File Structure

### Input Files

```
raw_data/                         # Your original files go here
├── your_study.h5ad               # Raw single-cell data (for preprocessing)
├── metadata.csv                  # Optional: covariate metadata
└── your_study_preprocessed.h5ad  # Optional: already QC-filtered (direct use)
```

**Key point:** The `raw_data/` directory is for your original input files. The pipeline automatically creates processed outputs in `data/<project>/` and `results/<project>/`.

H5AD must contain:
- `.X` — gene expression matrix
- `.obs` — cell metadata with cell type and donor ID columns

### Output Files

```
data/{project}/
├── {celltype}_subset.h5ad      # Cell-type filtered data
└── {celltype}_donor.h5ad       # Donor-level aggregated data

results/{project}/
└── {celltype}/
    ├── {celltype}_measures.csv           # Pairwise similarity scores
    ├── {celltype}_matrix.csv             # Donor×donor similarity matrix
    ├── {celltype}_adjusted.csv           # Covariate-adjusted similarity
    ├── {celltype}_gene_correlations.csv  # Ranked genes (KL divergence)
    ├── {celltype}_trajectory.csv         # Donor trajectory scores
    └── {celltype}_top_genes_trajectory.png  # Final visualization
```

## Demo Mode

Try the pipeline on a built-in synthetic dataset (no data needed, ~5 min):

```bash
make demo
```

Output: `results/demo/`

## Common Commands

```bash
make help                    # Show all targets
make explore                 # Inspect h5ad before configuring
make all                     # Run full pipeline
make demo                    # Run on demo dataset
make CONFIG=custom.yaml all  # Use a custom config file
make clean                   # Remove generated files for current project
```

## Documentation

- [Pipeline stages](docs/PIPELINE.md) — what each stage does, inputs/outputs
- [Adding datasets](docs/ADDING_DATASETS.md) — how to run on a new h5ad file
- [Troubleshooting](docs/TROUBLE.md) — common errors and fixes

## TODO
- optimize `make explore`, too much information displaying now

later:
- write some document, or some skill / agent / MCP for AI to do the analysis

For this pipeline:
- for donor adata (h5ad) file, merge meta.csv back to adata.obs region on sample_id. Make sample_id the index of adata.obs
- Remove non-hvg in the preprocessed h5ad file
- drop the columns and remove the flags in adata.var used for preprocessing.