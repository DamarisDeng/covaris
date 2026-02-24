# Implementation Plan: Covaris Repository Restructure

## Context

The covaris repository currently contains a well-structured Python package with scientific functions for shape conformity analysis, feature detection, and trajectory fitting. However, the analysis workflow exists only as a Jupyter notebook (`full_pipeline_analysis.ipynb`) with hardcoded paths and no reproducible pipeline infrastructure. This restructure will transform the repository into a production-ready data science pipeline that can be executed via `make setup && make all` from a fresh clone, enabling reproducible analysis across datasets and collaborators.

**Problem**: No standardized directory structure, no config management, no automation, hardcoded absolute paths, manual parameter tracking, non-reproducible environment setup.

**Solution**: Create a `uv`-managed pipeline with YAML configuration, Makefile orchestration, modular pipeline scripts, proper data directories, demo dataset, and comprehensive documentation.

## Proposed Directory Structure

```
covaris_repo/
├── data/
│   ├── raw/                          # User-provided h5ad files (gitignored)
│   │   ├── .gitkeep
│   │   └── README.md                 # Instructions for placing input files
│   ├── processed/                    # Intermediate pipeline outputs (gitignored)
│   │   └── .gitkeep
│   └── demo/                         # Small demo dataset (committed to git)
│       ├── demo_10donors_500genes.h5ad
│       └── demo_metadata.csv
├── results/                          # Pipeline outputs (gitignored)
│   ├── celltype/                     # Similarity matrices per cell type
│   ├── distribution/                 # Gene ranking results
│   └── figures/                      # Visualizations
├── notebooks/                        # Analysis notebooks (already exists)
│   └── full_pipeline_analysis.ipynb  # Source of truth (keep as reference)
├── src/
│   └── pipeline/                     # Pipeline entry point scripts
│       ├── 00_explore_data.py        # Helper to inspect h5ad structure
│       ├── 01_load_and_subset.py
│       ├── 02_compute_similarity.py
│       ├── 03_symmetrize_matrix.py
│       ├── 04_adjust_covariates.py
│       ├── 05_create_donor_adata.py
│       ├── 06_rank_genes.py
│       ├── 07_fit_trajectory.py
│       └── 08_visualize_genes.py
├── config/
│   ├── pipeline.yaml                 # Main configuration (production)
│   └── pipeline.demo.yaml            # Demo configuration (small dataset)
├── docker/                           # Existing Docker setup (already present)
│   ├── Dockerfile.morphogam          # MorphoGAM R package Docker image (EXISTING)
│   └── run_morphogam.R               # R script for trajectory fitting (EXISTING)
├── docs/
│   ├── README.md                     # Main documentation
│   ├── PIPELINE.md                   # Pipeline stage descriptions
│   ├── TROUBLESHOOTING.md            # Common issues and solutions
│   └── ADDING_DATASETS.md            # How to analyze new datasets
├── covaris/                          # Existing package (NO CHANGES to scientific logic)
│   ├── __init__.py
│   ├── calculate_metrics.py
│   ├── feature_detection.py
│   ├── organize_data.py
│   ├── regress_covariates.py
│   ├── trajectory.py
│   ├── gene_shift_stats.py
│   └── archive_functions.py
├── .gitignore                        # Ignore data/raw, data/processed, results, *.h5ad
├── pyproject.toml                    # uv-managed dependencies
├── Makefile                          # Pipeline orchestration
└── README.md                         # Quick start guide

```

**Rationale**:
- **data/**: Separates raw inputs (user-provided), processed intermediates (pipeline-generated), and demo (version-controlled)
- **results/**: All final outputs go here, gitignored to avoid committing large files
- **src/pipeline/**: Entry point scripts separate from package logic (single responsibility)
- **config/**: Centralized configuration with demo variant
- **docker/**: Infrastructure code for reproducible trajectory fitting
- **docs/**: Comprehensive documentation for different audiences

## config/pipeline.yaml Schema

**NOTE**: Users must first explore their data to determine available cell types and covariate columns. A helper script `src/pipeline/00_explore_data.py` will be provided to inspect the h5ad file structure.

```yaml
# Pipeline Configuration File
# All paths relative to repository root

# Input data
input:
  h5ad_path: data/raw/bmtl_500247x3000_annotated.h5ad
  metadata_path: data/raw/metadata.csv  # optional, required if covariate_adjustment.enabled=true

# Cell type analysis
# IMPORTANT: Run `python src/pipeline/00_explore_data.py --config config/pipeline.yaml` first
# to see available cell types and metadata columns before filling these values
analysis:
  cell_type: ETP                      # Value from celltype_col to subset (e.g., 'ETP', 'HSC', 'B')
  celltype_col: predicted_labels_coarse  # Column in adata.obs containing cell type labels
  donor_id_col: donor_id              # Column in adata.obs containing donor identifiers

# Output directories
output:
  processed_dir: data/processed
  results_dir: results
  figures_dir: results/figures

# Shape conformity parameters (calculate_metrics.py)
shape_conformity:
  r: 30                               # Number of singular values
  n_oversamples: 15                   # Randomized SVD oversampling
  n_iter: 5                           # Power iterations
  random_state: 0                     # Reproducibility seed

# Covariate adjustment (regress_covariates.py)
# Run 00_explore_data.py to see available metadata columns before setting these
covariate_adjustment:
  enabled: true                       # Set false to skip covariate adjustment
  covariates:                         # Columns from metadata_path to adjust for
    - age                             # Example: continuous covariate
    - sex                             # Example: categorical covariate
    - batch                           # Example: categorical covariate
  categorical_covariates:             # Explicitly mark as categorical (auto-inferred if empty)
    - sex
    - batch
  # Note: Leave covariates list empty [] to skip adjustment even if enabled=true

# KL divergence parameters (feature_detection.py)
kl_divergence:
  n_positive_bins: 9                  # Log-scale bins for positive expression
  zero_bin: true                      # Explicit zero bin for dropout
  alpha: 0.5                          # Jeffreys prior pseudocount
  top_genes: 100                      # Number of top genes to save

# Trajectory fitting (trajectory.py)
trajectory:
  enabled: true                       # Set false to skip if Docker unavailable
  docker_image: morphogam-trajectory:latest
  check_docker: true                  # Validate Docker before running

# Visualization
visualization:
  n_genes_to_plot: 6                  # Top genes for trajectory plot
  figure_dpi: 120
  point_size: 100
  point_alpha: 0.7
  color_percentiles: [10, 90]         # vmin=p10, vmax=p90

# Demo mode (used by pipeline.demo.yaml)
demo:
  enabled: false                      # Set true in demo config
  n_donors: 10                        # Subset to first N donors
  n_genes: 500                        # Subset to random N genes
```

**config/pipeline.demo.yaml** (inherits from pipeline.yaml with overrides):
```yaml
input:
  h5ad_path: data/demo/demo_10donors_500genes.h5ad
  metadata_path: data/demo/demo_metadata.csv

demo:
  enabled: true

kl_divergence:
  top_genes: 20                       # Fewer genes for demo

visualization:
  n_genes_to_plot: 3                  # Fewer plots for demo
```

## Pipeline Scripts Design

Each script in `src/pipeline/` follows this template:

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
import covaris

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, help='Path to pipeline.yaml')
    args = parser.parse_args()

    # Load config
    with open(args.config) as f:
        config = yaml.safe_load(f)

    # Resolve paths (all relative to repo root)
    input_path = Path(config['input']['...'])
    output_path = Path(config['output']['...'])

    # Call existing covaris functions (NO new scientific logic)
    result = covaris.existing_function(data, **config['section'])

    # Write output
    result.to_csv(output_path)

if __name__ == '__main__':
    main()
```

### Script Breakdown

| Script | Inputs | Outputs | Covaris Functions | Notes |
|--------|--------|---------|-------------------|-------|
| `00_explore_data.py` | config['input']['h5ad_path'] | Terminal output (no files) | scanpy.read_h5ad | Prints: cell types, counts, metadata columns, donor info |
| `01_load_and_subset.py` | config['input']['h5ad_path'] | `data/processed/{celltype}_subset.h5ad` | scanpy.read_h5ad, subset by celltype | Demo mode: subset donors/genes |
| `02_compute_similarity.py` | `{celltype}_subset.h5ad` | `results/celltype/{celltype}_measures.csv` | covaris.shape_conformity_measure | Pairwise on all donors, resumable |
| `03_symmetrize_matrix.py` | `{celltype}_measures.csv` | `results/celltype/{celltype}_matrix.csv` | covaris.measure2matrix | Convert to symmetric 74×74 |
| `04_adjust_covariates.py` | `{celltype}_matrix.csv`, metadata | `results/celltype/{celltype}_adjusted.csv` | covaris.adjust_similarity | If enabled in config |
| `05_create_donor_adata.py` | `{celltype}_subset.h5ad`, `{celltype}_adjusted.csv` | `data/processed/{celltype}_donor.h5ad` | covaris.initialize_donor_adata | Aggregates to donor level |
| `06_rank_genes.py` | `{celltype}_subset.h5ad`, `{celltype}_adjusted.csv` | `results/distribution/{celltype}_gene_correlations.csv`, `gene_dict_{celltype}.json` | covaris.rank_genes_by_correlation | KL divergence on all genes |
| `07_fit_trajectory.py` | `{celltype}_donor.h5ad` | `results/distribution/{celltype}_trajectory.csv` | covaris.fit_trajectory | Docker MorphoGAM, skip if disabled |
| `08_visualize_genes.py` | `{celltype}_donor.h5ad`, gene_correlations, trajectory | `results/figures/{celltype}_top_genes_trajectory.png` | covaris visualization + scanpy | Plot top N genes on trajectory |

**Key Design Principles**:
- No scientific logic in scripts (only orchestration)
- All paths from config (no hardcoding)
- No `os.chdir` calls
- Each script is independently testable
- Clear input/output contracts

## Makefile Design

```makefile
.PHONY: help setup clean clean-results all demo docker-build

# Configuration
CONFIG ?= config/pipeline.yaml
CELLTYPE := $(shell python -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['analysis']['cell_type'])")

# Output paths (derived from config)
PROCESSED := data/processed
RESULTS := results

# File-based targets (dependency chain)
all: visualize

# Stage 1: Load and subset
$(PROCESSED)/$(CELLTYPE)_subset.h5ad: config/pipeline.yaml
	python src/pipeline/01_load_and_subset.py --config $(CONFIG)

# Stage 2: Compute similarity
$(RESULTS)/celltype/$(CELLTYPE)_measures.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad
	python src/pipeline/02_compute_similarity.py --config $(CONFIG)

# Stage 3: Symmetrize
$(RESULTS)/celltype/$(CELLTYPE)_matrix.csv: $(RESULTS)/celltype/$(CELLTYPE)_measures.csv
	python src/pipeline/03_symmetrize_matrix.py --config $(CONFIG)

# Stage 4: Adjust covariates
$(RESULTS)/celltype/$(CELLTYPE)_adjusted.csv: $(RESULTS)/celltype/$(CELLTYPE)_matrix.csv
	python src/pipeline/04_adjust_covariates.py --config $(CONFIG)

# Stage 5: Create donor AnnData
$(PROCESSED)/$(CELLTYPE)_donor.h5ad: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(RESULTS)/celltype/$(CELLTYPE)_adjusted.csv
	python src/pipeline/05_create_donor_adata.py --config $(CONFIG)

# Stage 6: Rank genes
$(RESULTS)/distribution/$(CELLTYPE)_gene_correlations.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(RESULTS)/celltype/$(CELLTYPE)_adjusted.csv
	python src/pipeline/06_rank_genes.py --config $(CONFIG)

# Stage 7: Fit trajectory
$(RESULTS)/distribution/$(CELLTYPE)_trajectory.csv: $(PROCESSED)/$(CELLTYPE)_donor.h5ad
	python src/pipeline/07_fit_trajectory.py --config $(CONFIG)

# Stage 8: Visualize
visualize: $(RESULTS)/figures/$(CELLTYPE)_top_genes_trajectory.png

$(RESULTS)/figures/$(CELLTYPE)_top_genes_trajectory.png: $(PROCESSED)/$(CELLTYPE)_donor.h5ad $(RESULTS)/distribution/$(CELLTYPE)_gene_correlations.csv $(RESULTS)/distribution/$(CELLTYPE)_trajectory.csv
	python src/pipeline/08_visualize_genes.py --config $(CONFIG)

# Demo mode
demo:
	$(MAKE) all CONFIG=config/pipeline.demo.yaml

# Docker image build (note: context is docker/ directory, not repo root)
docker-build:
	docker build -f docker/Dockerfile.morphogam -t morphogam-trajectory:latest .

# Setup
setup: docker-build
	uv sync
	mkdir -p data/raw data/processed results/celltype results/distribution results/figures
	@echo "Setup complete. Place your h5ad file in data/raw/ (see data/raw/README.md)"

# Clean
clean:
	rm -rf $(PROCESSED)/* $(RESULTS)/*
	find . -type d -name __pycache__ -exec rm -rf {} +
	find . -type f -name "*.pyc" -delete

clean-results:
	rm -rf $(RESULTS)/*

# Explore data (helper target)
explore:
	python src/pipeline/00_explore_data.py --config $(CONFIG)

# Help
help:
	@echo "Covaris Pipeline Makefile"
	@echo ""
	@echo "Targets:"
	@echo "  setup          - Install dependencies, build Docker image, create directories"
	@echo "  explore        - Inspect h5ad file structure (cell types, metadata columns)"
	@echo "  all            - Run full pipeline (default: config/pipeline.yaml)"
	@echo "  demo           - Run pipeline on demo dataset"
	@echo "  docker-build   - Build MorphoGAM Docker image"
	@echo "  clean          - Remove all generated files"
	@echo "  clean-results  - Remove only results (keep processed data)"
	@echo "  help           - Show this help message"
	@echo ""
	@echo "Usage:"
	@echo "  make setup              # First-time setup"
	@echo "  make explore            # Inspect your data (do this first!)"
	@echo "  make all                # Run full pipeline"
	@echo "  make demo               # Test on small dataset"
	@echo "  make CONFIG=custom.yaml # Use custom config"
```

**Dependency Graph**:
```
config/pipeline.yaml
    ↓
[01] celltype_subset.h5ad ←─────────┐
    ↓                                │
[02] measures.csv                   │
    ↓                                │
[03] matrix.csv                     │
    ↓                                │
[04] adjusted.csv ←──────────────┬──┘
    ↓                             │
[05] donor.h5ad ─────────────┬───┘
    ↓                         │
[06] gene_correlations.csv   │
    ↓                         │
[07] trajectory.csv          │
    ↓                         │
[08] figures/top_genes.png ←─┴──────┘
```

## pyproject.toml (uv-managed)

```toml
[project]
name = "covaris"
version = "0.1.0"
description = "Shape conformity analysis for single-cell RNA-seq data"
readme = "README.md"
requires-python = ">=3.9"
license = {text = "MIT"}

dependencies = [
    "numpy>=1.24.0",
    "pandas>=2.0.0",
    "scipy>=1.10.0",
    "scikit-learn>=1.3.0",
    "scanpy>=1.9.0",
    "anndata>=0.9.0",
    "matplotlib>=3.7.0",
    "seaborn>=0.12.0",
    "tqdm>=4.65.0",
    "pyyaml>=6.0",
]

[project.optional-dependencies]
dev = [
    "jupyter>=1.0.0",
    "pytest>=7.3.0",
    "black>=23.0.0",
    "ruff>=0.0.270",
]

[build-system]
requires = ["setuptools>=61.0"]
build-backend = "setuptools.build_meta"

[tool.uv]
dev-dependencies = [
    "jupyter>=1.0.0",
]

[tool.black]
line-length = 100
target-version = ['py39']

[tool.ruff]
line-length = 100
select = ["E", "F", "I"]
```

## Documentation Structure

### README.md (Quick Start)
```markdown
# Covaris: Shape Conformity Analysis Pipeline

Reproducible pipeline for analyzing donor-level shape conformity and feature detection in single-cell RNA-seq data.

## Quick Start

### 1. Setup
```bash
git clone <repo-url>
cd covaris_repo
make setup
```

### 2. Place your data
```bash
cp /path/to/your/data.h5ad data/raw/bmtl_500247x3000_annotated.h5ad
cp /path/to/metadata.csv data/raw/metadata.csv  # optional
```

### 3. Explore your data (IMPORTANT)
```bash
# Copy template and fill in basic paths
cp config/pipeline.yaml.template config/pipeline.yaml
# Edit config/pipeline.yaml: set h5ad_path and metadata_path

# Explore data structure to see available cell types and metadata columns
make explore
# This will show: cell types, donor counts, metadata columns, etc.
# Use this information to fill in cell_type and covariates in config/pipeline.yaml
```

### 4. Run pipeline
```bash
# Demo mode (small dataset, ~5 min) - config pre-filled
make demo

# Full pipeline (after editing config/pipeline.yaml based on explore output)
make all
```

### 4. View results
```bash
ls results/distribution/    # Gene rankings
ls results/figures/         # Trajectory visualizations
```

## Documentation
- [Pipeline Description](docs/PIPELINE.md) - Detailed stage documentation
- [Adding Datasets](docs/ADDING_DATASETS.md) - Analyzing new datasets
- [Troubleshooting](docs/TROUBLESHOOTING.md) - Common issues

## Requirements
- Python 3.9+
- Docker (for trajectory fitting)
- 16GB+ RAM (for full dataset)
```

### docs/PIPELINE.md
- 8 pipeline stages with scientific descriptions
- Algorithm details (shape conformity, KL divergence)
- Configuration options
- Output file formats

### docs/ADDING_DATASETS.md
- How to prepare h5ad files
- Required AnnData structure (.obs columns)
- Creating custom configs
- Running multi-celltype analyses

### docs/TROUBLESHOOTING.md
- Docker not available → skip trajectory or build image
- Memory issues → use demo mode or subset donors
- Missing dependencies → uv sync
- Path errors → check config paths

## Critical Files to Modify

### New Files to Create
1. **`src/pipeline/*.py`** (9 scripts including 00_explore_data.py) - Pipeline entry points
2. **`config/pipeline.yaml.template`** - Configuration template with instructions
3. **`config/pipeline.demo.yaml`** - Demo configuration (pre-filled)
4. **`data/demo/demo_10donors_500genes.h5ad`** - Demo dataset (created from full data)
5. **`data/raw/README.md`** - Instructions for users
6. **`pyproject.toml`** - uv configuration
7. **`Makefile`** - Pipeline orchestration
8. **`README.md`** - Quick start guide
9. **`docs/PIPELINE.md`** - Pipeline documentation
10. **`docs/ADDING_DATASETS.md`** - Dataset guide
11. **`docs/TROUBLESHOOTING.md`** - Troubleshooting guide
12. **`.gitignore`** - Add data/raw, data/processed, results, *.h5ad (except demo)

### Existing Files (DO NOT MODIFY)
- **`docker/Dockerfile.morphogam`** - Already present and functional
- **`docker/run_morphogam.R`** - Already present and functional
- **`covaris/*.py`** - Scientific logic (note: not all functions will be used in pipeline)

### Files to Reorganize (use `git mv`)
1. `notebook/full_pipeline_analysis.ipynb` - Already in correct location (keep)

### Files NOT to Modify
- **`covaris/*.py`** - NO CHANGES to scientific logic (preserve exactly as is)
- **`covaris/__init__.py`** - Keep existing exports

## Implementation Sequence

1. **Create directory structure** (mkdir + .gitkeep files)
2. **Create data/raw/README.md** with user instructions
3. **Write config/pipeline.yaml.template** with instructions and placeholders
4. **Create pyproject.toml** and run `uv init` / `uv sync`
5. **Write 00_explore_data.py** - data exploration helper (PRIORITY - users need this first)
6. **Write 8 main pipeline scripts** (01-08) in src/pipeline/
7. **Create Makefile** with dependency chain (includes explore target)
8. **Generate demo dataset** (script to subset full h5ad to 10 donors, 500 genes)
9. **Write config/pipeline.demo.yaml** (pre-filled for demo data)
10. **Update .gitignore** (data/raw, data/processed, results, *.h5ad except demo)
11. **Write documentation** (README.md, docs/*.md)
12. **Test demo mode**: `make setup && make demo`
13. **Test full pipeline**: `make all` (if full data available)

**Note on Docker**: The docker/ folder is already present and functional. The Makefile's `docker-build` target should build from the repository root (context=.) since the Dockerfile copies from `docker/run_morphogam.R`.

## Verification Steps

### 1. Environment Setup
```bash
uv --version                          # Verify uv installed
make setup                            # Should complete without errors
docker images | grep morphogam        # Verify image built
```

### 2. Demo Mode
```bash
make demo                             # Should complete in ~5 minutes
ls results/figures/                   # Should contain ETP_top_genes_trajectory.png
cat results/distribution/gene_dict_ETP.json  # Should contain ~20 genes
```

### 3. File Structure
```bash
tree -L 2 -d                          # Verify directory structure
ls data/demo/*.h5ad                   # Demo dataset exists
ls config/*.yaml                      # Both configs exist
ls src/pipeline/*.py | wc -l          # Should be 8 scripts
```

### 4. Full Pipeline (if data available)
```bash
cp /path/to/full/data.h5ad data/raw/bmtl_500247x3000_annotated.h5ad
make all                              # Should complete in ~30-60 min
python -c "import scanpy as sc; adata = sc.read_h5ad('data/processed/ETP_donor.h5ad'); print(adata.shape)"  # Should be (74, 3000)
```

### 5. Reproducibility
```bash
make clean                            # Remove all outputs
make all                              # Re-run
diff results/distribution/gene_dict_ETP.json <previous_run>  # Should be identical (with fixed random_state)
```

### 6. Config Customization
```bash
cp config/pipeline.yaml config/pipeline.custom.yaml
# Edit custom.yaml: change cell_type to different value
make all CONFIG=config/pipeline.custom.yaml  # Should analyze different cell type
```

## Key Constraints

- **No hardcoded paths**: All paths from config, resolved relative to repo root
- **No os.chdir()**: All scripts preserve working directory
- **Minimal scientific changes**: Only extract parameters, no algorithm modifications
- **File-based workflow**: Makefile tracks dependencies via files, not internal state
- **Docker isolation**: Trajectory fitting fully containerized (existing docker/ folder)
- **Demo accessibility**: Demo dataset small enough to commit (<10MB h5ad)
- **Reproducibility**: Fixed random seeds in config ensure identical results
- **Documentation**: Every stage, config key, and output documented
- **User-guided config**: Users must explore their data first to determine cell types and covariates
- **Unused functions OK**: Not all covaris functions will be used in the pipeline - this is acceptable

## Success Criteria

1. ✅ Fresh clone → `make setup && make demo` completes successfully
2. ✅ All outputs in results/, no files in notebooks/ or covaris/
3. ✅ No absolute paths anywhere in config or scripts
4. ✅ Demo mode runs in <10 minutes on laptop
5. ✅ Full pipeline reproduces notebook results exactly (same gene rankings)
6. ✅ Docker builds successfully without external dependencies
7. ✅ All dependencies managed by uv
8. ✅ Documentation sufficient for new user to run analysis
9. ✅ Makefile correctly tracks dependencies (only reruns needed stages)
10. ✅ covaris/ package unchanged (scientific logic preserved)
