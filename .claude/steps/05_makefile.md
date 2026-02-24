# Step 5: Makefile

## Goal
Create a Makefile that orchestrates the pipeline with file-based dependency tracking.

## Makefile Content

```makefile
.PHONY: help setup clean clean-results all demo docker-build explore

# Configuration
CONFIG ?= config/pipeline.yaml
CELLTYPE := $(shell python -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['analysis']['cell_type'])")
PROJECT := $(shell python -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['project_name'])")

# Output paths (derived from config)
PROCESSED := data/$(PROJECT)
RESULTS := results/$(PROJECT)

# File-based targets (dependency chain)
all: visualize

# Stage 1: Load and subset
$(PROCESSED)/$(CELLTYPE)_subset.h5ad: $(CONFIG)
	python src/pipeline/01_load_and_subset.py --config $(CONFIG)

# Stage 2: Compute similarity
$(RESULTS)/$(CELLTYPE)_measures.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad
	python src/pipeline/02_compute_similarity.py --config $(CONFIG)

# Stage 3: Symmetrize
$(RESULTS)/$(CELLTYPE)_matrix.csv: $(RESULTS)/$(CELLTYPE)_measures.csv
	python src/pipeline/03_symmetrize_matrix.py --config $(CONFIG)

# Stage 4: Adjust covariates
$(RESULTS)/$(CELLTYPE)_adjusted.csv: $(RESULTS)/$(CELLTYPE)_matrix.csv
	python src/pipeline/04_adjust_covariates.py --config $(CONFIG)

# Stage 5: Create donor AnnData
$(PROCESSED)/$(CELLTYPE)_donor.h5ad: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(RESULTS)/$(CELLTYPE)_adjusted.csv
	python src/pipeline/05_create_donor_adata.py --config $(CONFIG)

# Stage 6: Rank genes
$(RESULTS)/$(CELLTYPE)_gene_correlations.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(RESULTS)/$(CELLTYPE)_adjusted.csv
	python src/pipeline/06_rank_genes.py --config $(CONFIG)

# Stage 7: Fit trajectory
$(RESULTS)/$(CELLTYPE)_trajectory.csv: $(PROCESSED)/$(CELLTYPE)_donor.h5ad
	python src/pipeline/07_fit_trajectory.py --config $(CONFIG)

# Stage 8: Visualize
visualize: $(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png

$(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png: $(PROCESSED)/$(CELLTYPE)_donor.h5ad $(RESULTS)/$(CELLTYPE)_gene_correlations.csv $(RESULTS)/$(CELLTYPE)_trajectory.csv
	python src/pipeline/08_visualize_genes.py --config $(CONFIG)

# Demo mode
demo:
	$(MAKE) all CONFIG=config/pipeline.demo.yaml

# Docker image build (context is repo root since Dockerfile copies docker/run_morphogam.R)
docker-build:
	docker build -f docker/Dockerfile.morphogam -t morphogam-trajectory:latest .

# Setup
setup: docker-build
	uv sync
	mkdir -p raw_data
	@echo "Setup complete. Place your h5ad file in raw_data/ (see raw_data/README.md)"

# Clean
clean:
	rm -rf data/$(PROJECT)/* results/$(PROJECT)/*
	find . -type d -name __pycache__ -exec rm -rf {} +
	find . -type f -name "*.pyc" -delete

clean-results:
	rm -rf results/$(PROJECT)/*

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
	@echo "  clean          - Remove all generated files for current project"
	@echo "  clean-results  - Remove only results for current project"
	@echo "  help           - Show this help message"
	@echo ""
	@echo "Usage:"
	@echo "  make setup              # First-time setup"
	@echo "  make explore            # Inspect your data (do this first!)"
	@echo "  make all                # Run full pipeline"
	@echo "  make demo               # Test on small dataset"
	@echo "  make CONFIG=custom.yaml # Use custom config"
```

## Dependency Graph
```
config/pipeline.yaml
    ↓
[01] data/{project}/{ct}_subset.h5ad
    ↓
[02] results/{project}/{ct}_measures.csv
    ↓
[03] results/{project}/{ct}_matrix.csv
    ↓
[04] results/{project}/{ct}_adjusted.csv ──┐
    ↓                                       │
[05] data/{project}/{ct}_donor.h5ad ───┐   │
    ↓                                   │   │
[06] results/{project}/{ct}_gene_correlations.csv
    ↓                                   │
[07] results/{project}/{ct}_trajectory.csv
    ↓                                   │
[08] results/{project}/{ct}_top_genes.png ←┘
```

## Verification
```bash
make help                 # Should print target list
make -n all               # Dry-run: shows commands without executing
make -n demo              # Dry-run: shows demo commands
```
