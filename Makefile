.PHONY: help setup clean clean-results all demo docker-build docker-pull explore

# Configuration
CONFIG  ?= config/pipeline.yaml
PYTHON  ?= uv run python

CELLTYPE := $(shell uv run python -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['analysis']['cell_type'])" 2>/dev/null)
PROJECT  := $(shell uv run python -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['project_name'])" 2>/dev/null)

# Output paths (derived from config)
PROCESSED := data/$(PROJECT)
RESULTS   := results/$(PROJECT)

# ──────────────────────────────────────────────
# Default target
# ──────────────────────────────────────────────
all: visualize

# ──────────────────────────────────────────────
# Stage 1: Load and subset
# ──────────────────────────────────────────────
$(PROCESSED)/$(CELLTYPE)_subset.h5ad: $(CONFIG)
	$(PYTHON) src/pipeline/01_load_and_subset.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Stage 2: Compute similarity
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_measures.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad
	$(PYTHON) src/pipeline/02_compute_similarity.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Stage 3: Symmetrize
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_matrix.csv: $(RESULTS)/$(CELLTYPE)_measures.csv
	$(PYTHON) src/pipeline/03_symmetrize_matrix.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Stage 4: Adjust covariates
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_adjusted.csv: $(RESULTS)/$(CELLTYPE)_matrix.csv
	$(PYTHON) src/pipeline/04_adjust_covariates.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Stage 5: Create donor AnnData
# ──────────────────────────────────────────────
$(PROCESSED)/$(CELLTYPE)_donor.h5ad: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(RESULTS)/$(CELLTYPE)_adjusted.csv
	$(PYTHON) src/pipeline/05_create_donor_adata.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Stage 6: Rank genes
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_gene_correlations.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(RESULTS)/$(CELLTYPE)_adjusted.csv
	$(PYTHON) src/pipeline/06_rank_genes.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Stage 7: Fit trajectory
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_trajectory.csv: $(PROCESSED)/$(CELLTYPE)_donor.h5ad
	$(PYTHON) src/pipeline/07_fit_trajectory.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Stage 8: Visualize
# ──────────────────────────────────────────────
visualize: $(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png

$(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png: $(PROCESSED)/$(CELLTYPE)_donor.h5ad $(RESULTS)/$(CELLTYPE)_gene_correlations.csv $(RESULTS)/$(CELLTYPE)_trajectory.csv
	$(PYTHON) src/pipeline/08_visualize_genes.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Convenience targets
# ──────────────────────────────────────────────

# Run on demo dataset
demo:
	$(MAKE) all CONFIG=config/pipeline.demo.yaml

# Build MorphoGAM Docker image (repo root is build context for docker/run_morphogam.R)
DOCKER_IMAGE := morphogam-trajectory:latest
DOCKER_HUB_IMAGE := damarisdeng/morphogam-trajectory:latest

docker-build:
	@if docker image inspect $(DOCKER_IMAGE) >/dev/null 2>&1; then \
		echo "Image $(DOCKER_IMAGE) already exists. Skipping build."; \
	else \
		echo "Building $(DOCKER_IMAGE)..."; \
		docker build -f docker/Dockerfile.morphogam -t $(DOCKER_IMAGE) .; \
	fi

# Pull from Docker Hub (only if not already present locally)
docker-pull:
	@if docker image inspect $(DOCKER_IMAGE) >/dev/null 2>&1; then \
		echo "Image $(DOCKER_IMAGE) already exists locally. Skipping pull."; \
	else \
		echo "Pulling $(DOCKER_HUB_IMAGE) from Docker Hub..."; \
		docker pull $(DOCKER_HUB_IMAGE); \
		docker tag $(DOCKER_HUB_IMAGE) $(DOCKER_IMAGE); \
		echo "Image pulled and tagged as $(DOCKER_IMAGE)"; \
	fi

# First-time setup
setup: docker-build
	uv sync
	mkdir -p raw_data
	@echo "Setup complete. Place your h5ad file in raw_data/ (see docs/ADDING_DATASETS.md)"

# Explore h5ad structure (run before filling in pipeline.yaml)
explore:
	$(PYTHON) src/pipeline/00_explore_data.py --config $(CONFIG)

# Remove all generated files for the current project
clean:
	rm -rf data/$(PROJECT)/* results/$(PROJECT)/*
	find . -type d -name __pycache__ -exec rm -rf {} + 2>/dev/null || true
	find . -type f -name "*.pyc" -delete 2>/dev/null || true

# Remove only results (keep processed h5ad files)
clean-results:
	rm -rf results/$(PROJECT)/*

# ──────────────────────────────────────────────
# Help
# ──────────────────────────────────────────────
help:
	@echo "Covaris Pipeline"
	@echo ""
	@echo "Targets:"
	@echo "  setup          Install deps, build Docker image, create directories"
	@echo "  explore        Inspect h5ad file structure (cell types, metadata columns)"
	@echo "  all            Run full pipeline (default: config/pipeline.yaml)"
	@echo "  demo           Run pipeline on the included demo dataset"
	@echo "  docker-build   Build MorphoGAM Docker image (skips if exists)"
	@echo "  docker-pull    Pull MorphoGAM Docker image from Docker Hub (skips if exists locally)"
	@echo "  clean          Remove all generated files for current project"
	@echo "  clean-results  Remove only results for current project"
	@echo "  help           Show this message"
	@echo ""
	@echo "Usage:"
	@echo "  make setup                   # First-time setup"
	@echo "  make explore                 # Inspect your data (do this first!)"
	@echo "  make all                     # Run full pipeline"
	@echo "  make demo                    # Test on demo dataset"
	@echo "  make docker-pull             # Pull image from Docker Hub instead of building"
	@echo "  make CONFIG=custom.yaml all  # Use a custom config"
