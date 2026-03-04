# Force all stages to always run (so status messages print)
# Each stage checks if its output exists and skips if up-to-date
FORCE:

.PHONY: help setup clean clean-results all demo docker-build docker-pull explore visualize check-inputs preprocess

# Configuration
CONFIG  ?= config/pipeline.yaml
PYTHON  ?= uv run python

CELLTYPE := $(shell uv run python -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['analysis']['cell_type'])" 2>/dev/null)
PROJECT  := $(shell uv run python -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['project_name'])" 2>/dev/null)

# Input file paths from config (for prerequisite checks)
H5AD_PATH     := $(shell uv run python -c "import yaml; print(yaml.safe_load(open('$(CONFIG)'))['input']['h5ad_path'])" 2>/dev/null)
METADATA_PATH := $(shell uv run python -c "import yaml, sys; d=yaml.safe_load(open('$(CONFIG)')); print(d['input'].get('metadata_path', ''))" 2>/dev/null)

# Preprocessing paths from config
RAW_H5AD      := $(shell uv run python -c "import yaml; d=yaml.safe_load(open('$(CONFIG)')); print(d.get('preprocess', {}).get('raw_h5ad_path', ''))" 2>/dev/null)
PREPROC_H5AD  := $(shell uv run python -c "import yaml; d=yaml.safe_load(open('$(CONFIG)')); d.get('preprocess', {}).setdefault('raw_h5ad_path', ''); raw = d['preprocess']['raw_h5ad_path']; print(raw.rsplit('.',1)[0] + '_preprocessed.h5ad')" 2>/dev/null)

# Check if covariate adjustment is enabled (to determine if metadata is required)
HAS_COVARIATE := $(shell uv run python -c "import yaml; print('covariate_adjustment' in yaml.safe_load(open('$(CONFIG)')))" 2>/dev/null)

# Output paths (derived from config)
PROCESSED := data/$(PROJECT)
RESULTS   := results/$(PROJECT)

# ──────────────────────────────────────────────
# Default target
# ──────────────────────────────────────────────
all: check-inputs
	@echo "========================================"
	@echo "Covaris Pipeline"
	@echo "  Config: $(CONFIG)"
	@echo "  Project: $(PROJECT)"
	@echo "  Cell type: $(CELLTYPE)"
	@echo "========================================"
	@$(MAKE) visualize

# ──────────────────────────────────────────────
# Stage 1: Load and subset
# ──────────────────────────────────────────────
$(PROCESSED)/$(CELLTYPE)_subset.h5ad: $(CONFIG) FORCE
	@if [ -f $@ ]; then \
	    echo "[Stage 1] Up to date: $@"; \
	else \
	    echo "[Stage 1] Load and subset data → $@"; \
	    $(PYTHON) src/pipeline/01_load_and_subset.py --config $(CONFIG); \
	fi

# ──────────────────────────────────────────────
# Stage 2: Compute similarity
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_measures.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad FORCE
	@if [ -f $@ ]; then \
	    echo "[Stage 2] Up to date: $@"; \
	else \
	    echo "[Stage 2] Computing pairwise similarity → $@"; \
	    $(PYTHON) src/pipeline/02_compute_similarity.py --config $(CONFIG); \
	fi

# ──────────────────────────────────────────────
# Stage 3: Symmetrize
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_matrix.csv: $(RESULTS)/$(CELLTYPE)_measures.csv FORCE
	@if [ -f $@ ]; then \
	    echo "[Stage 3] Up to date: $@"; \
	else \
	    echo "[Stage 3] Symmetrizing similarity matrix → $@"; \
	    $(PYTHON) src/pipeline/03_symmetrize_matrix.py --config $(CONFIG); \
	fi

# ──────────────────────────────────────────────
# Stage 4: Adjust covariates
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_adjusted.csv: $(RESULTS)/$(CELLTYPE)_matrix.csv FORCE
	@if [ -f $@ ]; then \
	    echo "[Stage 4] Up to date: $@"; \
	else \
	    echo "[Stage 4] Adjusting for covariates → $@"; \
	    $(PYTHON) src/pipeline/04_adjust_covariates.py --config $(CONFIG); \
	fi

# ──────────────────────────────────────────────
# Stage 5: Create donor AnnData
# ──────────────────────────────────────────────
$(PROCESSED)/$(CELLTYPE)_donor.h5ad: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(RESULTS)/$(CELLTYPE)_adjusted.csv FORCE
	@if [ -f $@ ]; then \
	    echo "[Stage 5] Up to date: $@"; \
	else \
	    echo "[Stage 5] Creating donor-level AnnData → $@"; \
	    $(PYTHON) src/pipeline/05_create_donor_adata.py --config $(CONFIG); \
	fi

# ──────────────────────────────────────────────
# Stage 6: Rank genes
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_gene_correlations.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(RESULTS)/$(CELLTYPE)_adjusted.csv FORCE
	@if [ -f $@ ]; then \
	    echo "[Stage 6] Up to date: $@"; \
	else \
	    echo "[Stage 6] Ranking genes by KL divergence correlation → $@"; \
	    $(PYTHON) src/pipeline/06_rank_genes.py --config $(CONFIG); \
	fi

# ──────────────────────────────────────────────
# Stage 7: Fit trajectory
# ──────────────────────────────────────────────
$(RESULTS)/$(CELLTYPE)_trajectory.csv: $(PROCESSED)/$(CELLTYPE)_donor.h5ad FORCE
	@if [ -f $@ ]; then \
	    echo "[Stage 7] Up to date: $@"; \
	else \
	    echo "[Stage 7] Fitting MorphoGAM trajectory → $@"; \
	    $(PYTHON) src/pipeline/07_fit_trajectory.py --config $(CONFIG); \
	fi

# ──────────────────────────────────────────────
# Stage 8: Visualize
# ──────────────────────────────────────────────
visualize: $(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png
	@echo ""
	@echo "========================================"
	@echo "Pipeline complete!"
	@echo "  Results: $(RESULTS)/"
	@echo "  Plot: $(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png"
	@echo "========================================"

$(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png: $(PROCESSED)/$(CELLTYPE)_donor.h5ad $(RESULTS)/$(CELLTYPE)_gene_correlations.csv $(RESULTS)/$(CELLTYPE)_trajectory.csv FORCE
	@if [ -f $@ ]; then \
	    echo "[Stage 8] Up to date: $@"; \
	else \
	    echo "[Stage 8] Visualizing top genes → $@"; \
	    $(PYTHON) src/pipeline/08_visualize_genes.py --config $(CONFIG); \
	fi

# ──────────────────────────────────────────────
# Convenience targets
# ──────────────────────────────────────────────

# Run on demo dataset
demo: check-inputs
	@echo "Running pipeline on DEMO dataset..."
	@echo ""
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
setup: docker-pull
	@echo "Installing Python dependencies..."
	uv sync
	@echo "Creating directories..."
	mkdir -p raw_data
	@echo ""
	@echo "========================================"
	@echo "Setup complete!"
	@echo ""
	@echo "Next steps:"
	@echo "  1. Place your h5ad file in raw_data/"
	@echo "  2. Run 'make explore' to inspect your data"
	@echo "  3. Edit config/pipeline.yaml with your settings"
	@echo "  4. Run 'make all' to execute the pipeline"
	@echo ""
	@echo "See docs/ADDING_DATASETS.md for detailed instructions."
	@echo "========================================"

# Validate input files exist before running pipeline
check-inputs:
	@if [ ! -f "$(H5AD_PATH)" ]; then \
		if [ -n "$(RAW_H5AD)" ] && [ -f "$(RAW_H5AD)" ]; then \
			echo "Note: Preprocessed file not found: $(H5AD_PATH)"; \
			echo "  Raw file exists: $(RAW_H5AD)"; \
			echo ""; \
			echo "Run 'make preprocess' to create the preprocessed file."; \
			exit 1; \
		else \
			echo "Error: Input h5ad file not found:"; \
			echo "  Expected: $(H5AD_PATH)"; \
			echo ""; \
			echo "Please:"; \
			echo "  1. Place your h5ad file at the path above, or"; \
			echo "  2. Update input.h5ad_path in $(CONFIG)"; \
			echo "  3. Run 'make explore' to inspect your data structure"; \
			exit 1; \
		fi; \
	fi
	@if [ "$(HAS_COVARIATE)" = "True" ] && [ -n "$(METADATA_PATH)" ] && [ ! -f "$(METADATA_PATH)" ]; then \
		echo "Error: Metadata file not found (required for covariate_adjustment):"; \
		echo "  Expected: $(METADATA_PATH)"; \
		echo ""; \
		echo "Please place your metadata CSV at the path above, or"; \
		echo "update input.metadata_path in $(CONFIG)"; \
		exit 1; \
	fi
	@echo "Input files validated."

# Preprocess raw h5ad file
preprocess: $(CONFIG)
	@if [ -n "$(RAW_H5AD)" ] && [ -f "$(RAW_H5AD)" ]; then \
	    echo "[Preprocess] Processing $(RAW_H5AD)"; \
	    $(PYTHON) scripts/preprocess_data.py --config $(CONFIG); \
	elif [ -z "$(RAW_H5AD)" ]; then \
	    echo "Error: No preprocess.raw_h5ad_path specified in $(CONFIG)"; \
	    exit 1; \
	else \
	    echo "Error: Raw h5ad not found: $(RAW_H5AD)"; \
	    exit 1; \
	fi

# Explore h5ad structure (run before filling in pipeline.yaml)
explore: check-inputs
	$(PYTHON) src/pipeline/00_explore_data.py --config $(CONFIG)

# Remove all generated files for the current project
clean:
	@echo "This will DELETE:"
	@echo "  - data/$(PROJECT)/*"
	@echo "  - results/$(PROJECT)/*"
	@echo "  - All __pycache__ directories"
	@echo "  - All .pyc files"
	@echo ""
	@read -p "Are you sure? [y/N] " confirm; \
	if [ "$$confirm" != "y" ] && [ "$$confirm" != "Y" ]; then \
		echo "Aborted."; \
		exit 1; \
	fi
	@echo "Cleaning all generated files for project '$(PROJECT)'..."
	rm -rf data/$(PROJECT)/* results/$(PROJECT)/*
	find . -type d -name __pycache__ -exec rm -rf {} + 2>/dev/null || true
	find . -type f -name "*.pyc" -delete 2>/dev/null || true
	@echo "Clean complete."

# Remove only results (keep processed h5ad files)
clean-results:
	@echo "This will DELETE:"
	@echo "  - results/$(PROJECT)/*"
	@echo ""
	@read -p "Are you sure? [y/N] " confirm; \
	if [ "$$confirm" != "y" ] && [ "$$confirm" != "Y" ]; then \
		echo "Aborted."; \
		exit 1; \
	fi
	@echo "Cleaning results for project '$(PROJECT)'..."
	rm -rf results/$(PROJECT)/*
	@echo "Clean complete."

# ──────────────────────────────────────────────
# Help
# ──────────────────────────────────────────────
help:
	@echo "Covaris Pipeline"
	@echo ""
	@echo "Targets:"
	@echo "  setup          Install deps, pull Docker image from Hub, create directories"
	@echo "  preprocess     Preprocess raw h5ad file (QC filtering, normalization, HVG selection)"
	@echo "  explore        Inspect h5ad file structure (cell types, metadata columns)"
	@echo "  all            Run full pipeline (default: config/pipeline.yaml)"
	@echo "  demo           Run pipeline on the included demo dataset"
	@echo "  docker-pull    Pull MorphoGAM Docker image from Docker Hub (skips if exists locally)"
	@echo "  docker-build   Build MorphoGAM Docker image from source (skips if exists)"
	@echo "  clean          Remove all generated files for current project"
	@echo "  clean-results  Remove only results for current project"
	@echo "  help           Show this message"
	@echo ""
	@echo "Usage:"
	@echo "  make setup                   # First-time setup (pulls from Docker Hub)"
	@echo "  make preprocess              # Preprocess raw data before running pipeline"
	@echo "  make explore                 # Inspect your data (do this first!)"
	@echo "  make all                     # Run full pipeline"
	@echo "  make demo                    # Test on demo dataset"
	@echo "  make docker-build            # Build image from source instead of pulling"
	@echo "  make CONFIG=custom.yaml all  # Use a custom config"
