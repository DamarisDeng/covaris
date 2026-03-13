# Covaris Pipeline Makefile
# Uses proper dependency tracking for incremental builds

# Configuration
CONFIG  ?= config/pipeline.yaml
PYTHON  ?= uv run python

# Delete targets if their recipe fails (prevents incomplete outputs)
.DELETE_ON_ERROR:

# ──────────────────────────────────────────────
# Variable Caching from Config
# ──────────────────────────────────────────────
# Use basename only (no slashes) for makevars filename
CONFIG_STEM := $(basename $(notdir $(CONFIG)))
MAKEVARS_FILE := .makevars.$(CONFIG_STEM)

# Include generated variables (regenerated if CONFIG or helper script changes)
$(MAKEVARS_FILE): $(CONFIG) scripts/print_make_vars.py
	@echo "Regenerating makevars from $(CONFIG)..."
	@$(PYTHON) scripts/print_make_vars.py --config $(CONFIG) > $@

-include $(MAKEVARS_FILE)

# Output paths (derived from config)
PROCESSED := data/$(PROJECT)
RESULTS   := results/$(PROJECT)/$(CELLTYPE)
RESULTS_PROJECT := results/$(PROJECT)  # For clean targets (removes all cell types)

# Conditional adjusted matrix: use matrix.csv directly if no covariate adjustment
ifeq ($(HAS_COVARIATE),True)
ADJUSTED_MATRIX := $(RESULTS)/$(CELLTYPE)_adjusted.csv
else
ADJUSTED_MATRIX := $(RESULTS)/$(CELLTYPE)_matrix.csv
endif

# ──────────────────────────────────────────────
# Directory Creation Rules
# ──────────────────────────────────────────────
# These are order-only prerequisites (| syntax) - don't trigger rebuild when timestamps change
$(PROCESSED) $(RESULTS):
	@mkdir -p $@

# ──────────────────────────────────────────────
# Pipeline Stage Rules
# ──────────────────────────────────────────────

# Stage 1: Load and subset data (depends on CONFIG and H5AD_PATH)
$(PROCESSED)/$(CELLTYPE)_subset.h5ad: $(CONFIG) $(H5AD_PATH) | $(PROCESSED)
	@echo "[Stage 1] Load and subset data -> $@"
	$(PYTHON) src/pipeline/01_load_and_subset.py --config $(CONFIG)
	@test -f $@

# Stage 2: Compute pairwise similarity (depends on Stage 1 output)
$(RESULTS)/$(CELLTYPE)_measures.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad | $(RESULTS)
	@echo "[Stage 2] Computing pairwise similarity -> $@"
	$(PYTHON) src/pipeline/02_compute_similarity.py --config $(CONFIG)
	@test -f $@

# Stage 3: Symmetrize similarity matrix (depends on Stage 2 output)
$(RESULTS)/$(CELLTYPE)_matrix.csv: $(RESULTS)/$(CELLTYPE)_measures.csv | $(RESULTS)
	@echo "[Stage 3] Symmetrizing similarity matrix -> $@"
	$(PYTHON) src/pipeline/03_symmetrize_matrix.py --config $(CONFIG)
	@test -f $@

# Stage 4: Adjust for covariates (conditional - only runs if HAS_COVARIATE is True)
ifeq ($(HAS_COVARIATE),True)
$(RESULTS)/$(CELLTYPE)_adjusted.csv: $(RESULTS)/$(CELLTYPE)_matrix.csv $(METADATA_PATH) | $(RESULTS)
	@echo "[Stage 4] Adjusting for covariates -> $@"
	$(PYTHON) src/pipeline/04_adjust_covariates.py --config $(CONFIG)
	@test -f $@
endif

# Stage 5: Create donor-level AnnData (depends on Stage 1 and ADJUSTED_MATRIX)
$(PROCESSED)/$(CELLTYPE)_donor.h5ad: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(ADJUSTED_MATRIX) | $(PROCESSED)
	@echo "[Stage 5] Creating donor-level AnnData -> $@"
	$(PYTHON) src/pipeline/05_create_donor_adata.py --config $(CONFIG)
	@test -f $@

# Stage 6: Rank genes by KL divergence correlation (depends on Stage 1 and ADJUSTED_MATRIX)
$(RESULTS)/$(CELLTYPE)_gene_correlations.csv: $(PROCESSED)/$(CELLTYPE)_subset.h5ad $(ADJUSTED_MATRIX) | $(RESULTS)
	@echo "[Stage 6] Ranking genes by KL divergence correlation -> $@"
	$(PYTHON) src/pipeline/06_rank_genes.py --config $(CONFIG)
	@test -f $@

# Stage 7: Fit MorphoGAM trajectory (depends on Stage 5 output)
$(RESULTS)/$(CELLTYPE)_trajectory.csv: $(PROCESSED)/$(CELLTYPE)_donor.h5ad | $(RESULTS)
	@echo "[Stage 7] Fitting MorphoGAM trajectory -> $@"
	$(PYTHON) src/pipeline/07_fit_trajectory.py --config $(CONFIG)
	@test -f $@

# Stage 8: Visualize top genes (depends on Stage 5, Stage 6, Stage 7 outputs)
$(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png: $(PROCESSED)/$(CELLTYPE)_donor.h5ad $(RESULTS)/$(CELLTYPE)_gene_correlations.csv $(RESULTS)/$(CELLTYPE)_trajectory.csv | $(RESULTS)
	@echo "[Stage 8] Visualizing top genes -> $@"
	$(PYTHON) src/pipeline/08_visualize_genes.py --config $(CONFIG)
	@test -f $@

# ──────────────────────────────────────────────
# Main Targets
# ──────────────────────────────────────────────

# Default target
all: check-preproc
	@echo "========================================"
	@echo "Covaris Pipeline"
	@echo "  Config: $(CONFIG)"
	@echo "  Project: $(PROJECT)"
	@echo "  Cell type: $(CELLTYPE)"
	@echo "========================================"
	@$(MAKE) visualize

# Visualize target (final stage)
visualize: $(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png
	@echo ""
	@echo "========================================"
	@echo "Pipeline complete!"
	@echo "  Results: $(RESULTS)/"
	@echo "  Plot: $(RESULTS)/$(CELLTYPE)_top_genes_trajectory.png"
	@echo "========================================"

# ──────────────────────────────────────────────
# Convenience Targets
# ──────────────────────────────────────────────

# Run on demo dataset
demo: check-preproc
	@echo "Running pipeline on DEMO dataset..."
	@echo ""
	$(MAKE) all CONFIG=config/pipeline.demo.yaml

# ──────────────────────────────────────────────
# Docker Targets
# ──────────────────────────────────────────────
DOCKER_IMAGE := morphogam-trajectory:latest
DOCKER_HUB_IMAGE := damarisdeng/morphogam-trajectory:latest

docker-build:
	@if docker image inspect $(DOCKER_IMAGE) >/dev/null 2>&1; then \
		echo "Image $(DOCKER_IMAGE) already exists. Skipping build."; \
	else \
		echo "Building $(DOCKER_IMAGE)..."; \
		docker build -f docker/Dockerfile.morphogam -t $(DOCKER_IMAGE) .; \
	fi

docker-pull:
	@if docker image inspect $(DOCKER_IMAGE) >/dev/null 2>&1; then \
		echo "Image $(DOCKER_IMAGE) already exists locally. Skipping pull."; \
	else \
		echo "Pulling $(DOCKER_HUB_IMAGE) from Docker Hub..."; \
		docker pull $(DOCKER_HUB_IMAGE); \
		docker tag $(DOCKER_HUB_IMAGE) $(DOCKER_IMAGE); \
		echo "Image pulled and tagged as $(DOCKER_IMAGE)"; \
	fi

# ──────────────────────────────────────────────
# Setup and Initialization
# ──────────────────────────────────────────────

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

# ──────────────────────────────────────────────
# Input Validation
# ──────────────────────────────────────────────

# Check raw input exists (for preprocessing/explore)
check-raw:
	@if [ -n "$(RAW_H5AD)" ] && [ ! -f "$(RAW_H5AD)" ]; then \
		echo "Error: Raw h5ad file not found:"; \
		echo "  Expected: $(RAW_H5AD)"; \
		exit 1; \
	fi
	@if [ -z "$(RAW_H5AD)" ] && [ ! -f "$(H5AD_PATH)" ]; then \
		echo "Error: No valid input file found."; \
		echo "  Set preprocess.raw_h5ad_path or input.h5ad_path in $(CONFIG)"; \
		exit 1; \
	fi

# Check preprocessed h5ad exists (for pipeline stages)
check-preproc:
	@if [ ! -f "$(H5AD_PATH)" ]; then \
		if [ -n "$(RAW_H5AD)" ] && [ -f "$(RAW_H5AD)" ]; then \
			echo "Error: Preprocessed file not found: $(H5AD_PATH)"; \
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

# Legacy check-inputs for backward compatibility (alias to check-preproc)
check-inputs: check-preproc

# ──────────────────────────────────────────────
# Preprocessing and Exploration
# ──────────────────────────────────────────────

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
explore: check-raw
	$(PYTHON) src/pipeline/00_explore_data.py --config $(CONFIG)

# ──────────────────────────────────────────────
# Cleaning and Safety Guards
# ──────────────────────────────────────────────

# Guard function: error if PROJECT is empty or contains dangerous patterns
guard-clean:
	@if [ -z "$(PROJECT)" ] || [ "$(PROJECT)" = "None" ]; then \
		echo "Error: Cannot clean - PROJECT is empty or invalid. Check your config file."; \
		exit 1; \
	fi
	@case "$(PROJECT)" in \
		*/*|*\.\.*) \
			echo "Error: Unsafe PROJECT value: '$(PROJECT)' (contains / or ..)"; \
			exit 1; \
			;; \
	esac

# Remove all generated files for the current project
clean: guard-clean
	@echo "This will DELETE:"
	@echo "  - data/$(PROJECT)/"
	@echo "  - results/$(PROJECT)/"
	@echo "  - All __pycache__ directories"
	@echo "  - All .pyc files"
	@echo ""
	@read -p "Are you sure? [y/N] " confirm; \
	if [ "$$confirm" != "y" ] && [ "$$confirm" != "Y" ]; then \
		echo "Aborted."; \
		exit 1; \
	fi
	@echo "Cleaning all generated files for project '$(PROJECT)'..."
	rm -rf -- "$(PROCESSED)" "$(RESULTS_PROJECT)"
	find . -type d -name __pycache__ -exec rm -rf {} + 2>/dev/null || true
	find . -type f -name "*.pyc" -delete 2>/dev/null || true
	@echo "Clean complete."

# Remove only results (keep processed h5ad files)
clean-results: guard-clean
	@echo "This will DELETE:"
	@echo "  - results/$(PROJECT)/"
	@echo ""
	@read -p "Are you sure? [y/N] " confirm; \
	if [ "$$confirm" != "y" ] && [ "$$confirm" != "Y" ]; then \
		echo "Aborted."; \
		exit 1; \
	fi
	@echo "Cleaning results for project '$(PROJECT)'..."
	rm -rf -- "$(RESULTS_PROJECT)"
	@echo "Clean complete."

# ──────────────────────────────────────────────
# Help
# ──────────────────────────────────────────────
.PHONY: help setup clean clean-results all demo docker-build docker-pull explore visualize check-inputs check-raw check-preproc preprocess guard-clean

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
