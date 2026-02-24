# Step 3: Config Files

## Goal
Create the YAML configuration template and demo config.

## Tasks

### 3.1 Create config/pipeline.yaml.template
This is the template users copy and edit. Contains instructions and placeholders.

```yaml
# Pipeline Configuration File
# All paths relative to repository root
#
# SETUP:
# 1. Copy this file: cp config/pipeline.yaml.template config/pipeline.yaml
# 2. Fill in project_name and input paths below
# 3. Run: make explore  (to see available cell types and metadata columns)
# 4. Fill in analysis and covariate sections based on explore output
# 5. Run: make all

# Project name — used to create data/<project_name>/ and results/<project_name>/
project_name: my_project

# Input data (raw files live in raw_data/, outside of data/)
input:
  h5ad_path: raw_data/YOUR_FILE.h5ad
  metadata_path: raw_data/metadata.csv  # optional, required if covariate_adjustment is specified

# Cell type analysis
# IMPORTANT: Run `make explore` first to see available cell types and metadata columns
analysis:
  cell_type: FILL_IN                    # Value from celltype_col to subset (e.g., 'ETP', 'HSC', 'B')
  celltype_col: FILL_IN                 # Column in adata.obs containing cell type labels
  donor_id_col: FILL_IN                 # Column in adata.obs containing donor identifiers

# Covariate adjustment (optional — delete this section entirely to skip)
# Run `make explore` to see available metadata columns before setting these
covariate_adjustment:
  covariates:                           # Columns from metadata_path to adjust for
    - FILL_IN
  categorical_covariates:               # Explicitly mark as categorical (auto-inferred if empty)
    - FILL_IN

# Genes to visualize on trajectory plot
visualization:
  genes_to_plot: []                     # Specific gene names to plot; if empty, uses top N from ranking
  n_genes_to_plot: 6                    # Fallback: plot top N ranked genes (used when genes_to_plot is empty)
```

### 3.2 Create config/pipeline.demo.yaml
Pre-filled config for the demo dataset. No user editing needed.

```yaml
# Demo Pipeline Configuration
# Pre-configured for the included demo dataset
# Run with: make demo

project_name: demo

input:
  h5ad_path: data/demo/demo_10donors_500genes.h5ad
  metadata_path: data/demo/demo_metadata.csv

analysis:
  cell_type: ETP
  celltype_col: predicted_labels_coarse
  donor_id_col: donor_id

visualization:
  genes_to_plot: []
  n_genes_to_plot: 3
```

## Design Notes
- **Only user-facing parameters** are exposed. Internal algorithm defaults (SVD oversampling, KL divergence bins, smoothing priors, etc.) stay hardcoded in the covaris package.
- **Output paths** are derived automatically: `data/<project_name>/` and `results/<project_name>/`
- **Covariate adjustment** is optional — omitting the section entirely skips step 04.

## Verification
```bash
ls config/pipeline.yaml.template   # template exists
ls config/pipeline.demo.yaml       # demo config exists
python -c "import yaml; yaml.safe_load(open('config/pipeline.demo.yaml')); print('Valid YAML')"
```
