# Step 1: Directory Structure, .gitignore, raw_data/README.md

## Goal
Create the directory skeleton and configure git to ignore generated files.

## Tasks

### 1.1 Create directories
```bash
mkdir -p raw_data
mkdir -p data/demo
mkdir -p results
mkdir -p src/pipeline
mkdir -p config
mkdir -p docs
```

### 1.2 Add .gitkeep files
```bash
touch raw_data/.gitkeep
touch results/.gitkeep
touch src/pipeline/__init__.py  # empty, makes it importable if needed
```

### 1.3 Create raw_data/README.md
Instruct users where to place their input files:
```markdown
# Raw Data Directory

Place your input files here before running the pipeline.

## Required Files
- **h5ad file**: Annotated AnnData object (e.g., `bmtl_500247x3000_annotated.h5ad`)
  - Must contain `.obs` columns for cell type labels and donor IDs

## Optional Files
- **metadata.csv**: Donor-level metadata for covariate adjustment
  - Must contain a column matching `donor_id_col` from your config
  - Include columns for covariates you want to adjust (e.g., age, sex, batch)

## Notes
- This directory is gitignored — files here won't be committed
- Update paths in `config/pipeline.yaml` to point to your files
- Run `make explore` to inspect your data structure before configuring the pipeline
```

### 1.4 Update .gitignore
Add these patterns (preserve any existing entries):
```gitignore
# Pipeline data (per-project intermediates)
data/*/
!data/demo/

# Pipeline results
results/*/

# Raw data (user-provided)
raw_data/*
!raw_data/.gitkeep
!raw_data/README.md

# Large data files
*.h5ad
!data/demo/*.h5ad

# Python
__pycache__/
*.pyc
*.egg-info/
.eggs/
dist/
build/

# uv
.venv/

# IDE
.vscode/
.idea/

# OS
.DS_Store
```

## Verification
```bash
ls -la raw_data/          # .gitkeep and README.md
ls -la data/demo/         # exists
ls -la src/pipeline/      # exists
ls -la config/            # exists
ls -la docs/              # exists
```
