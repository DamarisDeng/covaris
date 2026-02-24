# Step 0: Overview & Constraints

## Problem
The covaris repository has a working Python package but no reproducible pipeline infrastructure. The analysis workflow exists only as a Jupyter notebook with hardcoded paths.

## Solution
Create a `uv`-managed pipeline with YAML configuration, Makefile orchestration, modular pipeline scripts, proper data directories, demo dataset, and documentation.

## Target Directory Structure
```
covaris_repo/
├── raw_data/                         # User-provided input files (gitignored)
├── data/
│   ├── <project_name>/               # Intermediate pipeline outputs (gitignored)
│   └── demo/                         # Small demo dataset (committed)
├── results/<project_name>/           # All pipeline outputs (gitignored)
├── notebooks/                        # Existing notebooks (keep as reference)
├── src/pipeline/                     # Pipeline entry point scripts (00-08)
├── config/                           # YAML configs (template + demo)
├── docker/                           # Existing Docker setup (DO NOT MODIFY)
├── docs/                             # Documentation
├── covaris/                          # Existing package (DO NOT MODIFY)
├── .gitignore
├── pyproject.toml
├── Makefile
└── README.md
```

## Key Constraints
- **No changes** to `covaris/*.py` or `docker/` — scientific logic and Docker setup preserved exactly
- **No hardcoded paths** — all paths derived from config (`project_name` + cell type)
- **No `os.chdir()`** — all scripts preserve working directory
- **Minimal config surface** — only user-facing parameters; algorithm internals use package defaults
- **Project isolation** — each `project_name` gets own `data/` and `results/` subfolder

## Implementation Steps (in order)
1. [Step 1: Directory structure, .gitignore, raw_data/README.md](01_directory_and_gitignore.md)
2. [Step 2: pyproject.toml and uv setup](02_pyproject_toml.md)
3. [Step 3: Config files (template + demo)](03_config_files.md)
4. [Step 4: Pipeline scripts 00-08](04_pipeline_scripts.md)
5. [Step 5: Makefile](05_makefile.md)
6. [Step 6: Demo dataset generation](06_demo_dataset.md)
7. [Step 7: Documentation (README, docs/)](07_documentation.md)
8. [Step 8: Verification & testing](08_verification.md)
