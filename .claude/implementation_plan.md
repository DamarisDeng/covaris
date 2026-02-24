# Implementation Plan: Covaris Repository Restructure

**Goal**: Transform the covaris repo into a reproducible `uv`-managed pipeline runnable via `make setup && make all`.

**Constraint**: No changes to `covaris/*.py` or `docker/` — scientific logic and Docker setup preserved exactly.

## Steps

| Step | File | Description |
|------|------|-------------|
| 0 | [00_overview.md](steps/00_overview.md) | Overview, target directory structure, key constraints |
| 1 | [01_directory_and_gitignore.md](steps/01_directory_and_gitignore.md) | Create directories, .gitignore, raw_data/README.md |
| 2 | [02_pyproject_toml.md](steps/02_pyproject_toml.md) | pyproject.toml and `uv sync` |
| 3 | [03_config_files.md](steps/03_config_files.md) | pipeline.yaml.template and pipeline.demo.yaml |
| 4 | [04_pipeline_scripts.md](steps/04_pipeline_scripts.md) | 9 pipeline scripts (00-08) in src/pipeline/ |
| 5 | [05_makefile.md](steps/05_makefile.md) | Makefile with dependency chain |
| 6 | [06_demo_dataset.md](steps/06_demo_dataset.md) | Demo dataset generation |
| 7 | [07_documentation.md](steps/07_documentation.md) | README.md and docs/ |
| 8 | [08_verification.md](steps/08_verification.md) | End-to-end testing and success criteria |

## Execution Order
Steps 1-3 are independent foundation work. Step 4 (scripts) requires reading the existing covaris package and notebook first. Steps 5-7 can be done after scripts are written. Step 8 is final validation.
