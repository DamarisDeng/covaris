# Plan

## Problem statement
Restructure the covaris repository into a reproducible data science pipeline using `uv`, driven by @notebook/full_pipeline_analysis.ipynb as the source of truth for all stages, parameters, and outputs, targeting a clean `make setup && make all` run from a fresh clone.

## Proposed components

- **config/pipeline.yaml**: Single config file controlling input paths, output directories, key columns, and all parameters found in the notebook. All pipeline scripts accept `--config`.
- **src/pipeline/**: One entry point script per notebook stage, each calling existing covaris functions. The trajectory stage uses Docker via the same pattern as `trajectory.py`.
- **Makefile**: Targets `help`, `setup`, `clean`, `all`, plus one per stage. File-based dependencies. Supports demo mode via config.
- **pyproject.toml**: uv-managed environment with pinned dependencies.
- **docs/**: README with setup and run instructions. Pipeline description, how to add a new dataset, troubleshooting.

## Workplan
- [ ] Inventory all existing files: covaris package, scripts, and notebook. Based on the pipeline stages and data flow found in the notebook, propose a repo structure and workflow drawing on data science best practices — then confirm with me before proceeding.
- [ ] Reorganize into dedicated directories for raw inputs, processed data, results, notebooks, source code, docs, and refs. Use `git mv` to preserve history.
- [ ] Create `config/pipeline.yaml` with all paths and parameters extracted from the notebook.
- [ ] Create one pipeline entry point script per stage in `src/pipeline/`.
- [ ] Write the Makefile with file-based dependencies and demo mode support.
- [ ] Set up `pyproject.toml` and `uv` environment.
- [ ] Write README and docs.

## Notes / considerations
- Use `full_pipeline_analysis.ipynb` as source of truth. Derive all filenames, config keys, and output names from existing code.
- Use `uv` for environment management.
- Minimal changes to scientific logic — refactor only for reproducibility and structure.
- No hardcoded absolute paths. No `os.chdir` calls anywhere in pipeline code.
- All outputs go to a dedicated results directory.