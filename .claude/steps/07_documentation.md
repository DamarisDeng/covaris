# Step 7: Documentation

## Goal
Write README.md and docs/ files so a new user can run the pipeline from scratch.

## Files to Create

### 7.1 README.md (Quick Start)
Top-level quick start guide covering:
- What covaris does (1-2 sentences)
- Quick start: `make setup` → place data → `make explore` → edit config → `make all`
- Demo mode: `make demo`
- View results: `ls results/<project_name>/`
- Links to detailed docs
- Requirements: Python 3.9+, Docker, 16GB+ RAM

### 7.2 docs/PIPELINE.md
Detailed pipeline stage documentation:
- Overview of the 8 stages with scientific descriptions
- For each stage: what it does, inputs, outputs, relevant config keys
- Algorithm overview (shape conformity, KL divergence) — reference existing covaris docstrings
- Output file format descriptions

### 7.3 docs/ADDING_DATASETS.md
Guide for analyzing new datasets:
- How to prepare h5ad files (required `.obs` columns)
- Step-by-step: copy template config, set `project_name`, run `make explore`, fill in config
- Running multi-celltype analyses (one `project_name` per cell type)
- Using `CONFIG=` override for custom configs

### 7.4 docs/TROUBLESHOOTING.md
Common issues and solutions:
- Docker not available → skip trajectory step or build image
- Memory issues → use demo mode or subset donors
- Missing dependencies → `uv sync`
- Path errors → check config paths are relative to repo root
- "No module named covaris" → ensure `uv sync` was run
- Stage N failed → check inputs exist, look at error message

## Notes
- Keep docs concise and practical — users should be able to follow step-by-step
- Reference actual file paths and make commands
- Don't duplicate information across docs — link between them

## Verification
```bash
ls README.md docs/PIPELINE.md docs/ADDING_DATASETS.md docs/TROUBLESHOOTING.md
# All files exist
```
