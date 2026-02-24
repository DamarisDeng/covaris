# Step 8: Verification & Testing

## Goal
Verify the full setup works end-to-end.

## Checks

### 8.1 Environment Setup
```bash
uv --version                          # uv is installed
uv sync                               # dependencies resolve
uv run python -c "import covaris"     # package importable
docker images | grep morphogam        # Docker image exists (after make docker-build)
```

### 8.2 File Structure
```bash
tree -L 2 -d                          # Verify directory layout
ls raw_data/.gitkeep raw_data/README.md
ls config/pipeline.yaml.template config/pipeline.demo.yaml
ls src/pipeline/*.py | wc -l          # Should be 9 (00-08)
ls data/demo/*.h5ad                   # Demo dataset committed
ls docs/*.md                          # Documentation exists
```

### 8.3 Demo Mode
```bash
make demo                             # Should complete in ~5 minutes
ls results/demo/                      # Should contain outputs
# Expected files:
#   ETP_measures.csv
#   ETP_matrix.csv
#   ETP_adjusted.csv (or copy of matrix if no covariates)
#   ETP_gene_correlations.csv
#   gene_dict_ETP.json
#   ETP_trajectory.csv
#   ETP_top_genes_trajectory.png
```

### 8.4 Full Pipeline (if data available)
```bash
cp /path/to/data.h5ad raw_data/bmtl_500247x3000_annotated.h5ad
cp config/pipeline.yaml.template config/pipeline.yaml
# Edit config/pipeline.yaml with correct values
make explore                          # Should print data summary
make all                              # Should complete in ~30-60 min
ls results/etp_analysis/              # All outputs present
```

### 8.5 Reproducibility
```bash
make clean                            # Remove outputs
make demo                             # Re-run
# Results should be identical to first run (fixed random seeds)
```

### 8.6 Config Customization
```bash
make all CONFIG=config/pipeline.demo.yaml   # Same as make demo
# Custom config creates results in its own project folder
```

## Success Criteria
1. Fresh clone → `make setup && make demo` completes successfully
2. All outputs in `results/<project_name>/`, no files in `notebooks/` or `covaris/`
3. No absolute paths anywhere in config or scripts
4. Demo mode runs in <10 minutes
5. `covaris/` package unchanged
6. Makefile correctly tracks dependencies (re-run only needed stages)
7. Documentation sufficient for a new user
