# Step 6: Demo Dataset Generation

## Goal
Create a small demo dataset that can be committed to git (<10MB) and allows `make demo` to complete in ~5 minutes.

## Tasks

### 6.1 Create a demo generation script
Write a one-off script (not part of the pipeline) to subset the full dataset:

```python
# scripts/create_demo_dataset.py (utility, not a pipeline step)
"""
Create a small demo dataset from the full h5ad file.
Subsets to 10 donors and 500 genes for the ETP cell type.

Usage:
    python scripts/create_demo_dataset.py \
        --input raw_data/bmtl_500247x3000_annotated.h5ad \
        --metadata raw_data/metadata.csv \
        --output-dir data/demo
"""
```

**Logic**:
1. Load full h5ad
2. Subset to ETP cells
3. Pick 10 random donors (fixed seed for reproducibility)
4. Pick 500 highly variable genes
5. Save as `data/demo/demo_10donors_500genes.h5ad`
6. Subset metadata to matching donors → `data/demo/demo_metadata.csv`

### 6.2 Target size
- h5ad: ~5-8MB (10 donors × 500 genes)
- metadata.csv: <1KB

### 6.3 Git handling
- `data/demo/` is committed (not gitignored)
- `.gitignore` has `!data/demo/` exception and `!data/demo/*.h5ad` exception

## Notes
- This script requires the full dataset to run — it's a one-time operation
- The demo h5ad and metadata are committed so `make demo` works from a fresh clone
- If full data isn't available yet, create a synthetic demo dataset with the right structure

## Verification
```bash
python -c "import scanpy as sc; d = sc.read_h5ad('data/demo/demo_10donors_500genes.h5ad'); print(d.shape)"
# Should print something like (cells_count, 500)
ls -lh data/demo/demo_10donors_500genes.h5ad  # Should be < 10MB
```
