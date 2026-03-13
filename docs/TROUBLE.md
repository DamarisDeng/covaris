# Troubleshooting

## Preprocessing Issues

### "preprocess.raw_h5ad_path not specified"

The config is missing the preprocessing section. Add to `pipeline.yaml`:

```yaml
preprocess:
  raw_h5ad_path: raw_data/my_data_raw.h5ad
  n_hvg: 2000
```

### "Raw h5ad not found"

Check that:
1. File path is relative to repository root (not absolute path)
2. File exists in `raw_data/` directory
3. You're running `make` from the repository root

```bash
# Correct (relative to repo root)
preprocess:
  raw_h5ad_path: raw_data/my_data.h5ad

# Wrong (absolute path)
preprocess:
  raw_h5ad_path: /Users/name/Downloads/my_data.h5ad
```

### Preprocessing is slow

Preprocessing time depends on cell count:
- 10K cells: ~1-2 minutes
- 100K cells: ~5-10 minutes
- 500K+ cells: may take 30+ minutes

For large datasets, consider preprocessing externally (e.g., Cell Ranger) and use Option B (already preprocessed data).

---

## "No module named covaris"

The virtual environment is not active or dependencies were not installed.

```bash
uv sync
uv run python -c "import covaris; print('OK')"
```

If using `make`, the Makefile calls `uv run python` automatically, so this should not occur via `make`.

---

## "Docker image 'morphogam-trajectory:latest' not found"

Stage 7 requires the MorphoGAM Docker image.

```bash
make docker-build
# or directly:
docker build -f docker/Dockerfile.morphogam -t morphogam-trajectory:latest .
```

If you don't need trajectory fitting, you can stop after Stage 6 and run Stage 8 manually — it will skip the trajectory overlay and still produce a gene expression plot.

---

## Stage N failed — check inputs exist

Each stage reads the output of previous stages. If Stage N fails, verify that Stage N−1 completed successfully:

```bash
ls -lh data/<project>/                # check subset and donor h5ad files
ls -lh results/<project>/<celltype>/  # check CSV files
```

Re-run only the failed stage:

```bash
uv run python src/pipeline/04_adjust_covariates.py --config config/pipeline.yaml
```

---

## Memory errors

Typical causes and fixes:

| Cause                          | Fix                                                   |
| ------------------------------ | ----------------------------------------------------- |
| Large h5ad loaded fully        | Ensure your machine has ≥16 GB RAM                    |
| Many donors × cells in Stage 2 | Run `make demo` first to verify the pipeline works    |
| Stage 6 on all genes           | 3,000 genes × 74 donors uses ~2 GB; scale accordingly |

For quick testing on a subset, try `make demo` (10 donors, 500 genes, ~5 minutes).

---

## Paths not found / FileNotFoundError

All paths in `pipeline.yaml` must be **relative to the repository root**, not to your home directory or another location.

```yaml
# Correct
input:
  h5ad_path: raw_data/my_data.h5ad

# Wrong
input:
  h5ad_path: /Users/name/Downloads/my_data.h5ad
```

Always run `make` from the repository root:

```bash
cd /path/to/covaris_repo
make all
```

---

## "No cells found for cell_type=..."

The `cell_type` value in your config does not match any value in `celltype_col`. Run:

```bash
make explore
```

and copy the exact string (including spaces and capitalisation) from the output.

---

## CELLTYPE or PROJECT variables are empty in Makefile

The Makefile evaluates `CONFIG` at parse time. If `config/pipeline.yaml` does not exist:

```bash
cp config/pipeline.yaml.template config/pipeline.yaml
# fill in the required fields, then:
make all
```

**Note:** `.makevars.*` files are auto-generated from your YAML config — do not edit them manually. They are regenerated whenever the config changes.

---

## Git: demo h5ad is not tracked

Check your `.gitignore` — the exceptions `!data/demo/` and `!data/demo/*.h5ad` must be present:

```bash
grep -n "demo" .gitignore
```

If missing, the file was committed to `.gitignore` without the exceptions. The correct entries are already in the repository's `.gitignore`.