# Adding a New Dataset

## h5ad Requirements

Your `.h5ad` file must have two columns in `adata.obs`:

| Column | Description | Example |
|--------|-------------|---------|
| cell type | Categorical label per cell | `predicted_labels_coarse` |
| donor ID | Unique identifier per donor/sample | `donor_id` |

The column names can be anything — you specify them in `pipeline.yaml`.

Minimum recommended donors: **≥10** (pairwise similarity requires multiple donors for meaningful analysis).

## Step-by-Step Setup

### 1. Place files in `raw_data/`

```bash
cp /path/to/your_data.h5ad raw_data/
cp /path/to/metadata.csv  raw_data/   # optional, needed for covariate adjustment
```

### 2. Copy the config template

```bash
cp config/pipeline.yaml.template config/pipeline.yaml
```

### 3. Set `project_name` and input paths

Edit `config/pipeline.yaml`:
```yaml
project_name: my_study   # used for data/my_study/ and results/my_study/

input:
  h5ad_path: raw_data/your_data.h5ad
  metadata_path: raw_data/metadata.csv
```

### 4. Inspect the data

```bash
make explore
```

This prints all `obs` columns with their types and unique values. Look for:
- **Cell type column** — an object-dtype column with multiple cell type names
- **Donor ID column** — a column with one ID per donor

### 5. Fill in the analysis section

```yaml
analysis:
  cell_type: B cells                  # exact value from the cell type column
  celltype_col: predicted_labels      # column name from make explore output
  donor_id_col: sample_id             # column name from make explore output
```

### 6. (Optional) Configure covariate adjustment

If you have metadata with confounders to regress out:
```yaml
covariate_adjustment:
  sample_col: donor_id    # column in metadata.csv matching donor IDs in h5ad
  covariates:
    - age
    - BMI
  categorical_covariates:
    - sex
    - batch
```

**To skip covariate adjustment entirely**, delete the `covariate_adjustment` section.

### 7. Run the pipeline

```bash
make all
```

Results land in `results/<project_name>/`.

---

## Analyzing Multiple Cell Types

Each cell type gets its own `project_name` and separate config:

```bash
cp config/pipeline.yaml.template config/pipeline_ETP.yaml
cp config/pipeline.yaml.template config/pipeline_HSC.yaml
# edit each file with the same input paths but different cell_type and project_name
make CONFIG=config/pipeline_ETP.yaml all
make CONFIG=config/pipeline_HSC.yaml all
```

Results:
```
results/
  ETP_study/
  HSC_study/
```

---

## Notes on Large Datasets

Stage 2 (pairwise similarity) is the most compute-intensive step. For datasets with many donors:
- It supports **resumability** — safe to interrupt with Ctrl-C and re-run `make all`
- Progress is saved after each donor pair
- Typically 10–60 seconds per donor pair depending on cell count

For datasets where Stage 6 (gene ranking) is slow, the computation scales as O(genes × donors²). With 3,000 genes and 74 donors it takes ~5 minutes.
