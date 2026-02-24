# Workflow: New h5ad File → Sample Similarity → KL Divergence Gene Detection

## Context

This document outlines the standard workflow for processing a new h5ad file through the covaris pipeline: computing between-sample similarity using the shape conformity measure, then running KL divergence analysis to identify genes that vary along the population structure.

## Prerequisites

```bash
conda activate covaris
```

## Workflow Overview

```
┌─────────────────┐    ┌──────────────────┐    ┌─────────────────────┐
│  New h5ad file  │ -> │ Pairwise         │ -> │ Covariate-Adjusted  │
│  (cell-level)   │    │ Similarity (S)   │    │ Similarity          │
└─────────────────┘    └──────────────────┘    └─────────────────────┘
                                                        │
                                                        v
┌─────────────────┐    ┌──────────────────┐    ┌─────────────────────┐
│  Ranked Genes   │ <- │ KL Divergence    │ <- │ Donor-level AnnData │
│  (results)      │    │ Gene Detection   │    │                     │
└─────────────────┘    └──────────────────┘    └─────────────────────┘
```

## Step-by-Step Procedure

### Step 1: Load and Subset Data

```python
import scanpy as sc
import pandas as pd
import covaris

# Load cell-level data
adata = sc.read_h5ad('path/to/your/data.h5ad')

# Subset to cell type of interest
celltype = 'YourCellType'
celltype_adata = adata[adata.obs['predicted_labels_coarse'] == celltype]
```

**Requirements for h5ad file:**

- Must have `donor_id` column in `.obs`
- Must have cell type labels (e.g., `predicted_labels_coarse`)
- Expression should be normalized and log-transformed

---

### Step 2: Compute Pairwise Similarity (if not pre-computed)

The **shape conformity measure** computes rotation-invariant similarity between donor samples.

```python
from itertools import combinations
from tqdm import tqdm

# Get unique donor IDs
donor_ids = celltype_adata.obs['donor_id'].unique()

# Compute all pairwise similarities
results = []
for donor1, donor2 in tqdm(combinations(donor_ids, 2)):
    adata1 = celltype_adata[celltype_adata.obs['donor_id'] == donor1]
    adata2 = celltype_adata[celltype_adata.obs['donor_id'] == donor2]

    similarity = covaris.shape_conformity_measure(adata1, adata2, r=30)

    results.append({
        'donor1': donor1,
        'donor2': donor2,
        's': similarity
    })

# Convert to DataFrame and save
similarity_df = pd.DataFrame(results)
similarity_df.to_csv(f'results/celltype/{celltype}_measures.csv', index=False)
```

**Key parameters for `shape_conformity_measure()`:**

- `adata1`, `adata2`: Two AnnData objects (same genes)
- `r`: Number of singular values (default=30)
- `n_oversamples`: Oversampling for randomized SVD (default=15)
- `n_iter`: Power iterations (default=5)
- `rs`: Random state (default=0)

---

### Step 3: (Optional) Adjust for Covariates

Remove confounding effects of Age, Weight, Height, Sex, etc.

```python
# Convert pairwise measures to symmetric matrix
S = covaris.measure2matrix(similarity_df, key='donor')

# Load metadata
metadata = pd.read_csv('data/sample_data/X_not_coded.csv')
metadata_agg = covaris.aggregate_metadata(metadata, sample_col='Donor')

# Adjust for covariates
S_adjusted, summary = covaris.adjust_similarity(
    S,
    metadata_agg,
    sample_col='Donor'
)

# Save adjusted matrix
S_adjusted.to_csv(f'results/celltype/{celltype}_measures_adjusted.csv')
```

---

### Step 4: Create Donor-Level AnnData

**CRITICAL**: Always use `initialize_donor_adata()` for donor-level analysis.

```python
# Load adjusted similarity matrix (or use unadjusted S from Step 2)
S = pd.read_csv(f'results/celltype/{celltype}_measures_adjusted.csv', index_col=0)

# Create donor-level AnnData
donor_adata = covaris.initialize_donor_adata(
    celltype_adata,  # Cell-level data
    S,               # Similarity matrix
    celltype         # Cell type name
)
```

**Result structure:**

- `donor_adata.X`: Aggregated expression (mean per donor)
- `donor_adata.obsp['covaris']`: Similarity matrix
- `donor_adata.obsm['X_covaris_pca']`: PCA embedding for visualization
- `donor_adata.uns['raw_expression']`: Raw cell-level DataFrame with donor_id

---

### Step 5: Run KL Divergence Gene Detection

**Main entry point:** `covaris.rank_genes_by_correlation()`

```python
# Rank all genes (or specify a subset)
results = covaris.rank_genes_by_correlation(
    celltype_adata,      # Cell-level AnnData
    S,                   # Similarity matrix (from Step 3)
    donor_id_col='donor_id',
    alpha=0.5,           # Jeffreys prior for smoothing
    n_positive_bins=9,   # Bins for positive expression
    zero_bin=True,       # Separate bin for zeros
    show_progress=True
)

# Results sorted by correlation (most negative = genes that follow similarity structure)
results.head()
```

**Output columns:**

- `gene`: Gene name
- `correlation`: Pearson correlation between gene dissimilarity and sample similarity
- `n_valid_pairs`: Number of valid donor pairs used

**Interpretation:**

- **Negative correlation**: Gene distribution varies along the population structure (gene expression differs between similar samples)
- **Positive correlation**: Gene expression is conserved across the structure
- **Near zero**: Gene unrelated to the main variation

---

### Step 6: Save and Visualize Results

```python
# Save ranked genes
results.to_csv(f'results/distribution/gene_dict_{celltype}.csv', index=False)

# Save top genes as JSON (for compatibility)
import json
top_genes = results.head(100)['gene'].tolist()
with open(f'results/distribution/gene_dict_{celltype}.json', 'w') as f:
    json.dump(top_genes, f)

# Visualize gene expression on trajectory
sc.pl.embedding(donor_adata, basis='X_covaris_pca', color=['SPINK2', 'TMSB4X'])

# Access raw expression for distribution plots
raw_df = donor_adata.uns['raw_expression']
```

---

## Key Functions Reference

### Covaris Package Functions

| Function                      | File                                | Purpose                                                   |
| ----------------------------- | ----------------------------------- | --------------------------------------------------------- |
| `shape_conformity_measure()`  | `covaris/calculate_metrics.py:87`   | Compute rotation-invariant similarity between two samples |
| `initialize_donor_adata()`    | `covaris/organize_data.py:14`       | Create donor-level AnnData from cell-level data           |
| `measure2matrix()`            | `covaris/organize_data.py:1`        | Convert pairwise measures to symmetric matrix             |
| `adjust_similarity()`         | `covaris/regress_covariates.py:310` | Remove covariate effects from similarity                  |
| `rank_genes_by_correlation()` | `covaris/feature_detection.py:486`  | Main KL divergence gene ranking function                  |

### Feature Detection Functions

| Function                              | Purpose                                     |
| ------------------------------------- | ------------------------------------------- |
| `construct_expression_bins()`         | Create zero bin + log-scale bins            |
| `build_histogram()`                   | Build histogram from expression values      |
| `smooth_histogram()`                  | Apply Dirichlet prior (alpha) smoothing     |
| `symmetric_kl_divergence()`           | Compute symmetric KL divergence             |
| `compute_gene_dissimilarity_matrix()` | Build gene-specific dissimilarity matrix Dg |
| `compute_gene_correlation()`          | Correlate Dg with sample similarity S       |

---

## Complete Example Script

```python
#!/usr/bin/env python3
"""Process new h5ad file through covaris pipeline."""

import scanpy as sc
import pandas as pd
import covaris
from itertools import combinations
from tqdm import tqdm

# 1. Load data
adata = sc.read_h5ad('data/new_dataset.h5ad')
celltype = 'T cells'
celltype_adata = adata[adata.obs['celltype'] == celltype]

# 2. Compute pairwise similarity
donor_ids = celltype_adata.obs['donor_id'].unique()
results = []
for d1, d2 in tqdm(combinations(donor_ids, 2)):
    s = covaris.shape_conformity_measure(
        celltype_adata[celltype_adata.obs['donor_id'] == d1],
        celltype_adata[celltype_adata.obs['donor_id'] == d2]
    )
    results.append({'donor1': d1, 'donor2': d2, 's': s})

similarity_df = pd.DataFrame(results)
S = covaris.measure2matrix(similarity_df, key='donor')

# 3. Create donor-level AnnData
donor_adata = covaris.initialize_donor_adata(celltype_adata, S, celltype)

# 4. Run KL divergence gene detection
gene_results = covaris.rank_genes_by_correlation(
    celltype_adata, S, donor_id_col='donor_id', show_progress=True
)

# 5. Save results
gene_results.to_csv(f'results/{celltype}_genes.csv', index=False)
print(f"Top genes: {gene_results.head(10)['gene'].tolist()}")
```

---

## Verification

After running the workflow:

1. **Check similarity matrix:**

   ```python
   print(f"Matrix shape: {S.shape}")
   print(f"Diagonal = 1: {np.allclose(np.diag(S), 1)}")
   print(f"Symmetric: {np.allclose(S, S.T)}")
   ```

2. **Check donor_adata structure:**

   ```python
   print(f"Donors: {donor_adata.n_obs}")
   print(f"Genes: {donor_adata.n_vars}")
   print(f"PCA embedding: {donor_adata.obsm['X_covaris_pca'].shape}")
   ```

3. **Visualize PCA embedding:**

   ```python
   sc.pl.embedding(donor_adata, basis='X_covaris_pca', color=['celltype'])
   ```

4. **Check gene correlations:**

   ```python
   plt.hist(gene_results['correlation'].dropna(), bins=30)
   plt.xlabel('Correlation with Sample Similarity')
   ```

---

## Notes

- The **shape conformity measure** is rotation-invariant and robust to batch effects
- **KL divergence** uses zero bin + log-scale bins for single-cell zero-inflation
- **Alpha=0.5** (Jeffreys prior) provides weaker, more principled smoothing than Laplace prior
- Always use the **two-level AnnData structure** via `initialize_donor_adata()`
- Covariate adjustment is recommended when metadata is available