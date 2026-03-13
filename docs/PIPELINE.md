# Pipeline Stages

The covaris pipeline runs 8 sequential stages, each implemented as a standalone script in `src/pipeline/`.
All stages are driven by a single YAML config file (see `config/pipeline.yaml.template`).

```
config/pipeline.yaml
    │
    ▼
[01] data/{project}/{ct}_subset.h5ad
    │
    ▼
[02] results/{project}/{ct}/{ct}_measures.csv
    │
    ▼
[03] results/{project}/{ct}/{ct}_matrix.csv
    │
    ▼
[04] results/{project}/{ct}/{ct}_adjusted.csv ────────────────┐
    │                                                           │
    ▼                                                           │
[05] data/{project}/{ct}_donor.h5ad ───────────────┐           │
    │                                               │           │
    ▼                                               ▼           ▼
[07] results/{project}/{ct}/{ct}_trajectory.csv   [06] gene_correlations.csv
    │                                               │
    └──────────────────────┬────────────────────────┘
                           ▼
               [08] {ct}_top_genes_trajectory.png
```

---

## Stage 0 — Explore Data (`00_explore_data.py`)

**Purpose:** Print h5ad structure to help fill in `pipeline.yaml`.

Prints all `obs` columns with dtypes, guesses which column holds cell types and which holds donor IDs, and lists unique cell type values with counts.

**No files written.**  Run before configuring:
```bash
make explore
```

---

## Stage 1 — Load and Subset (`01_load_and_subset.py`)

**Purpose:** Load the full h5ad and subset to one cell type.

**Input:** `config.input.h5ad_path`
**Output:** `data/{project}/{celltype}_subset.h5ad`
**Config keys:** `analysis.cell_type`, `analysis.celltype_col`, `analysis.donor_id_col`

The subset is a copy of the original AnnData filtered to cells where `obs[celltype_col] == cell_type`. If the donor column has a name other than `donor_id`, it is renamed to `donor_id` (required by covaris internals).

---

## Stage 2 — Compute Similarity (`02_compute_similarity.py`)

**Purpose:** Compute pairwise shape conformity between all donor pairs.

**Input:** `data/{project}/{celltype}_subset.h5ad`
**Output:** `results/{project}/{celltype}/{celltype}_measures.csv` (columns: `donor1`, `donor2`, `s`)
**Config keys:** `analysis.cell_type`

**Algorithm:** For each unordered donor pair $(i, j)$, the shape conformity measure computes how well the top-$r$ gene expression subspaces of donor $i$ and donor $j$ align:

$$S(i,j) = \frac{\sum_{k=1}^r \sigma_k^2}{\sum_{k=1}^r \lambda_k^{(i)} \lambda_k^{(j)}}$$

where $\sigma_k$ are singular values of the cross-covariance matrix and $\lambda_k$ are eigenvalues of each donor's sample covariance matrix. Uses randomized SVD for speed ($r = 30$).

**Resumability:** If the output file already exists, previously computed pairs are skipped. Safe to interrupt and restart.

---

## Stage 3 — Symmetrize Matrix (`03_symmetrize_matrix.py`)

**Purpose:** Convert the long-format pairwise CSV to a square symmetric matrix.

**Input:** `results/{project}/{celltype}/{celltype}_measures.csv`
**Output:** `results/{project}/{celltype}/{celltype}_matrix.csv` (N×N donor-by-donor matrix, diagonal = 1)

---

## Stage 4 — Adjust Covariates (`04_adjust_covariates.py`)

**Purpose:** Remove the influence of known confounders (age, sex, batch, etc.) from the similarity matrix.

**Input:** `results/{project}/{celltype}/{celltype}_matrix.csv`, `config.input.metadata_path`
**Output:** `results/{project}/{celltype}/{celltype}_adjusted.csv`
**Config keys:** `covariate_adjustment.covariates`, `covariate_adjustment.categorical_covariates`, `covariate_adjustment.sample_col`

**If the `covariate_adjustment` section is absent from the config, this stage is skipped** and the matrix is copied unchanged so downstream stages have a consistent input.

**Algorithm:** For each donor pair $(i,j)$, constructs a covariate difference vector $Z_{ij}$:
- Continuous covariates: $|x_i - x_j|$
- Categorical covariates: $\mathbf{1}[x_i \neq x_j]$

Fits $S_{ij} = \alpha + \beta^\top Z_{ij} + \varepsilon_{ij}$ and uses the residuals as the adjusted similarity.

---

## Stage 5 — Create Donor AnnData (`05_create_donor_adata.py`)

**Purpose:** Aggregate cell-level data to a donor-level AnnData.

**Input:** `data/{project}/{celltype}_subset.h5ad`, `results/{project}/{celltype}/{celltype}_adjusted.csv`
**Output:** `data/{project}/{celltype}_donor.h5ad`

The donor AnnData stores:
- `.X` — per-donor mean expression across cells
- `.obsp['covaris']` — the adjusted similarity matrix
- `.obsm['X_covaris_pca']` — PCA of the similarity matrix (used for trajectory and visualization)

---

## Stage 6 — Rank Genes (`06_rank_genes.py`)

**Purpose:** Rank all genes by how strongly their expression distributions vary with donor similarity.

**Input:** `data/{project}/{celltype}_subset.h5ad`, `results/{project}/{celltype}/{celltype}_adjusted.csv`
**Output:**
- `results/{project}/{celltype}/{celltype}_gene_correlations.csv` (columns: `gene`, `correlation`, `n_valid_pairs`)
- `results/{project}/{celltype}/gene_dict_{celltype}.json` (top 100 gene names)

**Algorithm:** For each gene $g$:
1. Construct a donor-by-donor dissimilarity matrix $D_g$ using symmetric KL divergence between per-donor expression histograms. Histograms use a zero bin (for dropout) plus log-spaced positive bins, with Jeffreys prior smoothing ($\alpha = 0.5$).
2. Compute $\rho_g = \text{corr}(\text{vec}(D_g),\, \text{vec}(S))$ where $S$ is the similarity matrix.
3. Rank genes by $\rho_g$ ascending (most negative = strongest alignment with population structure).

---

## Stage 7 — Fit Trajectory (`07_fit_trajectory.py`)

**Purpose:** Fit a principal curve through the donor PCA embedding using MorphoGAM.

**Input:** `data/{project}/{celltype}_donor.h5ad`
**Output:** `results/{project}/{celltype}/{celltype}_trajectory.csv` (columns: `donor_id`, `trajectory_score`)
**Requires:** Docker with `morphogam-trajectory:latest` image (`make docker-build`)

Extracts PC1/PC2 from `.obsm['X_covaris_pca']`, passes them to MorphoGAM via Docker, and returns normalized trajectory scores in $[0, 1]$.

---

## Stage 8 — Visualize Genes (`08_visualize_genes.py`)

**Purpose:** Plot top genes colored on the donor trajectory embedding.

**Input:** `data/{project}/{celltype}_donor.h5ad`, gene correlations, trajectory
**Output:** `results/{project}/{celltype}/{celltype}_top_genes_trajectory.png`
**Config keys:** `visualization.genes_to_plot`, `visualization.n_genes_to_plot`

Each subplot shows donor PCA positions colored by per-donor mean expression of one gene. If a trajectory CSV exists, the trajectory score is shown as the first panel. If `genes_to_plot` is non-empty in config, those specific genes are plotted; otherwise the top `n_genes_to_plot` from Stage 6 are used.
