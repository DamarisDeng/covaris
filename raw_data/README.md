# Raw Data Directory

Place your input files here before running the pipeline.

## Required Files
- **h5ad file**: Annotated AnnData object (e.g., `bmtl_500247x3000_annotated.h5ad`)
  - Must contain `.obs` columns for cell type labels and donor IDs

## Optional Files
- **metadata.csv**: Donor-level metadata for covariate adjustment
  - Must contain a column matching `donor_id_col` from your config
  - Include columns for covariates you want to adjust (e.g., age, sex, batch)

## Notes
- This directory is gitignored — files here won't be committed
- Update paths in `config/pipeline.yaml` to point to your files
- Run `make explore` to inspect your data structure before configuring the pipeline
