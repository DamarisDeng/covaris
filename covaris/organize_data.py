def measure2matrix(metrics, key='donor'):
    key1 = f'{key}1'
    key2 = f'{key}2'
    all_donors = sorted(set(metrics[key1]).union(metrics[key2]))
    s_column = 's' if 's' in metrics.columns else 'S'
    s_matrix = metrics.pivot(index=key1, columns=key2, values=s_column)
    s_matrix = s_matrix.reindex(index=all_donors, columns=all_donors)
    s_matrix = s_matrix.combine_first(s_matrix.T)
    s_matrix.fillna(1, inplace=True)
    return s_matrix


# Corrected version that handles donor info properly
def initialize_donor_adata(adata, S, celltype):
    from anndata import AnnData
    import pandas as pd

    donor_adata = AnnData(X=None, obs=pd.DataFrame(index=S.index), var=pd.DataFrame(index=adata.var.index))
    donor_adata.obs['celltype'] = celltype
    aggregate_all_genes(donor_adata, cell_adata=adata, agg_func='mean')
    
    # Store raw expression WITH proper donor mapping for future use
    raw_df = adata.to_df()
    raw_df['donor_id'] = adata.obs['donor_id'].values
    donor_adata.uns['raw_expression'] = raw_df
    
    donor_adata.obsp['covaris'] = S

    from sklearn.decomposition import PCA
    donor_adata.obsm['X_covaris_pca'] = PCA().fit_transform(donor_adata.obsp['covaris'])
    return donor_adata

def aggregate_all_genes(
    donor_adata,
    cell_adata = None,
    agg_func = 'mean'
):
    """
    Aggregates every gene in cell_adata across cells **per donor** 
    and stores the result as donor_adata.X (shape n_donors × n_genes),
    with donor_adata.var_names matching cell_adata.var_names.
    """
    if cell_adata is not None:
        # Use cell_adata directly
        df = cell_adata.to_df()  # cells × genes
        df['donor_id'] = cell_adata.obs['donor_id'].values
    elif 'raw_expression' in donor_adata.uns.keys():
        # Use stored raw expression (should already have donor_id column)
        df = donor_adata.uns['raw_expression'].copy()
    else:
        raise ValueError("Either provide cell_adata or ensure 'raw_expression' is in donor_adata.uns.")
    
    # group and aggregate (exclude donor_id from aggregation)
    gene_columns = [col for col in df.columns if col != 'donor_id']
    grouped = getattr(df.groupby('donor_id')[gene_columns], agg_func)()
    
    # reindex to match donor_adata.obs_names (which are the donor IDs)
    grouped = grouped.reindex(donor_adata.obs_names)
    
    # Check for missing donors
    if grouped.isnull().any().any():
        print(f"Warning: Some donors in donor_adata.obs_names not found in cell data:")
        missing_donors = donor_adata.obs_names[~donor_adata.obs_names.isin(grouped.index)]
        print(f"Missing donors: {missing_donors.tolist()}")
        # Fill with zeros or handle as appropriate
        grouped = grouped.fillna(0)
    
    # build a new AnnData matrix for donor_adata
    donor_adata.X = grouped.values
    donor_adata.var_names = grouped.columns
    donor_adata.var['agg_method'] = agg_func
    print(f"Aggregated {agg_func} for {len(donor_adata.obs_names)} donors and {len(donor_adata.var_names)} genes. Updated donor_adata.X.")
    return agg_func

