# a script to calculate the shape conformity measure for pairs of donors
# use svd
# solve subset ValueError problem

import scanpy as sc
import pandas as pd
import numpy as np

import matplotlib.pyplot as plt
import seaborn as sns
import scipy.linalg as LA
from scipy.sparse.linalg import svds

import json
import os

from sklearn.decomposition import PCA
from itertools import combinations
from scipy.linalg import svd, eigh
from tqdm import tqdm

def find_max_index(eigenvalues):
    ratios = eigenvalues[:-1] / eigenvalues[1:]
    indices = np.where(ratios > 1.02)[0]
    return indices[-1] if indices.size > 0 else -1

def preprocess(adata):
    X = adata.X.copy().T
    X_centered = X - X.mean(axis=1)
    U, S, Vt = svd(X_centered, full_matrices=False)
    b_l = np.median(S)
    X_scaled = (1/b_l) * X_centered
    X_scaled = np.asarray(X_scaled)
    r = 30 # top 30 singular values
    pca = PCA(n_components=r,  svd_solver='randomized', random_state=42)
    X_pca = pca.fit_transform(X_scaled)
    return X_pca

def identify_uncalculated_pairs(unique_donors, subset=False, n=20):
    results_dir = 'results'
    os.makedirs(results_dir, exist_ok=True)
    results_file = os.path.join(results_dir, 'measures.csv')
    if os.path.isfile(results_file):
        df_existing1 = pd.read_csv(results_file)
        processed_pairs = set(zip(df_existing1['donor1'], df_existing1['donor2']))
        print(f"Resuming from existing results with {len(df_existing1)} donor pairs already processed.")
    else:
        print('No existing results found.')
        df_existing = pd.DataFrame()
        processed_pairs = set()
    donor_pairs = set(combinations(unique_donors, 2))
    donor_pairs_to_process = [pair for pair in donor_pairs if pair not in processed_pairs]
    if subset:
        np.random.shuffle(donor_pairs_to_process)
        donor_pairs_to_process = donor_pairs_to_process[:n]
    n_donor_pairs = len(donor_pairs_to_process)
    print(f"Computing measure for {n_donor_pairs}/{len(donor_pairs)} donor pairs.")
    return donor_pairs_to_process

def generate_pairs(unique_donors):
    donor_pairs = set(combinations(unique_donors, 2))
    return donor_pairs
    


# a new implementation using randomized SVD
import numpy as np
import scipy.sparse as sp
import scanpy as sc
from scipy.linalg import eigh
from numpy.linalg import svd
from sklearn.utils.extmath import randomized_svd

def _to_dense_float(X):
    if sp.issparse(X): return X.toarray().astype(float, copy=False)
    if hasattr(X, "toarray"): return X.toarray().astype(float, copy=False)
    return np.asarray(X, dtype=float)

def _center_per_gene(Xgxc):
    return Xgxc - Xgxc.mean(axis=1, keepdims=True)

def _randn_orthogonal(k, rng):
    Q, R = np.linalg.qr(rng.standard_normal((k, k)))
    Q *= np.sign(np.diag(R))
    return Q

def shape_conformity_measure(adata1, adata2, r=30, n_oversamples=15, n_iter=5, rs=0):
    '''fast implementation using randomized SVD'''
    try:
        X1_data = adata1.X
    except AttributeError:
        X1_data = adata1
    try:
        X2_data = adata2.X
    except AttributeError:
        X2_data = adata2

    X1 = _center_per_gene(_to_dense_float(X1_data).T)
    X2 = _center_per_gene(_to_dense_float(X2_data).T)
    p, n1 = X1.shape; _, n2 = X2.shape
    r = int(min(r, n1, n2))
    _, s1, _ = randomized_svd(X1, n_components=r, n_iter=n_iter, random_state=rs,  n_oversamples=n_oversamples)
    _, s2, _ = randomized_svd(X2, n_components=r, n_iter=n_iter, random_state=rs+1, n_oversamples=n_oversamples)
    lam1, lam2 = (s1**2)/p, (s2**2)/p
    C12 = (1.0/p) * (X1.T @ X2)
    _, s12, _ = randomized_svd(C12, n_components=r, n_iter=n_iter, random_state=rs+2, n_oversamples=n_oversamples)
    return float((s12**2).sum() / (lam1 * lam2).sum())

def shape_conformity_measure_exact(adata1, adata2, default_r=True, r_fixed=30):
    # AnnData is cells × genes; transpose to genes × cells
    X1 = _to_dense_float(adata1.X).T
    X2 = _to_dense_float(adata2.X).T

    # center per gene (across cells)
    X1 = X1 - X1.mean(axis=1, keepdims=True)
    X2 = X2 - X2.mean(axis=1, keepdims=True)

    p, n1 = X1.shape
    p2, n2 = X2.shape
    assert p == p2, "p doesn't match between X1 and X2"

    # sample–sample covariances
    C1 = (1.0 / p) * (X1.T @ X1)   # n1 × n1
    C2 = (1.0 / p) * (X2.T @ X2)   # n2 × n2

    # eigenvalues (descending)
    eigvals1 = np.sort(eigh(C1, eigvals_only=True))[::-1]
    eigvals2 = np.sort(eigh(C2, eigvals_only=True))[::-1]

    # choose r and clamp to feasible range
    r = r_fixed if default_r else max(find_max_index(eigvals1), find_max_index(eigvals2))
    r = int(max(1, min(r, eigvals1.size, eigvals2.size, min(n1, n2))))

    lambda1 = eigvals1[:r]
    lambda2 = eigvals2[:r]

    # cross matrix (n1 × n2) and its top-r singular values
    C12 = (1.0 / p) * (X1.T @ X2)
    sigma = svd(C12, compute_uv=False)[:r]  # already sorted desc

    S = float((sigma**2).sum() / (lambda1 * lambda2).sum())
    return S


# sample usage
# from itertools import combinations
# from tqdm import tqdm
# pairs = list(combinations(adata.obs['donor_id'].unique(), 2))
# results = []

# for pair in tqdm(pairs):
#     adata1 = adata[adata.obs['donor_id'] == pair[0]]
#     adata2 = adata[adata.obs['donor_id'] == pair[1]]
#     results.append(
#         {'donor1': pair[0], 'donor2': pair[1],
#          'S': covaris.shape_conformity_measure(adata1, adata2, r=30)}
#     )
