import numpy as np
from sklearn.utils.extmath import randomized_svd
# from sklearn.utils.extmath import svds
from scipy.sparse.linalg import svds
from scipy.linalg import svd, eigh

def find_max_index(eigenvalues):
    ratios = eigenvalues[:-1] / eigenvalues[1:]
    indices = np.where(ratios > 1.02)[0]
    return indices[-1] if indices.size > 0 else -1

def shape_conformity_measure(X1, X2, r=30, n_oversamples=15, n_iter=5, rs=0):
    '''Compute shape conformity measure between two expression matrices.

    Parameters:
    -----------
    X1, X2 : ndarray
        Expression matrices with shape (p x n), where p = genes, n = cells
    r : int
        Number of singular values to compute
    n_oversamples : int
        Oversampling parameter for randomized SVD
    n_iter : int
        Number of power iterations for randomized SVD
    rs : int
        Random state

    Returns:
    --------
    float
        Shape conformity measure (0 to 1, where 1 = identical patterns)
    '''
    p, n1 = X1.shape; _, n2 = X2.shape
    r = int(min(r, n1, n2))

    _, s1, _ = randomized_svd(X1, n_components=r, n_iter=n_iter,
                              random_state=rs, n_oversamples=n_oversamples)
    _, s2, _ = randomized_svd(X2, n_components=r, n_iter=n_iter,
                              random_state=rs+1, n_oversamples=n_oversamples)

    lam1 = np.sort((s1**2)/p)[::-1]
    lam2 = np.sort((s2**2)/p)[::-1]

    C12 = (1.0/p) * (X1.T @ X2)
    _, s12, _ = randomized_svd(C12, n_components=r, n_iter=n_iter,
                               random_state=rs+2, n_oversamples=n_oversamples)
    s12 = np.sort(s12)[::-1]

    return float((s12**2).sum() / (lam1 * lam2).sum())


def shape_conformity_measure_old(adata1, adata2, default_r=True):
    '''adata needs to be normalized and scaled'''
    X1 = adata1.X.T
    X1 = X1 - np.mean(X1, axis=1)
    X2 = adata2.X.T
    X2 = X2 - np.mean(X2, axis=1)
    p = X1.shape[0]
    assert X1.shape[0] == X2.shape[0], 'p doesn\'t match between X1 and X2'
    
    C1 = (1 / p) * X1.T @ X1
    C2 = (1 / p) * X2.T @ X2
    
    try:
        eigvals1 = eigh(C1, eigvals_only=True, subset_by_index=[C1.shape[0] - 100, C1.shape[0] - 1])[::-1]
        eigvals2 = eigh(C2, eigvals_only=True, subset_by_index=[C2.shape[0] - 100, C2.shape[0] - 1])[::-1]
    except ValueError as e:
        eigvals1 = eigh(C1, eigvals_only=True)[::-1]
        eigvals2 = eigh(C2, eigvals_only=True)[::-1]
    
    if default_r:
        r = 30
    else:
        r = max(find_max_index(eigvals1), find_max_index(eigvals2))
        print('using r =', r)
        
    lambda1 = eigvals1[:r]
    lambda2 = eigvals2[:r]
    
    C12 = (1 / p) * (X1.T @ X2)
    u, sigma, vt = svds(C12, k=r)
    sigma = sigma[::-1]
    
    return np.sum(sigma ** 2) / np.sum(lambda1 * lambda2)