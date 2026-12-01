"""Gene-set scoring without scanpy: a numpy version of the Seurat/scanpy
score_genes method (mean expression of the set minus the mean of
expression-matched control genes)."""

import numpy as np
import scipy.sparse as sp


def log_normalise(X, target_sum=1e4):
    """Library-size normalisation followed by log1p. Accepts dense or CSR."""
    X = sp.csr_matrix(X, dtype=np.float64)
    totals = np.asarray(X.sum(axis=1)).ravel()
    totals[totals == 0] = 1.0
    X = sp.diags(target_sum / totals) @ X
    X.data = np.log1p(X.data)
    return X.tocsr()


def score_genes(X, var_names, gene_list, n_bins=25, ctrl_size=50, seed=0):
    """Per-cell score for gene_list. X: cells x genes, log-normalised.

    Returns (scores, genes_used). Genes not in var_names are dropped.
    """
    rng = np.random.default_rng(seed)
    var_names = np.asarray(var_names)
    idx = {g: i for i, g in enumerate(var_names)}
    used = [g for g in gene_list if g in idx]
    if not used:
        raise ValueError("none of the genes are present in the data")
    gene_idx = np.array([idx[g] for g in used])

    X = sp.csr_matrix(X)
    means = np.asarray(X.mean(axis=0)).ravel()
    order = np.argsort(means, kind="stable")
    bins = np.empty(len(means), dtype=int)
    bins[order] = np.arange(len(means)) * n_bins // len(means)

    in_set = np.zeros(len(means), dtype=bool)
    in_set[gene_idx] = True
    ctrl = set()
    for b in np.unique(bins[gene_idx]):
        pool = np.where((bins == b) & ~in_set)[0]
        if len(pool):
            ctrl.update(rng.choice(pool, size=min(ctrl_size, len(pool)), replace=False))
    ctrl = np.array(sorted(ctrl))

    set_mean = np.asarray(X[:, gene_idx].mean(axis=1)).ravel()
    ctrl_mean = np.asarray(X[:, ctrl].mean(axis=1)).ravel() if len(ctrl) else 0.0
    return set_mean - ctrl_mean, used
