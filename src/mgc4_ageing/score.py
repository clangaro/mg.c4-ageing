"""Gene-set scores in the style of Seurat AddModuleScore and scanpy score_genes.

A cell's score is the mean expression of the set minus the mean expression of
control genes drawn from the same expression bins (Tirosh et al., Science 2016).
"""

import logging
from collections.abc import Sequence

import numpy as np
import pandas as pd
import scipy.sparse as sp

logger = logging.getLogger(__name__)


def log_normalise(X: np.ndarray | sp.spmatrix, target_sum: float = 1e4) -> sp.csr_matrix:
    """Scale each cell to target_sum counts and apply log1p."""
    X = sp.csr_matrix(X, dtype=np.float64)
    library_sizes = np.asarray(X.sum(axis=1)).ravel()
    library_sizes[library_sizes == 0] = 1.0
    X = sp.diags(target_sum / library_sizes) @ X
    X.data = np.log1p(X.data)
    return X.tocsr()


def score_genes(
    X: np.ndarray | sp.spmatrix,
    var_names: Sequence[str],
    gene_list: Sequence[str],
    n_bins: int = 25,
    ctrl_size: int = 50,
    seed: int = 0,
) -> tuple[np.ndarray, list[str]]:
    """Score each cell for a gene set against expression-matched control genes.

    Parameters
    ----------
    X
        Log-normalised expression, cells by genes.
    var_names
        Gene symbol for each column of X.
    gene_list
        Genes in the set. Genes absent from var_names are skipped.
    n_bins
        Number of bins genes are split into by mean expression.
    ctrl_size
        Control genes drawn per bin that holds a set gene.
    seed
        Seed for drawing control genes.

    Returns
    -------
    scores : np.ndarray
        One score per cell.
    used : list of str
        Genes from gene_list found in var_names.
    """
    rng = np.random.default_rng(seed)
    var_names = np.asarray(var_names)
    column_of = {gene: i for i, gene in enumerate(var_names)}
    used = [gene for gene in gene_list if gene in column_of]
    if not used:
        raise ValueError("none of the genes are present in the data")
    set_columns = np.array([column_of[gene] for gene in used])

    X = sp.csr_matrix(X)
    gene_means = np.asarray(X.mean(axis=0)).ravel()
    order = np.argsort(gene_means, kind="stable")
    expression_bin = np.empty(len(gene_means), dtype=int)
    expression_bin[order] = np.arange(len(gene_means)) * n_bins // len(gene_means)

    in_set = np.zeros(len(gene_means), dtype=bool)
    in_set[set_columns] = True
    control_columns = set()
    for bin_id in np.unique(expression_bin[set_columns]):
        pool = np.where((expression_bin == bin_id) & ~in_set)[0]
        if len(pool):
            control_columns.update(rng.choice(pool, size=min(ctrl_size, len(pool)), replace=False))
    control_columns = np.array(sorted(control_columns))

    set_mean = np.asarray(X[:, set_columns].mean(axis=1)).ravel()
    if len(control_columns):
        control_mean = np.asarray(X[:, control_columns].mean(axis=1)).ravel()
    else:
        control_mean = 0.0
    return set_mean - control_mean, used


def score_cells(
    counts: np.ndarray | sp.spmatrix,
    var_names: Sequence[str],
    gene_sets: dict[str, list[str]],
    seed: int = 0,
) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """Log-normalise raw counts and score every cell for each gene set.

    Returns
    -------
    scores : pd.DataFrame
        One column per scored gene set. Sets with no genes in the data are left out.
    genes_used : dict
        Gene set name to the genes found in var_names.
    """
    normalised = log_normalise(counts)
    present = set(var_names)
    scores, genes_used = {}, {}
    for name, genes in gene_sets.items():
        if not any(gene in present for gene in genes):
            logger.warning(f"{name}: no genes present in the data, not scored")
            genes_used[name] = []
            continue
        scores[name], genes_used[name] = score_genes(normalised, var_names, genes, seed=seed)
    return pd.DataFrame(scores), genes_used
