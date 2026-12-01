"""Follow-up analyses of the mg.C4-high fraction.

Usage:
    python -m mgc4_ageing.followup --h5ad data/tms_microglia.h5ad --out results/

Tests the per-mouse mg.C4-high fraction against age for the full mg.C4 set and
two reduced sets, in all mice and in males only; tests each mg.C4 gene against
age; and compares mg.C4-high cells with the remaining cells within each age group.
The same high-fraction and high-cell comparisons are repeated for the sets that
add SORT1 (mgc4_plus_sort1, mgc4_direct), with Sort1 expression against age.
"""

import argparse
import logging
from collections.abc import Sequence
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests

from mgc4_ageing.analyse import HIGH_SCORE_QUANTILE, MIN_CELLS, add_age, ols_age, score_cells
from mgc4_ageing.genesets import OLIGODENDROCYTE_GENES_IN_MGC4, load_gene_sets
from mgc4_ageing.score import log_normalise

logger = logging.getLogger(__name__)

GENES_SHARED_WITH_DAM = {"Cst7", "Ctsc"}
SORT1_SETS = ["mgc4_plus_sort1", "mgc4_direct"]


def high_score_sets(mgc4: Sequence[str]) -> dict[str, list[str]]:
    """Return mgc4 and its two reduced sets: without Cst7 and Ctsc, and also without
    the oligodendrocyte genes."""
    without_shared = [gene for gene in mgc4 if gene not in GENES_SHARED_WITH_DAM]
    return {
        "mgc4": list(mgc4),
        "mgc4_no_cst7_ctsc": without_shared,
        "mgc4_no_oligo_cst7_ctsc": [
            gene for gene in without_shared if gene not in OLIGODENDROCYTE_GENES_IN_MGC4
        ],
    }


def high_flags(
    cells: pd.DataFrame, set_names: Sequence[str], high_quantile: float = HIGH_SCORE_QUANTILE
) -> pd.DataFrame:
    """Flag cells scoring above the high_quantile quantile of the youngest cells, per set."""
    youngest = cells["age_months"] == cells["age_months"].min()
    return pd.DataFrame(
        {
            name: cells[name] > cells.loc[youngest, name].quantile(high_quantile)
            for name in set_names
        }
    )


def high_fraction_tests(
    cells: pd.DataFrame, gene_sets: dict[str, list[str]], min_cells: int = MIN_CELLS
) -> pd.DataFrame:
    """Test the per-mouse high-cell fraction of each gene set against age.

    Thresholds come from the youngest cells in `cells`, so a subset of mice gets its
    own thresholds. Benjamini-Hochberg q-values are computed across the gene sets.
    """
    high = high_flags(cells, list(gene_sets))
    flagged = pd.concat([cells[["donor_id", "age_months", "sex"]], high], axis=1)
    by_mouse = flagged.groupby("donor_id")
    per_mouse = by_mouse[["age_months", "sex"]].first().join(by_mouse[list(gene_sets)].mean())
    per_mouse["n_cells"] = by_mouse.size()
    per_mouse = per_mouse[per_mouse["n_cells"] >= min_cells]
    rows = []
    for name, genes in gene_sets.items():
        rho, p_spearman = stats.spearmanr(per_mouse["age_months"], per_mouse[name])
        fit = ols_age(per_mouse.rename(columns={name: "frac_high"}), "frac_high")
        rows.append(
            {
                "gene_set": name,
                "n_genes": len(genes),
                "n_mice": len(per_mouse),
                "spearman_rho": rho,
                "p_spearman": p_spearman,
                "ols_model": fit.formula,
                "age_coef": fit.age_coef,
                "age_ci_low": fit.age_ci_low,
                "age_ci_high": fit.age_ci_high,
                "p_ols": fit.p,
            }
        )
    table = pd.DataFrame(rows)
    table["q_spearman"] = multipletests(table["p_spearman"], method="fdr_bh")[1]
    table["q_ols"] = multipletests(table["p_ols"], method="fdr_bh")[1]
    return table


def per_gene_tests(
    normalised: sp.spmatrix,
    var_names: Sequence[str],
    cells: pd.DataFrame,
    genes: Sequence[str],
    min_cells: int = MIN_CELLS,
) -> pd.DataFrame:
    """Test per-mouse mean log-normalised expression of each gene against age.

    Genes with the same mean in every mouse are reported untested and left out of
    the Benjamini-Hochberg correction.
    """
    genes = list(genes)
    column_of = {gene: i for i, gene in enumerate(var_names)}
    expression = pd.DataFrame(
        normalised[:, [column_of[gene] for gene in genes]].toarray(), columns=genes
    )
    expression["donor_id"] = cells["donor_id"].values
    by_mouse = expression.groupby("donor_id")
    per_mouse = by_mouse[genes].mean()
    per_mouse["n_cells"] = by_mouse.size()
    per_mouse["age_months"] = cells.groupby("donor_id")["age_months"].first()
    per_mouse = per_mouse[per_mouse["n_cells"] >= min_cells]
    ages = sorted(per_mouse["age_months"].unique())
    rows = []
    for gene in genes:
        constant = per_mouse[gene].nunique() == 1
        if constant:
            rho, p_spearman = np.nan, np.nan
        else:
            rho, p_spearman = stats.spearmanr(per_mouse["age_months"], per_mouse[gene])
        mean_by_age = {
            f"mean_{int(age)}m": per_mouse.loc[per_mouse["age_months"] == age, gene].mean()
            for age in ages
        }
        rows.append(
            {
                "gene": gene,
                "n_mice": len(per_mouse),
                "n_cells_pos": int((expression[gene] > 0).sum()),
                "spearman_rho": rho,
                "p_spearman": p_spearman,
                **mean_by_age,
                "note": "constant across mice, not tested" if constant else "",
            }
        )
    table = pd.DataFrame(rows)
    tested = table["p_spearman"].notna()
    table.loc[tested, "q_spearman"] = multipletests(
        table.loc[tested, "p_spearman"], method="fdr_bh"
    )[1]
    return table


def high_vs_other(
    cells: pd.DataFrame, plp1_positive: np.ndarray, set_name: str = "mgc4"
) -> pd.DataFrame:
    """Summarise high and other cells for one gene set per age group, pooling cells
    across mice."""
    is_high = high_flags(cells, [set_name])[set_name]
    grouped = cells.assign(
        group=np.where(is_high, f"{set_name}_high", "other"), plp1_pos=plp1_positive
    ).groupby(["age_months", "group"])
    summary = grouped.agg(
        n_cells=("dam_core", "size"),
        n_mice=("donor_id", "nunique"),
        dam_core=("dam_core", "mean"),
        oligo_control=("oligo_control", "mean"),
        frac_plp1_pos=("plp1_pos", "mean"),
    )
    return summary.reset_index()


def expressed_genes(
    counts: sp.spmatrix, var_names: Sequence[str], genes: Sequence[str]
) -> list[str]:
    """Return the genes with at least one count in any cell."""
    column_of = {gene: i for i, gene in enumerate(var_names)}
    present = [gene for gene in genes if gene in column_of]
    totals = np.asarray(counts[:, [column_of[gene] for gene in present]].sum(axis=0)).ravel()
    return [gene for gene, total in zip(present, totals, strict=True) if total > 0]


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", default="data/tms_microglia.h5ad")
    parser.add_argument("--out", default="results")
    args = parser.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    gene_sets = load_gene_sets()
    adata = anndata.read_h5ad(args.h5ad)
    if adata.obs["assay"].nunique() != 1:
        raise SystemExit(f"expected one assay, found {adata.obs['assay'].nunique()}")
    cells = add_age(adata.obs[["donor_id", "development_stage", "sex"]].astype(str).copy())
    cells = cells.reset_index(drop=True)

    high_sets = high_score_sets(gene_sets["mgc4"])
    sort1_sets = {name: gene_sets[name] for name in SORT1_SETS}
    sets_to_score = dict(
        high_sets,
        dam_core=gene_sets["dam_core"],
        oligo_control=gene_sets["oligo_control"],
        **sort1_sets,
    )
    scores, genes_used = score_cells(adata.X, adata.var_names, sets_to_score, seed=0)
    for name in high_sets:
        logger.info(f"{name}: {genes_used[name]}")
    var_names = list(adata.var_names)
    for name, genes in sort1_sets.items():
        expressed = expressed_genes(adata.X, var_names, genes)
        logger.info(f"{name}: {len(expressed)} of {len(genes)} genes expressed: {expressed}")
    cells = pd.concat([cells, scores], axis=1)
    pd.set_option("display.width", 200)
    table_format = {"float_format": lambda value: f"{value:.3g}", "index": False}

    high_fraction_by_set = high_fraction_tests(cells, high_sets)
    high_fraction_by_set.to_csv(out_dir / "followup_frac_high.csv", index=False)
    print("\nmg.c4-high fraction vs age, all mice, bh across the 3 sets")
    print(high_fraction_by_set.drop(columns="ols_model").to_string(**table_format))

    normalised = log_normalise(adata.X)
    per_gene = per_gene_tests(normalised, list(adata.var_names), cells, gene_sets["mgc4"])
    per_gene.to_csv(out_dir / "followup_per_gene.csv", index=False)
    print("\nmean log-normalised expression per gene vs age, bh across tested genes")
    print(per_gene.to_string(**table_format))

    plp1_column = list(adata.var_names).index("Plp1")
    plp1_positive = np.asarray(adata.X[:, plp1_column].toarray()).ravel() > 0
    high_vs_other_cells = high_vs_other(cells, plp1_positive)
    high_vs_other_cells.to_csv(out_dir / "followup_high_vs_other.csv", index=False)
    print("\nmgc4-high cells vs other cells per age group")
    print(high_vs_other_cells.to_string(**table_format))

    males = cells[cells["sex"] == "male"].reset_index(drop=True)
    high_fraction_males = high_fraction_tests(males, high_sets)
    high_fraction_males.to_csv(out_dir / "followup_frac_high_males.csv", index=False)
    print(
        f"\nmg.c4-high fraction vs age, {males['donor_id'].nunique()} male mice, "
        "thresholds from 3-month male cells, bh across the 3 sets"
    )
    print(high_fraction_males.drop(columns="ols_model").to_string(**table_format))

    sort1_high_fraction = high_fraction_tests(cells, sort1_sets)
    sort1_high_fraction.to_csv(out_dir / "followup_sort1_frac_high.csv", index=False)
    print("\nmg.c4-high fraction vs age for the sort1 sets, all mice, bh across the 2 sets")
    print(sort1_high_fraction.drop(columns="ols_model").to_string(**table_format))

    sort1_high_fraction_males = high_fraction_tests(males, sort1_sets)
    sort1_high_fraction_males.to_csv(out_dir / "followup_sort1_frac_high_males.csv", index=False)
    print(
        f"\nmg.c4-high fraction vs age for the sort1 sets, {males['donor_id'].nunique()} male "
        "mice, thresholds from 3-month male cells, bh across the 2 sets"
    )
    print(sort1_high_fraction_males.drop(columns="ols_model").to_string(**table_format))

    sort1_expression = per_gene_tests(normalised, var_names, cells, ["Sort1"]).drop(
        columns="q_spearman"
    )
    sort1_expression.to_csv(out_dir / "followup_sort1_expression.csv", index=False)
    print("\nmean log-normalised Sort1 expression per mouse vs age")
    print(sort1_expression.to_string(**table_format))

    direct_vs_other = high_vs_other(cells, plp1_positive, set_name="mgc4_direct")
    direct_vs_other.to_csv(out_dir / "followup_sort1_direct_high_vs_other.csv", index=False)
    print("\nmgc4_direct-high cells vs other cells per age group")
    print(direct_vs_other.to_string(**table_format))


if __name__ == "__main__":
    main()
