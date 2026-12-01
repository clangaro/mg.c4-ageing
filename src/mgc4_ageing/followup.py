"""Follow-up analyses of the mg.C4-high fraction.

Usage:
    python -m mgc4_ageing.followup --h5ad data/tms_microglia.h5ad --out results/

1. mg.C4-high fraction per mouse vs age for the full set and two reduced sets.
2. Per-gene mean log-normalised expression per mouse vs age.
3. Full-mgc4 high cells vs other cells: dam_core, oligo_control, Plp1 > 0.
4. Step 1 in males only.

Writes results/followup_*.csv. The existing analyse.py outputs are untouched.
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


def high_score_sets(mgc4: Sequence[str]) -> dict[str, list[str]]:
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
    """Per set, True where a cell's score is above the high_q quantile of the
    youngest (3-month) cells in `cells` (the rule used in analyse.per_mouse)."""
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
    """Per-mouse mg.C4-high fraction for each set vs age: Spearman and OLS,
    BH across the sets. Thresholds are taken from the cells passed in."""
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
    """Per-mouse mean log-normalised expression of each gene vs age (Spearman,
    BH across genes)."""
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
        # A gene with the same value in every mouse (e.g. no counts in any cell)
        # has no rank correlation; it is reported but left out of the BH set.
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


def high_vs_other(cells: pd.DataFrame, plp1_positive: np.ndarray) -> pd.DataFrame:
    """Full-mgc4 high cells vs the rest, per age group (cells pooled across mice)."""
    is_high = high_flags(cells, ["mgc4"])["mgc4"]
    grouped = cells.assign(
        group=np.where(is_high, "mgc4_high", "other"), plp1_pos=plp1_positive
    ).groupby(["age_months", "group"])
    summary = grouped.agg(
        n_cells=("dam_core", "size"),
        n_mice=("donor_id", "nunique"),
        dam_core=("dam_core", "mean"),
        oligo_control=("oligo_control", "mean"),
        frac_plp1_pos=("plp1_pos", "mean"),
    )
    return summary.reset_index()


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
        raise SystemExit("followup.py assumes a single assay; split by assay first.")
    cells = add_age(adata.obs[["donor_id", "development_stage", "sex"]].astype(str).copy())
    cells = cells.reset_index(drop=True)

    high_sets = high_score_sets(gene_sets["mgc4"])
    sets_to_score = dict(
        high_sets, dam_core=gene_sets["dam_core"], oligo_control=gene_sets["oligo_control"]
    )
    scores, genes_used = score_cells(adata.X, adata.var_names, sets_to_score, seed=0)
    for name in high_sets:
        logger.info(f"{name}: {genes_used[name]}")
    cells = pd.concat([cells, scores], axis=1)
    pd.set_option("display.width", 200)
    table_format = {"float_format": lambda value: f"{value:.3g}", "index": False}

    high_fraction_by_set = high_fraction_tests(cells, high_sets)
    high_fraction_by_set.to_csv(out_dir / "followup_frac_high.csv", index=False)
    print("\n1. mg.C4-high fraction vs age, all mice (BH across the 3 sets)")
    print(high_fraction_by_set.drop(columns="ols_model").to_string(**table_format))

    normalised = log_normalise(adata.X)
    per_gene = per_gene_tests(normalised, list(adata.var_names), cells, gene_sets["mgc4"])
    per_gene.to_csv(out_dir / "followup_per_gene.csv", index=False)
    print("\n2. per-gene mean log-normalised expression vs age (BH across tested genes)")
    print(per_gene.to_string(**table_format))

    plp1_column = list(adata.var_names).index("Plp1")
    plp1_positive = np.asarray(adata.X[:, plp1_column].toarray()).ravel() > 0
    high_vs_other_cells = high_vs_other(cells, plp1_positive)
    high_vs_other_cells.to_csv(out_dir / "followup_high_vs_other.csv", index=False)
    print("\n3. full-mgc4 high cells vs other cells, per age group")
    print(high_vs_other_cells.to_string(**table_format))

    males = cells[cells["sex"] == "male"].reset_index(drop=True)
    high_fraction_males = high_fraction_tests(males, high_sets)
    high_fraction_males.to_csv(out_dir / "followup_frac_high_males.csv", index=False)
    print(
        f"\n4. mg.C4-high fraction vs age, males only ({males['donor_id'].nunique()} mice; "
        "thresholds from 3-month male cells; BH across the 3 sets)"
    )
    print(high_fraction_males.drop(columns="ols_model").to_string(**table_format))


if __name__ == "__main__":
    main()
