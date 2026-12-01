"""Earlier analyses with the 9-gene mg.C4 proxy.

The proxy holds the nine genes named in the main text of Han, Rexach et al. 2026,
mapped to mouse through 1:1 MGI orthologues, with SORT1 added in two further sets.

Usage:
    python -m mgc4_ageing.proxy --h5ad data/tms_microglia.h5ad --out results/proxy/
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

from mgc4_ageing.ages import add_age
from mgc4_ageing.agetests import HIGH_SCORE_QUANTILE, MIN_CELLS, high_flags, ols_age, run_age_tests
from mgc4_ageing.genesets import DAM_CORE, DATA_DIR
from mgc4_ageing.orthology import fetch_mgi_report, map_human_to_mouse
from mgc4_ageing.score import log_normalise, score_cells

logger = logging.getLogger(__name__)

SCORED_SETS = ["mgc4", "mgc4_no_oligo", "oligo_control", "dam_core"]
PLOT_MEASURES = ["frac_mgc4_high", "mgc4", "mgc4_no_oligo", "oligo_control", "dam_core"]
GENES_SHARED_WITH_DAM = {"Cst7", "Ctsc"}
SORT1_SETS = ["mgc4_plus_sort1", "mgc4_direct"]

# The nine mg.C4 genes named in the main text of Han, Rexach et al. 2026. The last six
# are the genes most upregulated in disease in disease-associated microglial states
# such as mg.C4 (Supplementary Fig. 10B).
MGC4_HUMAN = [
    "PLP1",
    "SOX10",
    "MAPT",
    "SLC24A3",
    "LAT2",
    "CST7",
    "CTSC",
    "DUSP5",
    "BRF2",
]

# Genes the paper ties to mg.C4 directly. SORT1 is named as an mg.C4 marker peak in
# the Fig. 4J caption.
MGC4_DIRECT_HUMAN = ["PLP1", "SOX10", "MAPT", "SORT1"]

OLIGODENDROCYTE_GENES_IN_MGC4 = {"Plp1", "Sox10", "Mapt"}

# Oligodendrocyte genes outside the mg.C4 set.
OLIGO_CONTROL = ["Mbp", "Mobp", "Mog", "Mag", "Cldn11", "Opalin"]


def load_proxy_gene_sets(cache_dir: Path = DATA_DIR) -> dict[str, list[str]]:
    """Build the proxy gene sets, mapping the human mg.C4 genes through 1:1 MGI orthologues.

    Parameters
    ----------
    cache_dir
        Directory holding the MGI homology report. The report is downloaded
        there if it is missing.

    Returns
    -------
    dict
        Gene set name (mgc4, mgc4_no_oligo, oligo_control, dam_core, mgc4_plus_sort1,
        mgc4_direct) to mouse symbols.
    """
    human_genes = list(dict.fromkeys(MGC4_HUMAN + MGC4_DIRECT_HUMAN))
    mapping, dropped = map_human_to_mouse(human_genes, fetch_mgi_report(cache_dir))
    dropped_text = ", ".join(f"{gene} ({reason})" for gene, reason in dropped) or "none"
    logger.info(
        f"proxy orthologues: {len(mapping)} of {len(human_genes)} mapped, dropped {dropped_text}"
    )
    sort1 = mapping.get("SORT1")
    logger.info(f"SORT1: mapped to {sort1}" if sort1 else "SORT1: not mapped")
    mgc4 = [mapping[gene] for gene in MGC4_HUMAN if gene in mapping]
    mgc4_direct = [mapping[gene] for gene in MGC4_DIRECT_HUMAN if gene in mapping]
    return {
        "mgc4": mgc4,
        "mgc4_no_oligo": [gene for gene in mgc4 if gene not in OLIGODENDROCYTE_GENES_IN_MGC4],
        "oligo_control": list(OLIGO_CONTROL),
        "dam_core": list(DAM_CORE),
        "mgc4_plus_sort1": list(dict.fromkeys(mgc4 + mgc4_direct)),
        "mgc4_direct": mgc4_direct,
    }


def summarise_by_mouse(
    obs: pd.DataFrame, scores: pd.DataFrame, high_quantile: float = HIGH_SCORE_QUANTILE
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Average cell scores per mouse and count the fraction of mg.C4-high cells.

    A cell is mg.C4-high when its mgc4 score is above the high_quantile quantile of
    mgc4 scores among cells from the youngest mice of the same assay.

    Returns
    -------
    per_mouse : pd.DataFrame
        One row per assay and mouse: mean score per gene set, frac_mgc4_high,
        age_months, sex and n_cells.
    cells : pd.DataFrame
        Cell metadata, scores and the mgc4_high flag.
    """
    cells = pd.concat([obs.reset_index(drop=True), scores.reset_index(drop=True)], axis=1)
    cells["mgc4_high"] = False
    for _, assay_cells in cells.groupby("assay", observed=True):
        youngest = assay_cells["age_months"].min()
        young_scores = assay_cells.loc[assay_cells["age_months"] == youngest, "mgc4"]
        threshold = young_scores.quantile(high_quantile)
        cells.loc[assay_cells.index, "mgc4_high"] = assay_cells["mgc4"] > threshold
    aggregation = {column: "mean" for column in scores.columns}
    aggregation.update(mgc4_high="mean", age_months="first", sex="first")
    by_mouse = cells.groupby(["assay", "donor_id"], observed=True)
    per_mouse = by_mouse.agg(aggregation)
    per_mouse["n_cells"] = by_mouse.size()
    per_mouse = per_mouse.rename(columns={"mgc4_high": "frac_mgc4_high"}).reset_index()
    return per_mouse, cells


def shared_genes(gene_sets: dict[str, list[str]], first: str, second: str) -> list[str]:
    return sorted(set(gene_sets[first]) & set(gene_sets[second]))


def contamination_check(cells: pd.DataFrame) -> pd.DataFrame:
    """Spearman correlation across cells between the mgc4 and oligo_control scores."""
    rows = []
    for assay, assay_cells in cells.groupby("assay", observed=True):
        if "oligo_control" in assay_cells:
            rho, p = stats.spearmanr(assay_cells["mgc4"], assay_cells["oligo_control"])
            rows.append(
                {"assay": assay, "rho_mgc4_vs_oligo": rho, "p": p, "n_cells": len(assay_cells)}
            )
    return pd.DataFrame(rows)


def plot(per_mouse: pd.DataFrame, out_dir: Path) -> None:
    """Scatter per-mouse measures against age, one row of panels per assay."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    measures = [measure for measure in PLOT_MEASURES if measure in per_mouse]
    assays = list(per_mouse["assay"].unique())
    fig, axes = plt.subplots(
        len(assays),
        len(measures),
        figsize=(3 * len(measures), 2.8 * len(assays)),
        squeeze=False,
    )
    for row, assay in enumerate(assays):
        assay_mice = per_mouse[per_mouse["assay"] == assay]
        for column, measure in enumerate(measures):
            ax = axes[row, column]
            ax.scatter(assay_mice["age_months"], assay_mice[measure], s=18, color="#3b6ea5")
            ax.set_xlabel("age (months)")
            ax.set_title(f"{measure}\n{assay}", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_dir / "age_vs_scores.png", dpi=150)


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


def run_scores(adata: anndata.AnnData, all_gene_sets: dict[str, list[str]], out_dir: Path) -> None:
    """Score the proxy sets, test them against age and check oligodendrocyte contamination."""
    gene_sets = {name: genes for name, genes in all_gene_sets.items() if name in SCORED_SETS}
    obs = adata.obs[["donor_id", "development_stage", "sex", "assay"]].copy()
    obs["assay"] = obs["assay"].astype(str)
    obs["donor_id"] = obs["donor_id"].astype(str)
    obs = add_age(obs)

    scores, genes_used = score_cells(adata.X, adata.var_names, gene_sets, seed=0)
    for name, genes in genes_used.items():
        logger.info(f"{name}: {len(genes)} genes used: {genes}")
    per_mouse, cells = summarise_by_mouse(obs, scores)
    age_tests = run_age_tests(per_mouse, [*scores.columns, "frac_mgc4_high"])
    contamination = contamination_check(cells)

    per_mouse.to_csv(out_dir / "per_mouse.csv", index=False)
    age_tests.to_csv(out_dir / "age_tests.csv", index=False)
    contamination.to_csv(out_dir / "contamination_check.csv", index=False)
    plot(per_mouse, out_dir)
    overlap = shared_genes(gene_sets, "mgc4", "dam_core")
    if overlap:
        logger.info(f"shared by mgc4 and dam_core: {', '.join(overlap)}")
    print(age_tests.to_string(index=False))
    print(contamination.to_string(index=False))


def run_followup(adata: anndata.AnnData, gene_sets: dict[str, list[str]], out_dir: Path) -> None:
    """Test the proxy high-cell fractions and genes against age, and describe the high cells."""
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


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser(description="run the earlier 9-gene mg.c4 proxy analyses")
    parser.add_argument("--h5ad", default="data/tms_microglia.h5ad")
    parser.add_argument("--out", default="results/proxy")
    args = parser.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    gene_sets = load_proxy_gene_sets()
    adata = anndata.read_h5ad(args.h5ad)
    run_scores(adata, gene_sets, out_dir)
    run_followup(adata, gene_sets, out_dir)


if __name__ == "__main__":
    main()
