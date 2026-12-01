"""Per-mouse mg.C4 scores and their association with age.

Usage:
    python -m mgc4_ageing.analyse --h5ad data/tms_microglia.h5ad --out results/
"""

import argparse
import logging
import re
from collections.abc import Sequence
from pathlib import Path
from typing import NamedTuple

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests

from mgc4_ageing.genesets import load_gene_sets
from mgc4_ageing.score import log_normalise, score_genes

logger = logging.getLogger(__name__)

HIGH_SCORE_QUANTILE = 0.95
MIN_CELLS = 20
ANALYSED_SETS = ["mgc4", "mgc4_no_oligo", "oligo_control", "dam_core"]
PLOT_MEASURES = ["frac_mgc4_high", "mgc4", "mgc4_no_oligo", "oligo_control", "dam_core"]


class AgeFit(NamedTuple):
    """OLS age coefficient with its 95% confidence interval and p-value."""

    formula: str
    age_coef: float
    age_ci_low: float
    age_ci_high: float
    p: float


def parse_age_months(donor_id: str, stage: str) -> float:
    """Return the age in months encoded in a Tabula Muris Senis donor ID.

    The age is the leading number of the donor ID ("24_58_M" is 24 months) and must
    agree with the Census development stage.

    Raises
    ------
    ValueError
        If either value cannot be parsed or the two disagree.
    """
    donor_match = re.match(r"(\d+)_", str(donor_id))
    # Census gives the oldest mice the open-ended stage "20-month-old stage and over".
    stage_match = re.fullmatch(r"(\d+)-month-old stage( and over)?", str(stage))
    if not donor_match or not stage_match:
        raise ValueError(f"cannot parse age from donor_id={donor_id!r}, stage={stage!r}")
    age, stage_age = float(donor_match.group(1)), float(stage_match.group(1))
    open_ended = stage_match.group(2) is not None
    if (age < stage_age) if open_ended else (age != stage_age):
        raise ValueError(f"donor_id={donor_id!r} disagrees with stage={stage!r}")
    return age


def add_age(obs: pd.DataFrame) -> pd.DataFrame:
    """Add an age_months column parsed from donor_id and development_stage."""
    pairs = obs[["donor_id", "development_stage"]].astype(str).drop_duplicates()
    age_of = {
        (donor, stage): parse_age_months(donor, stage)
        for donor, stage in pairs.itertuples(index=False)
    }
    obs["age_months"] = [
        age_of[(str(donor), str(stage))]
        for donor, stage in zip(obs["donor_id"], obs["development_stage"], strict=True)
    ]
    return obs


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


def ols_age(per_mouse: pd.DataFrame, measure: str) -> AgeFit:
    """Fit measure ~ age_months + sex by OLS, leaving sex out when only one is present."""
    # Census returns sex as a categorical with unused levels, which C(sex) would
    # turn into all-zero columns.
    per_mouse = per_mouse.assign(sex=per_mouse["sex"].astype(str))
    sex_term = " + C(sex)" if per_mouse["sex"].nunique() > 1 else ""
    formula = f"{measure} ~ age_months{sex_term}"
    fit = smf.ols(formula, data=per_mouse).fit()
    ci_low, ci_high = fit.conf_int().loc["age_months"]
    return AgeFit(formula, fit.params["age_months"], ci_low, ci_high, fit.pvalues["age_months"])


def run_age_tests(
    per_mouse: pd.DataFrame, measures: Sequence[str], min_cells: int = MIN_CELLS
) -> pd.DataFrame:
    """Test each per-mouse measure against age with Spearman and OLS, per assay.

    Mice with fewer than min_cells cells are excluded. Benjamini-Hochberg q-values
    are computed across the measures of each assay, separately for the Spearman
    and OLS p-values.
    """
    too_few = per_mouse["n_cells"] < min_cells
    excluded = ", ".join(per_mouse.loc[too_few, "donor_id"])
    logger.info(
        f"excluded {int(too_few.sum())} of {len(per_mouse)} mice with fewer than "
        f"{min_cells} cells" + (f": {excluded}" if excluded else "")
    )
    tables = []
    for assay, assay_mice in per_mouse[~too_few].groupby("assay"):
        if assay_mice["age_months"].nunique() < 2:
            continue
        if assay_mice["sex"].nunique() < 2:
            only_sex = assay_mice["sex"].iloc[0]
            logger.info(f"{assay}: all mice {only_sex}, sex left out of the ols")
        ages = ",".join(str(int(age)) for age in sorted(assay_mice["age_months"].unique()))
        rows = []
        for measure in measures:
            rho, p_spearman = stats.spearmanr(assay_mice["age_months"], assay_mice[measure])
            fit = ols_age(assay_mice, measure)
            rows.append(
                {
                    "assay": assay,
                    "measure": measure,
                    "n_mice": len(assay_mice),
                    "ages": ages,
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
        tables.append(table)
    return pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()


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


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", default="data/tms_microglia.h5ad")
    parser.add_argument("--out", default="results")
    args = parser.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    gene_sets = {name: genes for name, genes in load_gene_sets().items() if name in ANALYSED_SETS}
    adata = anndata.read_h5ad(args.h5ad)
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


if __name__ == "__main__":
    main()
