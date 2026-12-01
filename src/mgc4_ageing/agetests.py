"""High-cell flags and per-mouse age tests with Spearman and OLS."""

import logging
from collections.abc import Sequence
from typing import NamedTuple

import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests

logger = logging.getLogger(__name__)

HIGH_SCORE_QUANTILE = 0.95
MIN_CELLS = 20


class AgeFit(NamedTuple):
    """OLS age coefficient with its 95% confidence interval and p-value."""

    formula: str
    age_coef: float
    age_ci_low: float
    age_ci_high: float
    p: float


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
