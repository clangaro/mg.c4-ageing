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
    cells: pd.DataFrame,
    set_names: Sequence[str],
    high_quantile: float = HIGH_SCORE_QUANTILE,
    reference: pd.Series | None = None,
) -> pd.DataFrame:
    """Flag cells scoring above the high_quantile quantile of reference cells, per set.

    The reference cells default to those with the lowest age_months.
    """
    if reference is None:
        reference = cells["age_months"] == cells["age_months"].min()
    return pd.DataFrame(
        {
            name: cells[name] > cells.loc[reference, name].quantile(high_quantile)
            for name in set_names
        }
    )


def ols_age(
    per_unit: pd.DataFrame,
    measure: str,
    age: str = "age_months",
    covariates: Sequence[str] = (),
) -> AgeFit:
    """Fit measure ~ age + sex + covariates by OLS, leaving sex out when only one is present."""
    # Census returns sex as a categorical with unused levels, which C(sex) would
    # turn into all-zero columns.
    per_unit = per_unit.assign(sex=per_unit["sex"].astype(str))
    sex_term = " + C(sex)" if per_unit["sex"].nunique() > 1 else ""
    extra_terms = "".join(f" + {covariate}" for covariate in covariates)
    formula = f"{measure} ~ {age}{sex_term}{extra_terms}"
    fit = smf.ols(formula, data=per_unit).fit()
    ci_low, ci_high = fit.conf_int().loc[age]
    return AgeFit(formula, fit.params[age], ci_low, ci_high, fit.pvalues[age])


def run_age_tests(
    per_unit: pd.DataFrame,
    measures: Sequence[str],
    min_cells: int = MIN_CELLS,
    age: str = "age_months",
    covariates: Sequence[str] = (),
    unit: str = "mice",
) -> pd.DataFrame:
    """Test each per-animal or per-donor measure against age with Spearman and OLS, per assay.

    Units (mice or donors) with fewer than min_cells cells are excluded. The OLS
    model is measure ~ age + sex + covariates. Benjamini-Hochberg q-values are
    computed across the measures of each assay, separately for the Spearman and OLS
    p-values.
    """
    too_few = per_unit["n_cells"] < min_cells
    excluded = ", ".join(per_unit.loc[too_few, "donor_id"])
    logger.info(
        f"excluded {int(too_few.sum())} of {len(per_unit)} {unit} with fewer than "
        f"{min_cells} cells" + (f": {excluded}" if excluded else "")
    )
    tables = []
    for assay, assay_units in per_unit[~too_few].groupby("assay"):
        if assay_units[age].nunique() < 2:
            continue
        if assay_units["sex"].nunique() < 2:
            only_sex = assay_units["sex"].iloc[0]
            logger.info(f"{assay}: all {unit} {only_sex}, sex left out of the ols")
        ages = ",".join(str(int(value)) for value in sorted(assay_units[age].unique()))
        rows = []
        for measure in measures:
            rho, p_spearman = stats.spearmanr(assay_units[age], assay_units[measure])
            fit = ols_age(assay_units, measure, age, covariates)
            rows.append(
                {
                    "assay": assay,
                    "measure": measure,
                    f"n_{unit}": len(assay_units),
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
