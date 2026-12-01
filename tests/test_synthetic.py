"""Synthetic check: a planted age effect in non-oligodendrocyte mg.C4 genes should be
detected, and the oligodendrocyte control should stay flat."""

from pathlib import Path

import numpy as np
import pandas as pd

from mgc4_ageing.analyse import (
    add_age,
    contamination_check,
    parse_age_months,
    run_age_tests,
    score_cells,
    summarise_by_mouse,
)
from mgc4_ageing.genesets import load_gene_sets

GENE_SETS = load_gene_sets(Path(__file__).parent / "fixtures" / "mgi")
MEASURES = [*GENE_SETS, "frac_mgc4_high"]


def stage(age):
    # Census lumps the oldest Tabula Muris Senis mice into one term.
    return "20-month-old stage and over" if age >= 20 else f"{age}-month-old stage"


def make_data(effect, seed=1):
    rng = np.random.default_rng(seed)
    named = sorted({g for s in GENE_SETS.values() for g in s})
    genes = named + [f"G{i}" for i in range(600)]
    base = rng.gamma(0.6, 1.0, len(genes))
    rows, obs = [], []
    for age in [3, 18, 24]:
        for d in range(4):
            for _ in range(150):
                lam = base.copy()
                if rng.random() < 0.05 + effect * age / 24:
                    for g in GENE_SETS["mgc4_no_oligo"]:
                        lam[genes.index(g)] *= 6
                rows.append(rng.poisson(lam * 3))
                obs.append(
                    dict(
                        donor_id=f"{age}_{d}_M",
                        development_stage=stage(age),
                        sex="male",
                        assay="Smart-seq2",
                    )
                )
    obs = add_age(pd.DataFrame(obs))
    return np.array(rows), genes, obs


def test_parse_age_months():
    assert parse_age_months("24_58_M", "20-month-old stage and over") == 24.0
    assert parse_age_months("3_56_F", "3-month-old stage") == 3.0
    for donor, st in [
        ("18_45_M", "3-month-old stage"),
        ("m3", "3-month-old stage"),
        ("3_8_M", "3 month-old stage"),
    ]:
        try:
            parse_age_months(donor, st)
        except ValueError:
            continue
        raise AssertionError(f"accepted {donor!r}, {st!r}")


def run(effect):
    X, genes, obs = make_data(effect)
    scores, _ = score_cells(X, genes, GENE_SETS)
    per_mouse, cells = summarise_by_mouse(obs, scores)
    return run_age_tests(per_mouse, MEASURES).set_index("measure"), contamination_check(cells)


def test_detects_planted_effect():
    t, _ = run(effect=0.25)
    assert t.loc["mgc4_no_oligo", "spearman_rho"] > 0.7
    assert t.loc["frac_mgc4_high", "spearman_rho"] > 0.7
    assert abs(t.loc["oligo_control", "spearman_rho"]) < 0.6
    assert t.loc["mgc4_no_oligo", "age_ci_low"] > 0
    assert t.loc["mgc4_no_oligo", "q_ols"] < 0.05
    assert (t["q_ols"] >= t["p_ols"]).all() and (t["q_spearman"] >= t["p_spearman"]).all()


def test_exclusion_and_sex_covariate():
    X, genes, obs = make_data(0.25)
    scores, _ = score_cells(X, genes, GENE_SETS)
    per_mouse, _ = summarise_by_mouse(obs, scores)
    per_mouse.loc[per_mouse.index[::2], "sex"] = "female"
    per_mouse.loc[0, "n_cells"] = 5
    t = run_age_tests(per_mouse, MEASURES)
    assert (t["n_mice"] == len(per_mouse) - 1).all()
    assert t["ols_model"].str.contains("C(sex)", regex=False).all()


def test_null_is_flat():
    t, _ = run(effect=0.0)
    assert abs(t.loc["mgc4_no_oligo", "spearman_rho"]) < 0.7


if __name__ == "__main__":
    test_parse_age_months()
    test_detects_planted_effect()
    test_exclusion_and_sex_covariate()
    test_null_is_flat()
    print(run(0.25)[0][["n_mice", "spearman_rho", "q_spearman", "age_coef", "p_ols", "q_ols"]])
    print("ok")
