"""Pipeline checks on synthetic counts with a planted age effect in mg.C4 genes."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mgc4_ageing.analyse import (
    ANALYSED_SETS,
    add_age,
    contamination_check,
    parse_age_months,
    run_age_tests,
    score_cells,
    summarise_by_mouse,
)
from mgc4_ageing.genesets import load_gene_sets

ALL_GENE_SETS = load_gene_sets(Path(__file__).parent / "fixtures" / "mgi")
GENE_SETS = {name: ALL_GENE_SETS[name] for name in ANALYSED_SETS}
MEASURES = [*GENE_SETS, "frac_mgc4_high"]
AGES = [3, 18, 24]
MICE_PER_AGE = 4
CELLS_PER_MOUSE = 150


def census_stage(age: int) -> str:
    # Census gives the oldest Tabula Muris Senis mice one open-ended stage.
    return "20-month-old stage and over" if age >= 20 else f"{age}-month-old stage"


def make_data(effect: float, seed: int = 1) -> tuple[np.ndarray, list[str], pd.DataFrame]:
    """Simulate Poisson counts where the share of cells with raised mgc4_no_oligo
    expression grows with age by `effect` per 24 months."""
    rng = np.random.default_rng(seed)
    named_genes = sorted({gene for genes in GENE_SETS.values() for gene in genes})
    genes = named_genes + [f"G{i}" for i in range(600)]
    base_rate = rng.gamma(0.6, 1.0, len(genes))
    counts, obs = [], []
    for age in AGES:
        for mouse in range(MICE_PER_AGE):
            for _ in range(CELLS_PER_MOUSE):
                rate = base_rate.copy()
                if rng.random() < 0.05 + effect * age / 24:
                    for gene in GENE_SETS["mgc4_no_oligo"]:
                        rate[genes.index(gene)] *= 6
                counts.append(rng.poisson(rate * 3))
                obs.append(
                    {
                        "donor_id": f"{age}_{mouse}_M",
                        "development_stage": census_stage(age),
                        "sex": "male",
                        "assay": "Smart-seq2",
                    }
                )
    return np.array(counts), genes, add_age(pd.DataFrame(obs))


def run_pipeline(effect: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    counts, genes, obs = make_data(effect)
    scores, _ = score_cells(counts, genes, GENE_SETS)
    per_mouse, cells = summarise_by_mouse(obs, scores)
    age_tests = run_age_tests(per_mouse, MEASURES).set_index("measure")
    return age_tests, contamination_check(cells)


def test_parse_age_months():
    assert parse_age_months("24_58_M", "20-month-old stage and over") == 24.0
    assert parse_age_months("3_56_F", "3-month-old stage") == 3.0


@pytest.mark.parametrize(
    ("donor_id", "stage"),
    [
        ("18_45_M", "3-month-old stage"),
        ("m3", "3-month-old stage"),
        ("3_8_M", "3 month-old stage"),
    ],
)
def test_parse_age_months_rejects(donor_id: str, stage: str):
    with pytest.raises(ValueError):
        parse_age_months(donor_id, stage)


def test_detects_planted_effect():
    age_tests, _ = run_pipeline(effect=0.25)
    assert age_tests.loc["mgc4_no_oligo", "spearman_rho"] > 0.7
    assert age_tests.loc["frac_mgc4_high", "spearman_rho"] > 0.7
    assert abs(age_tests.loc["oligo_control", "spearman_rho"]) < 0.6
    assert age_tests.loc["mgc4_no_oligo", "age_ci_low"] > 0
    assert age_tests.loc["mgc4_no_oligo", "q_ols"] < 0.05
    assert (age_tests["q_ols"] >= age_tests["p_ols"]).all()
    assert (age_tests["q_spearman"] >= age_tests["p_spearman"]).all()


def test_exclusion_and_sex_covariate():
    counts, genes, obs = make_data(effect=0.25)
    scores, _ = score_cells(counts, genes, GENE_SETS)
    per_mouse, _ = summarise_by_mouse(obs, scores)
    per_mouse.loc[per_mouse.index[::2], "sex"] = "female"
    per_mouse.loc[0, "n_cells"] = 5
    age_tests = run_age_tests(per_mouse, MEASURES)
    assert (age_tests["n_mice"] == len(per_mouse) - 1).all()
    assert age_tests["ols_model"].str.contains("C(sex)", regex=False).all()


def test_null_is_flat():
    age_tests, _ = run_pipeline(effect=0.0)
    assert abs(age_tests.loc["mgc4_no_oligo", "spearman_rho"]) < 0.7
