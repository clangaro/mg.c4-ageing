"""Per-mouse measures and high-cell comparison of the signature analysis on synthetic counts."""

import numpy as np
import pandas as pd

from mgc4_ageing.agetests import run_age_tests
from mgc4_ageing.analyse import (
    SET_NAMES,
    compare_age_tests,
    high_cells_table,
    per_mouse_measures,
)
from mgc4_ageing.genesets import DAM_CORE, MICROGLIA_IDENTITY
from mgc4_ageing.score import log_normalise, score_cells

OLIGO_GENES = [f"Oligo{i}" for i in range(10)]
OTHER_GENES = [f"Astro{i}" for i in range(10)]
MICROGLIAL_GENES = [f"Micro{i}" for i in range(10)]
GENE_SETS = {
    "signature": OLIGO_GENES + OTHER_GENES + MICROGLIAL_GENES,
    "signature_oligo": OLIGO_GENES,
    "signature_other": OTHER_GENES,
    "signature_microglial": MICROGLIAL_GENES,
    "dam_core": DAM_CORE,
}
MEASURES = [f"{name}_{kind}" for name in SET_NAMES for kind in ("score", "frac_high")]


def make_cells(effect: float, seed: int = 2) -> tuple[pd.DataFrame, object, list[str]]:
    """Simulate cells where the share with raised microglial-part expression grows
    with age by `effect` per 24 months."""
    rng = np.random.default_rng(seed)
    genes = (
        OLIGO_GENES
        + OTHER_GENES
        + MICROGLIAL_GENES
        + DAM_CORE
        + MICROGLIA_IDENTITY
        + [f"G{i}" for i in range(600)]
    )
    base_rate = rng.gamma(0.6, 1.0, len(genes))
    counts, obs = [], []
    for age in (3, 18, 24):
        for mouse in range(4):
            sex = "female" if mouse % 2 and age < 24 else "male"
            for _ in range(150):
                rate = base_rate.copy()
                if rng.random() < 0.05 + effect * age / 24:
                    for gene in MICROGLIAL_GENES:
                        rate[genes.index(gene)] *= 6
                counts.append(rng.poisson(rate * 3))
                obs.append(
                    {
                        "assay": "Smart-seq2",
                        "donor_id": f"{age}_{mouse}",
                        "age_months": float(age),
                        "sex": sex,
                    }
                )
    counts = np.array(counts)
    scores, _ = score_cells(counts, genes, GENE_SETS)
    cells = pd.concat([pd.DataFrame(obs), scores], axis=1)
    return cells, log_normalise(counts), genes


def test_detects_planted_microglial_effect():
    cells, _, _ = make_cells(effect=0.25)
    age_tests = run_age_tests(per_mouse_measures(cells, SET_NAMES), MEASURES)
    age_tests = age_tests.set_index("measure")
    assert age_tests.loc["signature_microglial_frac_high", "spearman_rho"] > 0.7
    assert age_tests.loc["signature_microglial_score", "q_ols"] < 0.05
    assert abs(age_tests.loc["signature_oligo_score", "spearman_rho"]) < 0.6
    assert abs(age_tests.loc["signature_other_score", "spearman_rho"]) < 0.6
    assert age_tests["ols_model"].str.contains("C(sex)", regex=False).all()


def test_null_is_flat():
    cells, _, _ = make_cells(effect=0.0)
    age_tests = run_age_tests(per_mouse_measures(cells, SET_NAMES), MEASURES)
    assert (
        abs(age_tests.set_index("measure").loc["signature_microglial_score", "spearman_rho"]) < 0.7
    )


def test_high_cells_table():
    cells, normalised, genes = make_cells(effect=0.25)
    table = high_cells_table(cells, normalised, genes)
    assert set(table["group"]) == {"signature_microglial_high", "other"}
    assert table.groupby("age_months")["n_cells"].sum().tolist() == [600, 600, 600]
    assert {*MICROGLIA_IDENTITY, "signature_oligo", "dam_core"} <= set(table.columns)


def test_compare_age_tests_keeps_measures_from_both_tables():
    before = pd.DataFrame(
        {
            "measure": ["signature_score", "signature_non_oligo_score"],
            "spearman_rho": [0.5, 0.1],
            "q_spearman": [0.1, 0.8],
            "age_coef": [1.0, 0.0],
            "q_ols": [0.2, 0.9],
        }
    )
    after = before.assign(measure=["signature_score", "signature_microglial_score"])
    comparison = compare_age_tests(before, after)
    assert comparison["measure"].tolist() == [
        "signature_score",
        "signature_non_oligo_score",
        "signature_microglial_score",
    ]
    assert comparison.loc[0, "spearman_rho_after"] == 0.5
    assert np.isnan(comparison.loc[1, "spearman_rho_after"])
    assert np.isnan(comparison.loc[2, "spearman_rho_before"])
