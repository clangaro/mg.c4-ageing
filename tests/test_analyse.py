"""Per-mouse measures and high-cell comparison of the signature analysis on synthetic counts."""

import numpy as np
import pandas as pd

from mgc4_ageing.agetests import run_age_tests
from mgc4_ageing.analyse import SET_NAMES, high_cells_table, per_mouse_measures
from mgc4_ageing.genesets import DAM_CORE, MICROGLIA_IDENTITY
from mgc4_ageing.score import log_normalise, score_cells

OLIGO_GENES = [f"Oligo{i}" for i in range(10)]
NON_OLIGO_GENES = [f"Micro{i}" for i in range(10)]
GENE_SETS = {
    "signature": OLIGO_GENES + NON_OLIGO_GENES,
    "signature_oligo": OLIGO_GENES,
    "signature_non_oligo": NON_OLIGO_GENES,
    "dam_core": DAM_CORE,
}
MEASURES = [f"{name}_{kind}" for name in SET_NAMES for kind in ("score", "frac_high")]


def make_cells(effect: float, seed: int = 2) -> tuple[pd.DataFrame, object, list[str]]:
    """Simulate cells where the share with raised non-oligodendrocyte signature
    expression grows with age by `effect` per 24 months."""
    rng = np.random.default_rng(seed)
    genes = (
        OLIGO_GENES
        + NON_OLIGO_GENES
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
                    for gene in NON_OLIGO_GENES:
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


def test_detects_planted_non_oligo_effect():
    cells, _, _ = make_cells(effect=0.25)
    age_tests = run_age_tests(per_mouse_measures(cells, SET_NAMES), MEASURES)
    age_tests = age_tests.set_index("measure")
    assert age_tests.loc["signature_non_oligo_frac_high", "spearman_rho"] > 0.7
    assert age_tests.loc["signature_non_oligo_score", "q_ols"] < 0.05
    assert abs(age_tests.loc["signature_oligo_score", "spearman_rho"]) < 0.6
    assert age_tests["ols_model"].str.contains("C(sex)", regex=False).all()


def test_null_is_flat():
    cells, _, _ = make_cells(effect=0.0)
    age_tests = run_age_tests(per_mouse_measures(cells, SET_NAMES), MEASURES)
    assert (
        abs(age_tests.set_index("measure").loc["signature_non_oligo_score", "spearman_rho"]) < 0.7
    )


def test_high_cells_table():
    cells, normalised, genes = make_cells(effect=0.25)
    table = high_cells_table(cells, normalised, genes)
    assert set(table["group"]) == {"signature_non_oligo_high", "other"}
    assert table.groupby("age_months")["n_cells"].sum().tolist() == [600, 600, 600]
    assert {*MICROGLIA_IDENTITY, "signature_oligo", "dam_core"} <= set(table.columns)
