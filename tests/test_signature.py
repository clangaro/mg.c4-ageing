"""Signature selection and the cell-type split (no network)."""

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from mgc4_ageing.signature import cell_type_split, gene_summary, load_signature

FIXTURES = Path(__file__).parent / "fixtures"


def test_load_signature_applies_thresholds():
    signature = load_signature(FIXTURES / "supplementary_data_12_small.xlsx")
    assert signature["human"].tolist() == ["PLP1", "SORT1"]
    assert list(signature.columns) == ["human", "Log2FC", "FDR"]


def test_cell_type_split_assigns_parts():
    index = pd.Index(["PLP1", "GFAP", "CX3CR1", "MOG"], name="gene")
    microglia = pd.DataFrame(
        {"mean": [0.1, 0.1, 3.0, 0.1], "frac_detected": [0.05, 0.05, 0.99, 0.05]}, index=index
    )
    oligodendrocytes = pd.DataFrame(
        {"mean": [3.0, 0.1, 0.1, 0.5], "frac_detected": [0.95, 0.05, 0.05, 0.1]}, index=index
    )
    astrocytes = pd.DataFrame(
        {"mean": [2.0, 2.5, 0.1, 0.1], "frac_detected": [0.5, 0.9, 0.05, 0.05]}, index=index
    )
    split = cell_type_split(
        microglia,
        {"Oligo": oligodendrocytes, "Astro": astrocytes},
        ["PLP1", "GFAP", "CX3CR1", "MOG", "CA14"],
        oligodendrocyte_label="Oligo",
    )
    parts = dict(zip(split["gene"], split["part"], strict=True))
    assert parts == {
        "PLP1": "oligodendrocyte",
        "GFAP": "other_cell_type",
        "CX3CR1": "microglial",
        "MOG": "microglial",
        "CA14": "absent",
    }
    enriched_in = dict(zip(split["gene"], split["enriched_in"], strict=True))
    assert enriched_in["PLP1"] == "Oligo;Astro"
    assert enriched_in["GFAP"] == "Astro"
    assert np.isnan(split.loc[split["gene"] == "CA14", "mean_microglia"]).all()


def test_cell_type_split_from_expression_matrices():
    genes = ["PLP1", "GFAP", "P2RY12"]
    # Log-normalised expression, cells by genes.
    microglia = sp.csr_matrix([[0.0, 0.0, 3.0], [0.2, 0.0, 2.5], [0.0, 0.1, 3.5], [0.0, 0.0, 3.0]])
    oligodendrocytes = sp.csr_matrix([[2.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    astrocytes = sp.csr_matrix(
        [[0.0, 2.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    )
    split = cell_type_split(
        gene_summary(microglia, genes, genes),
        {
            "Oligo": gene_summary(oligodendrocytes, genes, genes),
            "Astro": gene_summary(astrocytes, genes, genes),
        },
        genes,
        oligodendrocyte_label="Oligo",
    )
    # GFAP: astrocyte mean 0.4 is above twice the microglial 0.025 and 1 of 5 astrocytes
    # (20%) detect it.
    assert split["part"].tolist() == ["oligodendrocyte", "other_cell_type", "microglial"]
    assert split["frac_detected_Oligo"].round(3).tolist() == [0.667, 0.0, 0.0]
