"""Signature selection, orthology mapping and the cell-type split (no network)."""

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from mgc4_ageing.orthology import resolve_hgnc_symbols
from mgc4_ageing.signature import cell_type_split, gene_summary, load_signature, map_signature

FIXTURES = Path(__file__).parent / "fixtures"


def test_load_signature_applies_thresholds():
    signature = load_signature(FIXTURES / "supplementary_data_12_small.xlsx")
    assert signature["human"].tolist() == ["PLP1", "SORT1"]
    assert list(signature.columns) == ["human", "Log2FC", "FDR"]


def test_map_signature_recovers_previous_symbols():
    signature = pd.DataFrame(
        {
            "human": ["PLP1", "SEPT8", "NOTAGENE"],
            "Log2FC": [2.0, 1.5, 1.2],
            "FDR": [0.0, 0.01, 0.02],
        }
    )
    mapped = map_signature(
        signature, FIXTURES / "mgi" / "HOM_MouseHumanSequence.rpt", FIXTURES / "hgnc_small.txt"
    )
    assert mapped["human"].tolist() == ["PLP1", "SEPT8", "NOTAGENE"]
    assert mapped["hgnc_symbol"].tolist() == ["PLP1", "SEPTIN8", "NOTAGENE"]
    assert mapped["symbol_source"].tolist() == ["as given", "previous symbol", "as given"]
    assert mapped["mouse"].tolist() == ["Plp1", "Septin8", ""]
    assert mapped["dropped_reason"].tolist() == ["", "", "not found"]
    assert mapped["hgnc_note"].tolist() == ["", "", "no hgnc match"]


def test_cell_type_split_assigns_parts():
    index = pd.Index(["Plp1", "Gfap", "Cx3cr1", "Mog"], name="mouse")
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
        {"oligodendrocyte": oligodendrocytes, "astrocyte": astrocytes},
        ["Plp1", "Gfap", "Cx3cr1", "Mog", "Car14"],
    )
    parts = dict(zip(split["mouse"], split["part"], strict=True))
    assert parts == {
        "Plp1": "oligodendrocyte",
        "Gfap": "other_cell_type",
        "Cx3cr1": "microglial",
        "Mog": "microglial",
        "Car14": "absent",
    }
    enriched_in = dict(zip(split["mouse"], split["enriched_in"], strict=True))
    assert enriched_in["Plp1"] == "oligodendrocyte;astrocyte"
    assert enriched_in["Gfap"] == "astrocyte"
    assert np.isnan(split.loc[split["mouse"] == "Car14", "mean_microglia"]).all()


def test_resolve_hgnc_symbols():
    resolved = resolve_hgnc_symbols(
        ["SEPT8", "MRP6", "NOTAGENE", "PLP1"], FIXTURES / "hgnc_small.txt"
    ).set_index("symbol")
    assert resolved.loc["SEPT8", "hgnc_symbol"] == "SEPTIN8"
    assert resolved.loc["SEPT8", "symbol_source"] == "previous symbol"
    assert resolved.loc["MRP6", "hgnc_symbol"] == ""
    assert resolved.loc["MRP6", "hgnc_note"] == "ambiguous: ABCC6|S100A12"
    assert resolved.loc["NOTAGENE", "hgnc_note"] == "no hgnc match"
    assert resolved.loc["PLP1", "hgnc_note"] == "approved symbol"


def test_cell_type_split_from_expression_matrices():
    genes = ["Plp1", "Gfap", "P2ry12"]
    # Log-normalised expression, cells by genes.
    microglia = sp.csr_matrix([[0.0, 0.0, 3.0], [0.2, 0.0, 2.5], [0.0, 0.1, 3.5], [0.0, 0.0, 3.0]])
    oligodendrocytes = sp.csr_matrix([[2.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    astrocytes = sp.csr_matrix(
        [[0.0, 2.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    )
    split = cell_type_split(
        gene_summary(microglia, genes, genes),
        {
            "oligodendrocyte": gene_summary(oligodendrocytes, genes, genes),
            "astrocyte": gene_summary(astrocytes, genes, genes),
        },
        genes,
    )
    # Gfap: astrocyte mean 0.4 is above twice the microglial 0.025 and 1 of 5 astrocytes
    # (20%) detect it.
    assert split["part"].tolist() == ["oligodendrocyte", "other_cell_type", "microglial"]
    assert split["frac_detected_oligodendrocyte"].round(3).tolist() == [0.667, 0.0, 0.0]
