"""Signature selection, orthology mapping and the oligodendrocyte split (no network)."""

from pathlib import Path

import numpy as np
import pandas as pd

from mgc4_ageing.signature import load_signature, map_signature, oligodendrocyte_split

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


def test_oligodendrocyte_split():
    microglia = pd.DataFrame(
        {"mean": [0.1, 1.0, 0.1], "frac_detected": [0.05, 0.9, 0.05]},
        index=pd.Index(["Plp1", "Sort1", "Mog"], name="mouse"),
    )
    oligodendrocytes = pd.DataFrame(
        {"mean": [3.0, 1.5, 0.5], "frac_detected": [0.95, 0.8, 0.1]},
        index=pd.Index(["Plp1", "Sort1", "Mog"], name="mouse"),
    )
    split = oligodendrocyte_split(microglia, oligodendrocytes, ["Plp1", "Sort1", "Mog", "Car14"])
    groups = dict(zip(split["mouse"], split["group"], strict=True))
    assert groups == {
        "Plp1": "oligodendrocyte",
        "Sort1": "non_oligodendrocyte",
        "Mog": "non_oligodendrocyte",
        "Car14": "absent",
    }
    assert np.isnan(split.loc[split["mouse"] == "Car14", "mean_microglia"]).all()
