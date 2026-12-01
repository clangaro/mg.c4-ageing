"""HGNC lookup of outdated human gene symbols (no network)."""

from pathlib import Path

from mgc4_ageing.hgnc import resolve_hgnc_symbols

FIXTURES = Path(__file__).parent / "fixtures"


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
