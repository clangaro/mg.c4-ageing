"""MGI orthology mapping on a small fixture report (no network)."""

from pathlib import Path

import pytest

from mgc4_ageing import orthology
from mgc4_ageing.orthology import map_human_to_mouse
from mgc4_ageing.proxy import load_proxy_gene_sets

FIXTURES = Path(__file__).parent / "fixtures"


def test_map_human_to_mouse():
    mapping, dropped = map_human_to_mouse(
        ["CST7", "CES1", "HLA-A", "NOTAGENE"], FIXTURES / "hom_mouse_human_small.rpt"
    )
    assert mapping == {"CST7": "Cst7"}
    assert dict(dropped) == {
        "CES1": "one-to-many",
        "HLA-A": "many-to-many",
        "NOTAGENE": "not found",
    }


def test_load_proxy_gene_sets_uses_cached_report(monkeypatch: pytest.MonkeyPatch):
    def no_download(*args, **kwargs):
        raise AssertionError("tried to download the MGI report")

    monkeypatch.setattr(orthology.urllib.request, "urlretrieve", no_download)
    gene_sets = load_proxy_gene_sets(FIXTURES / "mgi")
    assert len(gene_sets["mgc4"]) == 9
    assert gene_sets["mgc4_no_oligo"] == ["Slc24a3", "Lat2", "Cst7", "Ctsc", "Dusp5", "Brf2"]
    assert gene_sets["mgc4_plus_sort1"] == [*gene_sets["mgc4"], "Sort1"]
    assert gene_sets["mgc4_direct"] == ["Plp1", "Sox10", "Mapt", "Sort1"]
