"""Reading 10x multiome h5 files and matching GEO metadata barcodes (no network)."""

from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from mgc4_ageing.human import load_metadata, read_10x_gene_expression, sample_reference_cells

BARCODES = ["AAAC-1", "AAAG-1", "AAAT-1", "CCCA-1"]
FEATURES = [
    ("G1", "Gene Expression"),
    ("G2", "Gene Expression"),
    ("chr1:100-200", "Peaks"),
    ("G1", "Gene Expression"),
    ("chr1:300-400", "Peaks"),
]
# Features by barcodes, as Cell Ranger stores them.
COUNTS = np.array(
    [
        [1, 0, 2, 0],
        [0, 3, 0, 1],
        [5, 5, 5, 5],
        [0, 0, 4, 0],
        [7, 0, 0, 7],
    ]
)


@pytest.fixture
def multiome_h5(tmp_path: Path) -> Path:
    path = tmp_path / "GSE278576_hcX_raw_feature_bc_matrix.h5"
    matrix = sp.csc_matrix(COUNTS)
    with h5py.File(path, "w") as h5:
        group = h5.create_group("matrix")
        group["data"] = matrix.data.astype(np.int32)
        group["indices"] = matrix.indices.astype(np.int64)
        group["indptr"] = matrix.indptr.astype(np.int64)
        group["shape"] = np.array(COUNTS.shape, dtype=np.int32)
        group["barcodes"] = np.array(BARCODES, dtype="S")
        features = group.create_group("features")
        features["name"] = np.array([name for name, _ in FEATURES], dtype="S")
        features["feature_type"] = np.array([kind for _, kind in FEATURES], dtype="S")
    return path


def test_read_keeps_gene_expression_and_requested_barcodes(multiome_h5: Path):
    counts, barcodes, genes = read_10x_gene_expression(multiome_h5, ["AAAT-1", "AAAC-1"])
    assert genes == ["G1", "G2", "G1-1"]
    assert barcodes == ["AAAT-1", "AAAC-1"]
    assert counts.toarray().tolist() == [[2, 0, 4], [1, 0, 0]]


def test_read_rejects_missing_barcode(multiome_h5: Path):
    with pytest.raises(ValueError, match="1 barcodes not found"):
        read_10x_gene_expression(multiome_h5, ["AAAC-1", "GGGG-1"])


def test_load_metadata_strips_donor_prefix(tmp_path: Path):
    path = tmp_path / "metadata.tsv"
    pd.DataFrame(
        {
            "bacrode": ["hcX_AAAC-1", "hcX_deep_CCCA-1"],
            "orig.ident": ["hcX", "hcX"],
            "Age": [20, 20],
            "Gender": ["F", "F"],
            "age_group": ["20-39", "20-39"],
            "subclass": ["Microglia", "Oligo"],
        }
    ).to_csv(path, sep="\t", index=False)
    metadata = load_metadata(path)
    assert metadata["barcode"].tolist() == ["AAAC-1", "CCCA-1"]
    assert metadata["library_tag"].tolist() == ["", "deep"]
    assert metadata["donor_id"].tolist() == ["hcX", "hcX"]


def test_load_metadata_rejects_prefix_mismatch(tmp_path: Path):
    path = tmp_path / "metadata.tsv"
    pd.DataFrame(
        {"bacrode": ["hcY_AAAC-1"], "orig.ident": ["hcX"], "Gender": ["F"], "subclass": ["Oligo"]}
    ).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="prefixes"):
        load_metadata(path)


def test_sample_reference_cells_caps_each_subclass():
    metadata = pd.DataFrame(
        {"subclass": ["Microglia"] * 5 + ["Macro"] * 3 + ["Oligo"] * 10 + ["Astro"] * 2}
    )
    chosen = sample_reference_cells(metadata, max_cells=4, seed=1)
    counts = metadata.loc[chosen, "subclass"].value_counts().to_dict()
    assert counts == {"Oligo": 4, "Astro": 2}
    assert chosen.equals(sample_reference_cells(metadata, max_cells=4, seed=1))
