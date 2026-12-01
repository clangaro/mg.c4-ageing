"""Test whether the mg.C4 signature rises with age in human hippocampal microglia.

Uses single-nucleus RNA from the Zemke et al. human hippocampus multiome study
(GEO GSE278576): 40 neurotypical donors aged 20 to 95. The mg.C4 genes from
Supplementary Data 12 are used as human symbols, without orthology mapping.

Usage:
    python -m mgc4_ageing.human --out results/human/
"""

import argparse
import logging
import resource
import sys
import urllib.request
from collections.abc import Iterable, Sequence
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from mgc4_ageing.agetests import MIN_CELLS, high_flags, run_age_tests
from mgc4_ageing.genesets import DATA_DIR
from mgc4_ageing.score import log_normalise, score_cells
from mgc4_ageing.signature import (
    EXPECTED_GENES,
    SUBCLUSTER,
    SUPPLEMENTARY_XLSX,
    cell_type_split,
    gene_summary,
    load_signature,
)

logger = logging.getLogger(__name__)

GEO_SUPPLEMENTARY_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278576/suppl"
HUMAN_DIR = DATA_DIR / "human"
METADATA_NAME = "GSE278576_hippocampus_RNA_seurat_object_filtered_cells_metadata.tsv"
H5_NAME = "GSE278576_{donor}_raw_feature_bc_matrix.h5"
GENE_EXPRESSION = "Gene Expression"
ASSAY = "10x multiome"
MICROGLIA_SUBCLASS = "Microglia"
OLIGODENDROCYTE_SUBCLASS = "Oligo"
# Brain macrophages are left out of the microglia and of the cell-type split.
MACROPHAGE_SUBCLASS = "Macro"
REFERENCE_AGE_GROUP = "20-39"
MAX_CELLS_PER_SUBCLASS = 2000
SAMPLING_SEED = 0
MIN_MICROGLIA = 100
SET_NAMES = ["signature", "signature_oligo", "signature_other", "signature_microglial"]
PART_OF_SET = {
    "signature_oligo": "oligodendrocyte",
    "signature_other": "other_cell_type",
    "signature_microglial": "microglial",
}
IDENTITY_GENES = ["P2RY12", "TMEM119", "CX3CR1"]


def load_metadata(path: Path) -> pd.DataFrame:
    """Read the cell metadata and add donor_id, barcode, library_tag and sex.

    barcode is the 10x barcode as stored in the donor's h5 file, with the donor
    prefix and any "deep_" library tag removed; library_tag keeps the tag.
    """
    metadata = pd.read_csv(path, sep="\t")
    donor = metadata["orig.ident"].astype(str)
    # The barcode column is spelled "bacrode" in the GEO file. Some donors' barcodes
    # read "<donor>_deep_<barcode>", while their h5 files hold plain barcodes.
    prefixed = metadata["bacrode"].astype(str)
    if not (prefixed.str.split("_").str[0] == donor).all():
        raise ValueError("barcode prefixes do not match orig.ident")
    parts = prefixed.str.split("_", n=1).str[1].str.extract(r"^(?:(deep)_)?(.+)$")
    return metadata.assign(
        donor_id=donor,
        barcode=parts[1],
        library_tag=parts[0].fillna(""),
        sex=metadata["Gender"].astype(str),
    )


def fetch_donor_h5(donor: str, h5_dir: Path, base_url: str = GEO_SUPPLEMENTARY_URL) -> Path:
    """Download one donor's h5 from GEO unless a copy of the same size is present."""
    name = H5_NAME.format(donor=donor)
    path = Path(h5_dir) / name
    request = urllib.request.Request(f"{base_url}/{name}", method="HEAD")
    with urllib.request.urlopen(request) as response:
        remote_size = int(response.headers["Content-Length"])
    if path.exists() and path.stat().st_size == remote_size:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(f"{name}.part")
    logger.info(f"downloading {name}")
    urllib.request.urlretrieve(f"{base_url}/{name}", partial)
    if partial.stat().st_size != remote_size:
        raise OSError(f"{name}: {partial.stat().st_size} bytes, geo lists {remote_size}")
    partial.replace(path)
    return path


def make_unique(names: Sequence[str]) -> list[str]:
    """Append -1, -2, ... to repeated names, as anndata's var_names_make_unique does."""
    seen: dict[str, int] = {}
    unique = []
    for name in names:
        if name in seen:
            seen[name] += 1
            unique.append(f"{name}-{seen[name]}")
        else:
            seen[name] = 0
            unique.append(name)
    return unique


def read_10x_gene_expression(
    path: Path, barcodes: Iterable[str]
) -> tuple[sp.csr_matrix, list[str], list[str]]:
    """Read the Gene Expression counts of selected barcodes from a 10x h5 file.

    Parameters
    ----------
    path
        Cell Ranger feature-barcode matrix in h5 format.
    barcodes
        Barcodes to keep, without any donor prefix.

    Returns
    -------
    counts : sp.csr_matrix
        Cells by genes, rows in the order of `barcodes`.
    barcodes : list of str
        The kept barcodes.
    genes : list of str
        Gene symbols, made unique.

    Raises
    ------
    ValueError
        If any requested barcode is missing from the file.
    """
    wanted = list(barcodes)
    with h5py.File(path, "r") as h5:
        matrix = h5["matrix"]
        n_features, n_barcodes = matrix["shape"][:]
        file_barcodes = matrix["barcodes"][:].astype(str)
        feature_type = matrix["features/feature_type"][:].astype(str)
        names = matrix["features/name"][:].astype(str)
        column_of = pd.Index(file_barcodes).get_indexer(wanted)
        missing = [barcode for barcode, column in zip(wanted, column_of, strict=True) if column < 0]
        if missing:
            raise ValueError(f"{path.name}: {len(missing)} barcodes not found, e.g. {missing[:3]}")
        features_by_barcodes = sp.csc_matrix(
            (matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]),
            shape=(n_features, n_barcodes),
        )
    is_gene = feature_type == GENE_EXPRESSION
    selected = features_by_barcodes[:, column_of].tocsr()[is_gene]
    return selected.T.tocsr(), wanted, make_unique(names[is_gene])


def sample_reference_cells(
    metadata: pd.DataFrame, max_cells: int = MAX_CELLS_PER_SUBCLASS, seed: int = SAMPLING_SEED
) -> pd.Index:
    """Pick up to max_cells cells per non-microglial subclass across donors."""
    rng = np.random.default_rng(seed)
    excluded = {MICROGLIA_SUBCLASS, MACROPHAGE_SUBCLASS}
    chosen = []
    for subclass in sorted(set(metadata["subclass"]) - excluded):
        cells = metadata.index[metadata["subclass"] == subclass]
        take = min(max_cells, len(cells))
        chosen.extend(rng.choice(cells, size=take, replace=False))
    return pd.Index(sorted(chosen))


def per_donor_measures(cells: pd.DataFrame, set_names: Sequence[str]) -> pd.DataFrame:
    """Mean score and fraction of high cells per donor for each gene set.

    High cells score above the 95th percentile of microglia from the reference
    age group.
    """
    high = high_flags(cells, set_names, reference=cells["age_group"] == REFERENCE_AGE_GROUP)
    measures = cells[["assay", "donor_id", "Age", "sex", "age_group"]].copy()
    for name in set_names:
        measures[f"{name}_score"] = cells[name]
        measures[f"{name}_frac_high"] = high[name]
    by_donor = measures.groupby(["assay", "donor_id"], observed=True)
    per_donor = by_donor[["Age", "sex", "age_group"]].first()
    value_columns = [column for column in measures.columns if column.startswith("signature")]
    per_donor = per_donor.join(by_donor[value_columns].mean())
    per_donor["n_cells"] = by_donor.size()
    return per_donor.reset_index()


def high_cells_table(
    cells: pd.DataFrame,
    normalised: sp.spmatrix,
    genes: Sequence[str],
    set_name: str = "signature_microglial",
) -> pd.DataFrame:
    """Compare high cells for one set with all other microglia in each age group.

    Reports mean log-normalised expression of the microglial identity genes, the
    mean oligodendrocyte-part score and the number of donors, pooling cells.
    """
    column_of = {gene: i for i, gene in enumerate(genes)}
    identity = normalised[:, [column_of[gene] for gene in IDENTITY_GENES]].toarray()
    reference = cells["age_group"] == REFERENCE_AGE_GROUP
    is_high = high_flags(cells, [set_name], reference=reference)[set_name]
    grouped = cells.assign(
        group=np.where(is_high, f"{set_name}_high", "other"),
        **{gene: identity[:, i] for i, gene in enumerate(IDENTITY_GENES)},
    ).groupby(["age_group", "group"])
    summary = grouped.agg(
        n_cells=("donor_id", "size"),
        n_donors=("donor_id", "nunique"),
        **{gene: (gene, "mean") for gene in IDENTITY_GENES},
        signature_oligo=("signature_oligo", "mean"),
    )
    return summary.reset_index()


def peak_memory_gb() -> float:
    """Peak resident memory of this process in GB."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # ru_maxrss is in bytes on macOS and in kilobytes on Linux.
    return peak / 1e9 if sys.platform == "darwin" else peak / 1e6


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser(
        description="score human hippocampal microglia (gse278576) for the mg.c4 signature"
    )
    parser.add_argument("--metadata", default=str(HUMAN_DIR / METADATA_NAME))
    parser.add_argument("--h5-dir", default=str(HUMAN_DIR / "h5"))
    parser.add_argument("--signature-xlsx", default=str(SUPPLEMENTARY_XLSX))
    parser.add_argument("--out", default="results/human")
    args = parser.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 200)
    table_format = {"float_format": lambda value: f"{value:.3g}", "index": False}

    metadata = load_metadata(Path(args.metadata))
    logger.info(f"metadata: {len(metadata)} cells from {metadata['donor_id'].nunique()} donors")
    tagged = sorted(metadata.loc[metadata["library_tag"] != "", "donor_id"].unique())
    logger.info(
        f"{len(tagged)} donors have barcodes tagged deep_, matched with the tag removed: "
        f"{', '.join(tagged)}"
    )
    reference_cells = sample_reference_cells(metadata)
    is_reference = metadata.index.isin(reference_cells)
    is_microglia = (metadata["subclass"] == MICROGLIA_SUBCLASS).to_numpy()

    signature = load_signature(Path(args.signature_xlsx))
    if len(signature) != EXPECTED_GENES:
        raise SystemExit(f"expected {EXPECTED_GENES} {SUBCLUSTER} genes, found {len(signature)}")

    genes: list[str] | None = None
    microglia_blocks, microglia_rows = [], []
    reference_blocks, reference_rows = [], []
    signature_columns = None
    for donor in sorted(metadata["donor_id"].unique()):
        donor_cells = metadata[metadata["donor_id"] == donor]
        h5_path = fetch_donor_h5(donor, Path(args.h5_dir))
        # Every metadata cell must be in the file; only microglia and sampled cells are kept.
        keep = donor_cells.index[is_microglia[donor_cells.index] | is_reference[donor_cells.index]]
        counts, _, donor_genes = read_10x_gene_expression(
            h5_path, metadata.loc[donor_cells.index, "barcode"]
        )
        if genes is None:
            genes = donor_genes
            present = [gene for gene in signature["human"] if gene in set(genes)]
            column_of = {gene: i for i, gene in enumerate(genes)}
            signature_columns = [column_of[gene] for gene in present]
        elif donor_genes != genes:
            raise ValueError(f"{donor}: gene list differs from the first donor")
        position = donor_cells.index.get_indexer(keep)
        microglia_here = position[is_microglia[keep]]
        reference_here = position[is_reference[keep]]
        microglia_blocks.append(counts[microglia_here])
        microglia_rows.extend(keep[is_microglia[keep]])
        normalised = log_normalise(counts[reference_here])
        reference_blocks.append(normalised[:, signature_columns])
        reference_rows.extend(keep[is_reference[keep]])
        logger.info(
            f"{donor}: {len(donor_cells)} cells matched, {len(microglia_here)} microglia, "
            f"{len(reference_here)} sampled; peak memory {peak_memory_gb():.2f} gb"
        )

    missing = [gene for gene in signature["human"] if gene not in set(genes)]
    print(f"\nsignature genes in the rna features: {len(present)} of {len(signature)}")
    print(f"missing ({len(missing)}): {', '.join(missing)}")

    microglia_counts = sp.vstack(microglia_blocks).tocsr()
    microglia_meta = metadata.loc[microglia_rows].reset_index(drop=True)
    reference_normalised = sp.vstack(reference_blocks).tocsr()
    reference_subclass = metadata.loc[reference_rows, "subclass"].to_numpy()
    print("\nsampled cells per subclass")
    print(pd.Series(reference_subclass).value_counts().sort_index().to_string())

    microglia_normalised = log_normalise(microglia_counts)
    split = cell_type_split(
        gene_summary(microglia_normalised, genes, present),
        {
            subclass: gene_summary(
                reference_normalised[reference_subclass == subclass], present, present
            )
            for subclass in sorted(set(reference_subclass))
        },
        present,
        oligodendrocyte_label=OLIGODENDROCYTE_SUBCLASS,
    ).rename(columns={"mouse": "gene"})
    split.to_csv(out_dir / "signature_split.csv", index=False)
    logger.info(f"signature genes per part: {split['part'].value_counts().to_dict()}")
    for part in ("oligodendrocyte", "other_cell_type"):
        listed = split[split["part"] == part]
        print(f"\n{part} part ({len(listed)} genes)")
        if part == "oligodendrocyte":
            print(", ".join(listed["gene"]))
        else:
            print(listed[["gene", "enriched_in"]].to_string(index=False))

    gene_sets = {
        "signature": split.loc[split["part"] != "absent", "gene"].tolist(),
        **{
            name: split.loc[split["part"] == part, "gene"].tolist()
            for name, part in PART_OF_SET.items()
        },
    }
    scores, genes_used = score_cells(microglia_counts, genes, gene_sets, seed=0)
    for name, used in genes_used.items():
        logger.info(f"{name}: {len(used)} genes scored")
    cells = pd.concat(
        [microglia_meta[["donor_id", "Age", "sex", "age_group"]].assign(assay=ASSAY), scores],
        axis=1,
    )

    per_donor = per_donor_measures(cells, SET_NAMES)
    donor_counts = metadata.groupby("donor_id").agg(
        n_cells_total=("subclass", "size"),
        oligo_fraction=("subclass", lambda s: (s == OLIGODENDROCYTE_SUBCLASS).mean()),
    )
    per_donor = per_donor.join(donor_counts, on="donor_id").rename(
        columns={"n_cells": "n_microglia"}
    )
    per_donor.to_csv(out_dir / "donor_summary.csv", index=False)
    per_donor = per_donor.rename(columns={"n_microglia": "n_cells"})
    measures = [f"{name}_{kind}" for name in SET_NAMES for kind in ("score", "frac_high")]
    shown = ["assay", "ages", "ols_model"]

    tables = {
        "age_tests.csv": (
            "signature measures vs age, all donors",
            run_age_tests(per_donor, measures, MIN_CELLS, age="Age", unit="donors"),
        ),
        "age_tests_min100.csv": (
            f"signature measures vs age, donors with at least {MIN_MICROGLIA} microglia",
            run_age_tests(per_donor, measures, MIN_MICROGLIA, age="Age", unit="donors"),
        ),
        "age_tests_oligo_adjusted.csv": (
            "signature measures vs age, ols adjusted for the donor's oligo fraction",
            run_age_tests(
                per_donor,
                measures,
                MIN_CELLS,
                age="Age",
                covariates=["oligo_fraction"],
                unit="donors",
            ),
        ),
    }
    for file_name, (title, table) in tables.items():
        table.to_csv(out_dir / file_name, index=False)
        print(f"\n{title}, bh across the {len(measures)} measures")
        print(table.drop(columns=shown).to_string(**table_format))

    high_cells = high_cells_table(cells, microglia_normalised, genes)
    high_cells.to_csv(out_dir / "high_cells.csv", index=False)
    print("\nsignature_microglial-high microglia vs other microglia per age group")
    print(high_cells.to_string(**table_format))
    logger.info(f"peak memory {peak_memory_gb():.2f} gb")


if __name__ == "__main__":
    main()
