"""Download Tabula Muris Senis brain microglia from the CZ CELLxGENE Census.

Usage:
    python -m mgc4_ageing.fetch --out data/tms_microglia.h5ad

Writes AnnData files of raw counts with cell metadata for the microglia and the
oligodendrocytes, and a table of the mice that gave microglia.
"""

import argparse
import logging
from pathlib import Path

import anndata
import cellxgene_census
import pandas as pd

from mgc4_ageing.analyse import add_age

logger = logging.getLogger(__name__)

CENSUS_VERSION = "2025-11-08"
# Tabula Muris Senis "Brain myeloid cells", Smart-seq2. Census flags its cells
# is_primary_data=False; the primary copies are in the "All - Smart-seq2" dataset.
DATASET_ID = "c08f8441-4a10-4748-872a-e70c0bcccdba"
# Tabula Muris Senis "Brain non-myeloid cells", Smart-seq2, also flagged
# is_primary_data=False.
NON_MYELOID_DATASET_ID = "66ff82b4-9380-469c-bc4b-cfa08eacd325"
MICROGLIA_LABEL = "microglial cell"
# The mature label; "oligodendrocyte precursor cell" is a separate label.
OLIGODENDROCYTE_LABEL = "oligodendrocyte"
OBS_COLUMNS = [
    "dataset_id",
    "donor_id",
    "development_stage",
    "sex",
    "assay",
    "tissue",
    "cell_type",
    "is_primary_data",
]


def mice_summary(obs: pd.DataFrame) -> pd.DataFrame:
    """Tabulate donor_id, age_months, sex and n_cells per mouse, sorted by age."""
    obs = add_age(obs[["donor_id", "development_stage", "sex"]].astype(str).copy())
    by_mouse = obs.groupby("donor_id")
    summary = by_mouse[["age_months", "sex"]].first()
    summary["n_cells"] = by_mouse.size()
    summary = summary.reset_index().sort_values(["age_months", "donor_id"])
    return summary.reset_index(drop=True)


def fetch_cells(
    census: "cellxgene_census.soma.Collection", dataset_id: str, cell_type: str
) -> anndata.AnnData:
    """Read the brain cells of one cell type from one Census dataset, with gene
    symbols as var_names."""
    datasets = census["census_info"]["datasets"].read().concat().to_pandas()
    dataset = datasets[datasets["dataset_id"] == dataset_id]
    if dataset.empty:
        raise SystemExit(f"dataset {dataset_id} not in this census")
    title = dataset["dataset_title"].iloc[0]
    logger.info(f"dataset {dataset_id}: {title}")
    obs_filter = (
        f"cell_type == '{cell_type}' and tissue_general == 'brain' and dataset_id == '{dataset_id}'"
    )
    adata = cellxgene_census.get_anndata(
        census,
        organism="Mus musculus",
        obs_value_filter=obs_filter,
        obs_column_names=OBS_COLUMNS,
    )
    adata.var_names = adata.var["feature_name"].astype(str).values
    adata.var_names_make_unique()
    adata.obs["dataset_title"] = title
    logger.info(f"{adata}")
    return adata


def cell_type_counts(census: "cellxgene_census.soma.Collection", dataset_id: str) -> pd.Series:
    obs = (
        census["census_data"]["mus_musculus"]
        .obs.read(value_filter=f"dataset_id == '{dataset_id}'", column_names=["cell_type"])
        .concat()
        .to_pandas()
    )
    return obs["cell_type"].astype(str).value_counts()


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser(
        description="download tms brain microglia and oligodendrocytes from the census"
    )
    parser.add_argument("--out", default="data/tms_microglia.h5ad")
    parser.add_argument("--oligodendrocytes-out", default="data/tms_oligodendrocytes.h5ad")
    parser.add_argument("--summary", default="results/mice_summary.csv")
    parser.add_argument("--census-version", default=CENSUS_VERSION)
    parser.add_argument("--dataset-id", default=DATASET_ID)
    parser.add_argument("--non-myeloid-dataset-id", default=NON_MYELOID_DATASET_ID)
    args = parser.parse_args()
    out_path = Path(args.out)
    oligodendrocytes_path = Path(args.oligodendrocytes_out)
    summary_path = Path(args.summary)
    for path in (out_path, oligodendrocytes_path, summary_path):
        path.parent.mkdir(parents=True, exist_ok=True)

    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        microglia = fetch_cells(census, args.dataset_id, MICROGLIA_LABEL)
        cell_types = cell_type_counts(census, args.non_myeloid_dataset_id)
        print(f"cell types in {args.non_myeloid_dataset_id}:")
        print(cell_types.to_string())
        oligodendrocytes = fetch_cells(census, args.non_myeloid_dataset_id, OLIGODENDROCYTE_LABEL)

    microglia.write_h5ad(out_path)
    logger.info(f"saved {out_path}")
    oligodendrocytes.write_h5ad(oligodendrocytes_path)
    logger.info(f"saved {oligodendrocytes_path}")

    mice = mice_summary(microglia.obs)
    print(mice.to_string(index=False))
    mice.to_csv(summary_path, index=False)
    logger.info(f"saved {summary_path}")


if __name__ == "__main__":
    main()
