"""Download brain microglia from Tabula Muris Senis via the CZ CELLxGENE Census.

Usage:
    python -m mgc4_ageing.fetch --out data/tms_microglia.h5ad

Requires network access to the Census (AWS S3). Output is an AnnData file of raw
counts with donor, age, sex, assay and dataset metadata, plus a per-mouse table
in results/mice_summary.csv.
"""

import argparse
import logging
from pathlib import Path

import cellxgene_census
import pandas as pd

from mgc4_ageing.analyse import add_age

logger = logging.getLogger(__name__)

CENSUS_VERSION = "2025-11-08"
# "Brain myeloid cells - A single-cell transcriptomic atlas characterizes ageing
# tissues in the mouse - Smart-seq2". Its cells are flagged is_primary_data=False
# because the "All - Smart-seq2" dataset holds the primary copy, so we select it
# by ID rather than by the primary flag. One dataset, so no cell appears twice.
DATASET_ID = "c08f8441-4a10-4748-872a-e70c0bcccdba"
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
    """donor_id, age_months, sex, n_cells for each mouse."""
    obs = add_age(obs[["donor_id", "development_stage", "sex"]].astype(str).copy())
    by_mouse = obs.groupby("donor_id")
    summary = by_mouse[["age_months", "sex"]].first()
    summary["n_cells"] = by_mouse.size()
    summary = summary.reset_index().sort_values(["age_months", "donor_id"])
    return summary.reset_index(drop=True)


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="data/tms_microglia.h5ad")
    parser.add_argument("--summary", default="results/mice_summary.csv")
    parser.add_argument("--census-version", default=CENSUS_VERSION)
    parser.add_argument("--dataset-id", default=DATASET_ID)
    args = parser.parse_args()
    out_path, summary_path = Path(args.out), Path(args.summary)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.parent.mkdir(parents=True, exist_ok=True)

    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        datasets = census["census_info"]["datasets"].read().concat().to_pandas()
        dataset = datasets[datasets["dataset_id"] == args.dataset_id]
        if dataset.empty:
            raise SystemExit(f"Dataset {args.dataset_id} not in Census {args.census_version}.")
        title = dataset["dataset_title"].iloc[0]
        logger.info(f"Dataset: {args.dataset_id} {title}")

        obs_filter = (
            "cell_type == 'microglial cell' and tissue_general == 'brain' "
            f"and dataset_id == '{args.dataset_id}'"
        )
        adata = cellxgene_census.get_anndata(
            census,
            organism="Mus musculus",
            obs_value_filter=obs_filter,
            obs_column_names=OBS_COLUMNS,
        )

    # Use gene symbols as variable names.
    adata.var_names = adata.var["feature_name"].astype(str).values
    adata.var_names_make_unique()
    adata.obs["dataset_title"] = title
    logger.info(f"{adata}")
    adata.write_h5ad(out_path)
    logger.info(f"saved {out_path}")

    mice = mice_summary(adata.obs)
    print(mice.to_string(index=False))
    mice.to_csv(summary_path, index=False)
    logger.info(f"saved {summary_path}")


if __name__ == "__main__":
    main()
