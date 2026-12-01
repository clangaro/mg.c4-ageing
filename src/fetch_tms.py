"""Download brain microglia from Tabula Muris Senis via the CZ CELLxGENE Census.

Usage:
    python src/fetch_tms.py --out data/tms_microglia.h5ad

Requires network access to the Census (AWS S3). Output is an AnnData file of raw
counts with donor, age, sex, assay and dataset metadata, plus a per-mouse table
in results/mice_summary.csv.
"""

import argparse
import os
import sys

import cellxgene_census

sys.path.insert(0, os.path.dirname(__file__))
from analyse import add_age  # noqa: E402

CENSUS_VERSION = "2025-11-08"
# "Brain myeloid cells - A single-cell transcriptomic atlas characterizes ageing
# tissues in the mouse - Smart-seq2". Its cells are flagged is_primary_data=False
# because the "All - Smart-seq2" dataset holds the primary copy, so we select it
# by ID rather than by the primary flag. One dataset, so no cell appears twice.
DATASET_ID = "c08f8441-4a10-4748-872a-e70c0bcccdba"


def mice_summary(obs):
    """donor_id, age_months, sex, n_cells for each mouse."""
    obs = add_age(obs[["donor_id", "development_stage", "sex"]].astype(str).copy())
    g = obs.groupby("donor_id")
    out = g[["age_months", "sex"]].first()
    out["n_cells"] = g.size()
    return out.reset_index().sort_values(["age_months", "donor_id"]).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/tms_microglia.h5ad")
    ap.add_argument("--summary", default="results/mice_summary.csv")
    ap.add_argument("--census-version", default=CENSUS_VERSION)
    ap.add_argument("--dataset-id", default=DATASET_ID)
    args = ap.parse_args()
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    os.makedirs(os.path.dirname(args.summary) or ".", exist_ok=True)

    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        datasets = census["census_info"]["datasets"].read().concat().to_pandas()
        ds = datasets[datasets["dataset_id"] == args.dataset_id]
        if ds.empty:
            raise SystemExit(f"Dataset {args.dataset_id} not in Census {args.census_version}.")
        title = ds["dataset_title"].iloc[0]
        print("Dataset:", args.dataset_id, title)

        flt = (
            "cell_type == 'microglial cell' and tissue_general == 'brain' "
            f"and dataset_id == '{args.dataset_id}'"
        )
        adata = cellxgene_census.get_anndata(
            census,
            organism="Mus musculus",
            obs_value_filter=flt,
            obs_column_names=[
                "dataset_id", "donor_id", "development_stage", "sex",
                "assay", "tissue", "cell_type", "is_primary_data",
            ],
        )

    # Use gene symbols as variable names.
    adata.var_names = adata.var["feature_name"].astype(str).values
    adata.var_names_make_unique()
    adata.obs["dataset_title"] = title
    print(adata)
    adata.write_h5ad(args.out)
    print("saved", args.out)

    mice = mice_summary(adata.obs)
    print(mice.to_string(index=False))
    mice.to_csv(args.summary, index=False)
    print("saved", args.summary)


if __name__ == "__main__":
    main()
