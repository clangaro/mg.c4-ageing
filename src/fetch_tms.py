"""Download brain microglia from Tabula Muris Senis via the CZ CELLxGENE Census.

Usage:
    python src/fetch_tms.py --out data/tms_microglia.h5ad

Requires network access to the Census (AWS S3). Output is an AnnData file of raw
counts with donor, age, sex, assay and dataset metadata.
"""

import argparse
import os

import cellxgene_census


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/tms_microglia.h5ad")
    ap.add_argument("--census-version", default="2025-11-08")
    args = ap.parse_args()
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)

    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        datasets = census["census_info"]["datasets"].read().concat().to_pandas()
        tms = datasets[datasets["collection_name"].str.contains("Tabula Muris Senis", case=False, na=False)]
        if tms.empty:
            raise SystemExit("No Tabula Muris Senis datasets found in this Census version.")
        print("Tabula Muris Senis datasets:")
        print(tms[["dataset_id", "dataset_title"]].to_string(index=False))

        ids = ", ".join(f"'{d}'" for d in tms["dataset_id"])
        flt = (
            # is_primary_data drops the copies of the same cells held in the
            # "All" Tabula Muris Senis datasets, so no cell is counted twice.
            "cell_type == 'microglial cell' and tissue_general == 'brain' "
            f"and is_primary_data == True and dataset_id in [{ids}]"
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
    titles = dict(zip(tms["dataset_id"], tms["dataset_title"]))
    adata.obs["dataset_title"] = adata.obs["dataset_id"].map(titles)
    print(adata)
    print(adata.obs.groupby(["dataset_title", "development_stage"], observed=True).size())
    adata.write_h5ad(args.out)
    print("saved", args.out)


if __name__ == "__main__":
    main()
