"""Test whether the non-oligodendrocyte part of the mg.C4 signature rises with age.

Reads the mg.C4 marker genes from Supplementary Data 12 of Han, Rexach et al. 2026,
maps them to mouse, splits them by oligodendrocyte enrichment in Tabula Muris Senis,
scores every microglial cell and tests per-mouse measures against age.

Usage:
    python -m mgc4_ageing.analyse --out results/
"""

import argparse
import logging
from collections.abc import Sequence
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

from mgc4_ageing.ages import add_age
from mgc4_ageing.agetests import high_flags, run_age_tests
from mgc4_ageing.genesets import DAM_CORE, DATA_DIR, MICROGLIA_IDENTITY
from mgc4_ageing.orthology import (
    fetch_hgnc_complete_set,
    fetch_mgi_ensembl_report,
    fetch_mgi_report,
    mouse_ensembl_ids,
)
from mgc4_ageing.score import log_normalise, score_cells
from mgc4_ageing.signature import (
    EXPECTED_GENES,
    MICROGLIA_LABEL,
    MIN_CELLS_PER_TYPE,
    SUBCLUSTER,
    SUPPLEMENTARY_XLSX,
    cell_type_split,
    census_symbols,
    gene_summary,
    load_signature,
    map_signature,
)

logger = logging.getLogger(__name__)

SET_NAMES = ["signature", "signature_oligo", "signature_other", "signature_microglial"]
PART_OF_SET = {
    "signature_oligo": "oligodendrocyte",
    "signature_other": "other_cell_type",
    "signature_microglial": "microglial",
}
COMPARED_COLUMNS = ["spearman_rho", "q_spearman", "age_coef", "q_ols"]


def per_mouse_measures(cells: pd.DataFrame, set_names: Sequence[str]) -> pd.DataFrame:
    """Mean score and fraction of high cells per mouse for each gene set.

    High cells score above the 95th percentile of the youngest cells in `cells`, so a
    subset of mice gets its own thresholds.
    """
    high = high_flags(cells, list(set_names))
    measures = cells[["assay", "donor_id", "age_months", "sex"]].copy()
    for name in set_names:
        measures[f"{name}_score"] = cells[name]
        measures[f"{name}_frac_high"] = high[name]
    by_mouse = measures.groupby(["assay", "donor_id"], observed=True)
    per_mouse = by_mouse[["age_months", "sex"]].first()
    value_columns = [column for column in measures.columns if column.startswith("signature")]
    per_mouse = per_mouse.join(by_mouse[value_columns].mean())
    per_mouse["n_cells"] = by_mouse.size()
    return per_mouse.reset_index()


def high_cells_table(
    cells: pd.DataFrame,
    normalised: sp.spmatrix,
    var_names: Sequence[str],
    set_name: str = "signature_microglial",
) -> pd.DataFrame:
    """Compare high cells for one set with all other cells in each age group.

    Reports mean log-normalised expression of the microglial identity genes and the
    mean signature_oligo and dam_core scores, pooling cells across mice.
    """
    column_of = {gene: i for i, gene in enumerate(var_names)}
    identity = normalised[:, [column_of[gene] for gene in MICROGLIA_IDENTITY]].toarray()
    is_high = high_flags(cells, [set_name])[set_name]
    grouped = cells.assign(
        group=np.where(is_high, f"{set_name}_high", "other"),
        **{gene: identity[:, i] for i, gene in enumerate(MICROGLIA_IDENTITY)},
    ).groupby(["age_months", "group"])
    summary = grouped.agg(
        n_cells=("donor_id", "size"),
        n_mice=("donor_id", "nunique"),
        **{gene: (gene, "mean") for gene in MICROGLIA_IDENTITY},
        signature_oligo=("signature_oligo", "mean"),
        dam_core=("dam_core", "mean"),
    )
    return summary.reset_index()


def compare_age_tests(before: pd.DataFrame, after: pd.DataFrame) -> pd.DataFrame:
    """Put the rho, q-values and age coefficient of two age-test tables side by side.

    Measures present in only one table get empty values for the other.
    """
    columns = ["measure", *COMPARED_COLUMNS]
    merged = before[columns].merge(
        after[columns], on="measure", how="outer", suffixes=("_before", "_after"), sort=False
    )
    order = {}
    for measure in [*before["measure"], *after["measure"]]:
        order.setdefault(measure, len(order))
    return merged.sort_values("measure", key=lambda m: m.map(order)).reset_index(drop=True)


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser(
        description="score tms microglia for the mg.c4 signature and test it against age"
    )
    parser.add_argument("--h5ad", default="data/tms_microglia.h5ad")
    parser.add_argument("--non-myeloid-h5ad", default="data/tms_non_myeloid.h5ad")
    parser.add_argument("--signature-xlsx", default=str(SUPPLEMENTARY_XLSX))
    parser.add_argument("--out", default="results")
    parser.add_argument(
        "--before", help="directory with earlier age_tests.csv and age_tests_males.csv to compare"
    )
    args = parser.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 200)
    table_format = {"float_format": lambda value: f"{value:.3g}", "index": False}

    signature = load_signature(Path(args.signature_xlsx))
    if len(signature) != EXPECTED_GENES:
        raise SystemExit(f"expected {EXPECTED_GENES} {SUBCLUSTER} genes, found {len(signature)}")
    mgi_report = fetch_mgi_report(DATA_DIR)
    mapping = map_signature(signature, mgi_report, fetch_hgnc_complete_set(DATA_DIR))
    microglia = anndata.read_h5ad(args.h5ad)
    non_myeloid = anndata.read_h5ad(args.non_myeloid_h5ad)
    ensembl_of = mouse_ensembl_ids(mgi_report, fetch_mgi_ensembl_report(DATA_DIR))
    in_census = census_symbols(mapping["mouse"], microglia.var, ensembl_of)
    mapping["census_symbol"] = in_census["census_symbol"].values
    mapping["census_match"] = np.where(mapping["mouse"] == "", "", in_census["census_match"])

    mapped = mapping[mapping["mouse"] != ""]
    dropped = mapping[mapping["mouse"] == ""]
    recovered = mapped[mapped["symbol_source"] != "as given"]
    logger.info(f"signature: {len(mapped)} of {len(mapping)} genes mapped 1:1 to mouse")
    print(f"\nrecovered through hgnc symbols ({len(recovered)})")
    print(recovered[["human", "hgnc_symbol", "symbol_source", "mouse"]].to_string(index=False))
    print("\ndropped genes by reason")
    print(dropped["dropped_reason"].value_counts().to_string())
    print(f"\ndropped genes ({len(dropped)})")
    print(dropped[["human", "dropped_reason", "hgnc_note"]].to_string(index=False))
    print("\nmouse genes not found in census by symbol")
    print(
        mapped.loc[
            mapped["census_match"] != "symbol", ["mouse", "census_symbol", "census_match"]
        ].to_string(index=False)
    )
    mapping.to_csv(out_dir / "signature_mapping.csv", index=False)
    mapped[["human", "hgnc_symbol", "mouse", "census_symbol", "Log2FC", "FDR"]].to_csv(
        DATA_DIR / "mgc4_signature_mouse.csv", index=False
    )

    mapped = mapped[mapped["census_symbol"] != ""]
    genes = mapped["census_symbol"]
    microglia_normalised = log_normalise(microglia.X)
    type_counts = non_myeloid.obs["cell_type"].astype(str).value_counts()
    print(f"\ncell types in the non-myeloid dataset ({len(non_myeloid)} cells)")
    print(type_counts.to_string())
    used_types = [
        cell_type
        for cell_type, count in type_counts.items()
        if count >= MIN_CELLS_PER_TYPE and cell_type != MICROGLIA_LABEL
    ]
    logger.info(f"cell types compared with microglia: {', '.join(used_types)}")
    non_myeloid_normalised = log_normalise(non_myeloid.X)
    cell_type_of = non_myeloid.obs["cell_type"].astype(str).values
    split = cell_type_split(
        gene_summary(microglia_normalised, list(microglia.var_names), genes),
        {
            cell_type: gene_summary(
                non_myeloid_normalised[cell_type_of == cell_type],
                list(non_myeloid.var_names),
                genes,
            )
            for cell_type in used_types
        },
        genes,
    )
    split.insert(0, "human", mapped["human"].values)
    split.to_csv(out_dir / "cell_type_split.csv", index=False)
    logger.info(f"signature genes per part: {split['part'].value_counts().to_dict()}")
    other = split[split["part"] == "other_cell_type"]
    print(f"\nother-cell-type part ({len(other)} genes)")
    print(other[["mouse", "enriched_in"]].to_string(index=False))
    oligo_genes = split.loc[split["part"] == "oligodendrocyte", "mouse"].tolist()
    print(f"\noligodendrocyte part ({len(oligo_genes)} genes)")
    print(", ".join(oligo_genes))

    gene_sets = {
        "signature": split.loc[split["part"] != "absent", "mouse"].tolist(),
        **{
            name: split.loc[split["part"] == part, "mouse"].tolist()
            for name, part in PART_OF_SET.items()
        },
        "dam_core": list(DAM_CORE),
    }
    scores, genes_used = score_cells(microglia.X, microglia.var_names, gene_sets, seed=0)
    for name, genes in genes_used.items():
        logger.info(f"{name}: {len(genes)} genes scored")
    obs = microglia.obs[["donor_id", "development_stage", "sex", "assay"]].astype(str)
    cells = pd.concat([add_age(obs.copy()).reset_index(drop=True), scores], axis=1)
    measures = [f"{name}_{kind}" for name in SET_NAMES for kind in ("score", "frac_high")]

    per_mouse = per_mouse_measures(cells, SET_NAMES)
    per_mouse.to_csv(out_dir / "per_mouse.csv", index=False)
    age_tests = run_age_tests(per_mouse, measures)
    age_tests.to_csv(out_dir / "age_tests.csv", index=False)
    print(f"\nsignature measures vs age, all mice, bh across the {len(measures)} measures")
    print(age_tests.drop(columns=["assay", "ages", "ols_model"]).to_string(**table_format))

    males = cells[cells["sex"] == "male"].reset_index(drop=True)
    per_mouse_males = per_mouse_measures(males, SET_NAMES)
    age_tests_males = run_age_tests(per_mouse_males, measures)
    age_tests_males.to_csv(out_dir / "age_tests_males.csv", index=False)
    print(
        f"\nsignature measures vs age, {males['donor_id'].nunique()} male mice, "
        f"thresholds from 3-month male cells, bh across the {len(measures)} measures"
    )
    print(age_tests_males.drop(columns=["assay", "ages", "ols_model"]).to_string(**table_format))

    high_cells = high_cells_table(cells, microglia_normalised, list(microglia.var_names))
    high_cells.to_csv(out_dir / "high_cells.csv", index=False)
    print("\nsignature_microglial-high cells vs other cells per age group")
    print(high_cells.to_string(**table_format))

    if args.before:
        before_dir = Path(args.before)
        comparison = pd.concat(
            [
                compare_age_tests(pd.read_csv(before_dir / "age_tests.csv"), age_tests).assign(
                    mice="all"
                ),
                compare_age_tests(
                    pd.read_csv(before_dir / "age_tests_males.csv"), age_tests_males
                ).assign(mice="male"),
            ],
            ignore_index=True,
        )
        comparison = comparison[["mice", *comparison.columns[:-1]]]
        comparison.to_csv(out_dir / "compare_before_after.csv", index=False)
        print(f"\nage tests before ({before_dir}) and after")
        print(comparison.to_string(**table_format))


if __name__ == "__main__":
    main()
