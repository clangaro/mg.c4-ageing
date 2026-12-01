"""The mg.C4 marker signature from Supplementary Data 12 of Han, Rexach et al. 2026.

Supplementary Data 12 lists ArchR gene scores from snATAC-seq for 50 subclusters,
each compared with the other subclusters of its cell type.

Usage:
    python -m mgc4_ageing.signature --out results/
"""

import argparse
import logging
from collections.abc import Sequence
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

from mgc4_ageing.analyse import add_age, run_age_tests, score_cells
from mgc4_ageing.followup import high_flags
from mgc4_ageing.genesets import DAM_CORE, DATA_DIR
from mgc4_ageing.orthology import fetch_mgi_report, map_human_to_mouse
from mgc4_ageing.score import log_normalise

logger = logging.getLogger(__name__)

SUPPLEMENTARY_XLSX = DATA_DIR / "41467_2026_73007_MOESM2_ESM.xlsx"
SHEET = "12"
HEADER_ROW = 2
SUBCLUSTER = "mg.C4"
MAX_FDR = 0.05
MIN_LOG2FC = 1.0
EXPECTED_GENES = 508
MIN_FOLD_OVER_MICROGLIA = 2.0
MIN_DETECTION_IN_OLIGODENDROCYTES = 0.2
SET_NAMES = ["signature", "signature_oligo", "signature_non_oligo"]
MICROGLIA_IDENTITY = ["P2ry12", "Tmem119", "Cx3cr1"]


def load_signature(
    xlsx_path: Path,
    subcluster: str = SUBCLUSTER,
    max_fdr: float = MAX_FDR,
    min_log2fc: float = MIN_LOG2FC,
) -> pd.DataFrame:
    """Read the marker genes of one subcluster that pass the FDR and Log2FC cut-offs.

    Returns
    -------
    pd.DataFrame
        Columns human, Log2FC and FDR, sorted by decreasing Log2FC.
    """
    table = pd.read_excel(xlsx_path, sheet_name=SHEET, header=HEADER_ROW)
    keep = (table["subC"] == subcluster) & (table["FDR"] <= max_fdr)
    keep &= table["Log2FC"] >= min_log2fc
    signature = table.loc[keep, ["name", "Log2FC", "FDR"]].rename(columns={"name": "human"})
    return signature.sort_values("Log2FC", ascending=False, kind="stable").reset_index(drop=True)


def map_signature(signature: pd.DataFrame, report_path: Path) -> pd.DataFrame:
    """Add the 1:1 mouse orthologue of each human gene, or the reason it has none.

    Returns
    -------
    pd.DataFrame
        Columns human, mouse, Log2FC, FDR and dropped_reason. mouse is empty for
        dropped genes and dropped_reason is empty for mapped ones.
    """
    mapping, dropped = map_human_to_mouse(signature["human"], report_path)
    reasons = dict(dropped)
    mapped = signature.assign(
        mouse=signature["human"].map(mapping).fillna(""),
        dropped_reason=signature["human"].map(reasons).fillna(""),
    )
    return mapped[["human", "mouse", "Log2FC", "FDR", "dropped_reason"]]


def gene_summary(
    normalised: sp.spmatrix, var_names: Sequence[str], genes: Sequence[str]
) -> pd.DataFrame:
    """Mean log-normalised expression and fraction of cells with any reads, per gene."""
    column_of = {gene: i for i, gene in enumerate(var_names)}
    present = [gene for gene in genes if gene in column_of]
    columns = normalised[:, [column_of[gene] for gene in present]]
    return pd.DataFrame(
        {
            "mean": np.asarray(columns.mean(axis=0)).ravel(),
            "frac_detected": np.asarray((columns > 0).mean(axis=0)).ravel(),
        },
        index=pd.Index(present, name="mouse"),
    )


def oligodendrocyte_split(
    microglia: pd.DataFrame,
    oligodendrocytes: pd.DataFrame,
    genes: Sequence[str],
    min_fold: float = MIN_FOLD_OVER_MICROGLIA,
    min_detection: float = MIN_DETECTION_IN_OLIGODENDROCYTES,
) -> pd.DataFrame:
    """Assign each gene to the oligodendrocyte or non-oligodendrocyte part.

    A gene is oligodendrocyte-enriched when its mean log-normalised expression in
    oligodendrocytes is at least min_fold times that in microglia and it is detected
    in at least min_detection of oligodendrocytes.

    Parameters
    ----------
    microglia, oligodendrocytes
        Output of gene_summary for each cell type.
    genes
        Mouse symbols to assign.

    Returns
    -------
    pd.DataFrame
        One row per gene with both summaries and a group column: "oligodendrocyte",
        "non_oligodendrocyte", or "absent" for genes missing from either dataset.
    """
    split = pd.DataFrame({"mouse": list(genes)})
    split = split.join(microglia.add_suffix("_microglia"), on="mouse")
    split = split.join(oligodendrocytes.add_suffix("_oligodendrocyte"), on="mouse")
    absent = split[["mean_microglia", "mean_oligodendrocyte"]].isna().any(axis=1)
    enriched = (split["mean_oligodendrocyte"] >= min_fold * split["mean_microglia"]) & (
        split["frac_detected_oligodendrocyte"] >= min_detection
    )
    split["group"] = np.where(
        absent, "absent", np.where(enriched, "oligodendrocyte", "non_oligodendrocyte")
    )
    return split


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
    set_name: str = "signature_non_oligo",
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


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser(
        description="score tms microglia for the mg.c4 signature and test it against age"
    )
    parser.add_argument("--h5ad", default="data/tms_microglia.h5ad")
    parser.add_argument("--oligodendrocytes-h5ad", default="data/tms_oligodendrocytes.h5ad")
    parser.add_argument("--signature-xlsx", default=str(SUPPLEMENTARY_XLSX))
    parser.add_argument("--out", default="results")
    args = parser.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 200)
    table_format = {"float_format": lambda value: f"{value:.3g}", "index": False}

    signature = load_signature(Path(args.signature_xlsx))
    if len(signature) != EXPECTED_GENES:
        raise SystemExit(f"expected {EXPECTED_GENES} {SUBCLUSTER} genes, found {len(signature)}")
    mapping = map_signature(signature, fetch_mgi_report(DATA_DIR))
    mapped = mapping[mapping["mouse"] != ""]
    dropped = mapping[mapping["mouse"] == ""]
    logger.info(f"signature: {len(mapped)} of {len(mapping)} genes mapped 1:1 to mouse")
    print(f"\ndropped genes ({len(dropped)})")
    print(dropped[["human", "dropped_reason"]].to_string(index=False))
    mapping.to_csv(out_dir / "signature_mapping.csv", index=False)
    mapped[["human", "mouse", "Log2FC", "FDR"]].to_csv(
        DATA_DIR / "mgc4_signature_mouse.csv", index=False
    )

    microglia = anndata.read_h5ad(args.h5ad)
    oligodendrocytes = anndata.read_h5ad(args.oligodendrocytes_h5ad)
    microglia_normalised = log_normalise(microglia.X)
    split = oligodendrocyte_split(
        gene_summary(microglia_normalised, list(microglia.var_names), mapped["mouse"]),
        gene_summary(
            log_normalise(oligodendrocytes.X), list(oligodendrocytes.var_names), mapped["mouse"]
        ),
        mapped["mouse"],
    )
    split.insert(0, "human", mapped["human"].values)
    split.to_csv(out_dir / "oligo_split.csv", index=False)
    group_counts = split["group"].value_counts()
    logger.info(f"signature genes per group: {group_counts.to_dict()}")
    oligo_genes = split.loc[split["group"] == "oligodendrocyte", "mouse"].tolist()
    non_oligo_genes = split.loc[split["group"] == "non_oligodendrocyte", "mouse"].tolist()
    print(f"\noligodendrocyte part ({len(oligo_genes)} genes)")
    print(", ".join(oligo_genes))

    gene_sets = {
        "signature": oligo_genes + non_oligo_genes,
        "signature_oligo": oligo_genes,
        "signature_non_oligo": non_oligo_genes,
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
    print("\nsignature measures vs age, all mice, bh across the 6 measures")
    print(age_tests.drop(columns=["assay", "ages", "ols_model"]).to_string(**table_format))

    males = cells[cells["sex"] == "male"].reset_index(drop=True)
    per_mouse_males = per_mouse_measures(males, SET_NAMES)
    age_tests_males = run_age_tests(per_mouse_males, measures)
    age_tests_males.to_csv(out_dir / "age_tests_males.csv", index=False)
    print(
        f"\nsignature measures vs age, {males['donor_id'].nunique()} male mice, "
        "thresholds from 3-month male cells, bh across the 6 measures"
    )
    print(age_tests_males.drop(columns=["assay", "ages", "ols_model"]).to_string(**table_format))

    high_cells = high_cells_table(cells, microglia_normalised, list(microglia.var_names))
    high_cells.to_csv(out_dir / "high_cells.csv", index=False)
    print("\nsignature_non_oligo-high cells vs other cells per age group")
    print(high_cells.to_string(**table_format))


if __name__ == "__main__":
    main()
