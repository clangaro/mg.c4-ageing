"""The mg.C4 marker signature from Supplementary Data 12 of Han, Rexach et al. 2026.

Supplementary Data 12 lists ArchR gene scores from snATAC-seq for 50 subclusters,
each compared with the other subclusters of its cell type.
"""

from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from mgc4_ageing.genesets import DATA_DIR
from mgc4_ageing.orthology import map_human_to_mouse, resolve_hgnc_symbols

SUPPLEMENTARY_XLSX = DATA_DIR / "41467_2026_73007_MOESM2_ESM.xlsx"
SHEET = "12"
HEADER_ROW = 2
SUBCLUSTER = "mg.C4"
MAX_FDR = 0.05
MIN_LOG2FC = 1.0
EXPECTED_GENES = 508
MIN_FOLD_OVER_MICROGLIA = 2.0
MIN_DETECTION_IN_CELL_TYPE = 0.2
MIN_CELLS_PER_TYPE = 100
MICROGLIA_LABEL = "microglial cell"
# The mature label; "oligodendrocyte precursor cell" is a separate label.
OLIGODENDROCYTE_LABEL = "oligodendrocyte"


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


def map_signature(signature: pd.DataFrame, report_path: Path, hgnc_path: Path) -> pd.DataFrame:
    """Add the 1:1 mouse orthologue of each human gene, or the reason it has none.

    Symbols that MGI does not know are looked up among HGNC previous and alias
    symbols, and the current symbol is mapped again. A gene whose mouse orthologue is
    already taken by a gene higher in the signature is dropped as a duplicate.

    Returns
    -------
    pd.DataFrame
        Columns human (the symbol in Supplementary Data 12), hgnc_symbol (the symbol
        mapped), symbol_source, mouse, Log2FC, FDR, dropped_reason and hgnc_note.
        mouse is empty for dropped genes and dropped_reason is empty for mapped ones.
    """
    mapping, dropped = map_human_to_mouse(signature["human"], report_path)
    reasons = dict(dropped)
    table = signature.assign(
        hgnc_symbol=signature["human"],
        symbol_source="as given",
        mouse=signature["human"].map(mapping).fillna(""),
        dropped_reason=signature["human"].map(reasons).fillna(""),
        hgnc_note="",
    )

    not_found = table["dropped_reason"] == "not found"
    resolved = resolve_hgnc_symbols(table.loc[not_found, "human"], hgnc_path)
    resolved.index = table.index[not_found]
    table.loc[not_found, "hgnc_note"] = resolved["hgnc_note"]
    updated = resolved[resolved["hgnc_symbol"] != ""]
    remapped, redropped = map_human_to_mouse(updated["hgnc_symbol"], report_path)
    rereasons = dict(redropped)
    table.loc[updated.index, "hgnc_symbol"] = updated["hgnc_symbol"]
    table.loc[updated.index, "symbol_source"] = updated["symbol_source"]
    table.loc[updated.index, "mouse"] = updated["hgnc_symbol"].map(remapped).fillna("")
    table.loc[updated.index, "dropped_reason"] = updated["hgnc_symbol"].map(rereasons).fillna("")

    duplicate = (table["mouse"] != "") & table["mouse"].duplicated()
    table.loc[duplicate, "dropped_reason"] = "duplicate mouse gene"
    table.loc[duplicate, "mouse"] = ""
    columns = ["human", "hgnc_symbol", "symbol_source", "mouse", "Log2FC", "FDR"]
    return table[[*columns, "dropped_reason", "hgnc_note"]]


def census_symbols(
    mouse_genes: Sequence[str], census_var: pd.DataFrame, ensembl_of: dict[str, str]
) -> pd.DataFrame:
    """Find the Census var name of each mouse gene, by symbol or else by Ensembl gene ID.

    Parameters
    ----------
    mouse_genes
        MGI mouse symbols.
    census_var
        Census var table indexed by var name, with a feature_id column.
    ensembl_of
        MGI mouse symbol to Ensembl gene ID.

    Returns
    -------
    pd.DataFrame
        Columns mouse, census_symbol (empty when absent) and census_match ("symbol",
        "ensembl" or "absent").
    """
    name_of_id = dict(zip(census_var["feature_id"].astype(str), census_var.index, strict=True))
    names = set(census_var.index)
    rows = []
    for gene in mouse_genes:
        if gene in names:
            rows.append((gene, gene, "symbol"))
        elif ensembl_of.get(gene) in name_of_id:
            rows.append((gene, name_of_id[ensembl_of[gene]], "ensembl"))
        else:
            rows.append((gene, "", "absent"))
    return pd.DataFrame(rows, columns=["mouse", "census_symbol", "census_match"])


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


def column_label(cell_type: str) -> str:
    """Turn a Census cell type label into a column-name fragment."""
    return "_".join(cell_type.replace(",", " ").replace("-", " ").split())


def cell_type_split(
    microglia: pd.DataFrame,
    cell_types: dict[str, pd.DataFrame],
    genes: Sequence[str],
    min_fold: float = MIN_FOLD_OVER_MICROGLIA,
    min_detection: float = MIN_DETECTION_IN_CELL_TYPE,
    oligodendrocyte_label: str = OLIGODENDROCYTE_LABEL,
) -> pd.DataFrame:
    """Assign each gene to the oligodendrocyte, other-cell-type or microglial part.

    A gene is enriched in a cell type when its mean log-normalised expression there
    is at least min_fold times that in microglia and it is detected in at least
    min_detection of that type's cells. Genes enriched in oligodendrocytes form the
    oligodendrocyte part, genes enriched in any other type form the other-cell-type
    part, and genes enriched in none form the microglial part.

    Parameters
    ----------
    microglia
        Output of gene_summary for microglia.
    cell_types
        Cell type label to the output of gene_summary for that type. One label must
        be oligodendrocyte_label.
    genes
        Mouse symbols to assign.

    Returns
    -------
    pd.DataFrame
        One row per gene with the microglia summary, the mean, detected fraction and
        enrichment flag for each type, enriched_in (types joined by ";") and part:
        "oligodendrocyte", "other_cell_type", "microglial", or "absent" for genes
        missing from any summary.
    """
    split = pd.DataFrame({"mouse": list(genes)})
    split = split.join(microglia.add_suffix("_microglia"), on="mouse")
    absent = split["mean_microglia"].isna()
    enriched = {}
    for cell_type, summary in cell_types.items():
        label = column_label(cell_type)
        split = split.join(summary.add_suffix(f"_{label}"), on="mouse")
        absent |= split[f"mean_{label}"].isna()
        enriched[cell_type] = (split[f"mean_{label}"] >= min_fold * split["mean_microglia"]) & (
            split[f"frac_detected_{label}"] >= min_detection
        )
        split[f"enriched_{label}"] = enriched[cell_type]
    split["enriched_in"] = [
        ";".join(cell_type for cell_type, flags in enriched.items() if flags.iloc[i])
        for i in range(len(split))
    ]
    in_oligodendrocytes = enriched[oligodendrocyte_label]
    in_other = pd.concat(
        [flags for cell_type, flags in enriched.items() if cell_type != oligodendrocyte_label],
        axis=1,
    ).any(axis=1)
    split["part"] = np.select(
        [absent, in_oligodendrocytes, in_other],
        ["absent", "oligodendrocyte", "other_cell_type"],
        default="microglial",
    )
    return split
