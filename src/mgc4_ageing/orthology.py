"""Human-to-mouse gene mapping from the MGI homology report, with HGNC symbol updates.

The MGI report, HOM_MouseHumanSequence.rpt, lists one row per gene and groups genes
into homology classes by a class key. The HGNC complete set lists previous and alias
symbols for each approved human symbol, and the MGI report MRK_ENSEMBL.rpt gives the
Ensembl gene ID of each mouse marker.
"""

import logging
import urllib.request
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)

MGI_URL = "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt"
MGI_REPORT_NAME = "HOM_MouseHumanSequence.rpt"
MGI_ENSEMBL_URL = "https://www.informatics.jax.org/downloads/reports/MRK_ENSEMBL.rpt"
MGI_ENSEMBL_NAME = "MRK_ENSEMBL.rpt"
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HGNC_NAME = "hgnc_complete_set.txt"
HUMAN_TAXON = "9606"
MOUSE_TAXON = "10090"


def fetch_mgi_report(cache_dir: Path, url: str = MGI_URL) -> Path:
    """Return the path of the cached MGI homology report, downloading it if absent."""
    return _fetch(url, Path(cache_dir) / MGI_REPORT_NAME)


def fetch_mgi_ensembl_report(cache_dir: Path, url: str = MGI_ENSEMBL_URL) -> Path:
    """Return the path of the cached MGI marker-to-Ensembl report, downloading it if absent."""
    return _fetch(url, Path(cache_dir) / MGI_ENSEMBL_NAME)


def fetch_hgnc_complete_set(cache_dir: Path, url: str = HGNC_URL) -> Path:
    """Return the path of the cached HGNC complete set, downloading it if absent."""
    return _fetch(url, Path(cache_dir) / HGNC_NAME)


def _fetch(url: str, report_path: Path) -> Path:
    if not report_path.exists():
        report_path.parent.mkdir(parents=True, exist_ok=True)
        partial_path = report_path.with_name(f"{report_path.name}.part")
        logger.info(f"downloading {url} to {report_path}")
        urllib.request.urlretrieve(url, partial_path)
        partial_path.replace(report_path)
    return report_path


def _find_column(columns: Iterable[str], *needles: str) -> str:
    """Return the single column whose lower-cased name contains every needle."""
    columns = list(columns)
    hits = [column for column in columns if all(n in column.lower() for n in needles)]
    if len(hits) != 1:
        raise ValueError(f"expected one column matching {needles}, found {hits} in {columns}")
    return hits[0]


def load_report(report_path: Path) -> pd.DataFrame:
    """Read the report into columns class_key, taxon and symbol."""
    report = pd.read_csv(report_path, sep="\t", dtype=str, keep_default_na=False)
    columns = {
        "class_key": _find_column(report.columns, "class key"),
        "taxon": _find_column(report.columns, "taxon"),
        "symbol": next(c for c in report.columns if c.strip().lower() == "symbol"),
    }
    return report[list(columns.values())].set_axis(list(columns), axis=1)


def map_human_to_mouse(
    symbols: Iterable[str], report_path: Path
) -> tuple[dict[str, str], list[tuple[str, str]]]:
    """Map human gene symbols to mouse symbols through 1:1 MGI homology classes.

    A human gene is mapped only when its homology class holds exactly one human
    gene and one mouse gene.

    Returns
    -------
    mapping : dict
        Human symbol to mouse symbol.
    dropped : list of (str, str)
        Human symbol and reason: "not found", "one-to-many", "many-to-one" or
        "many-to-many".
    """
    report = load_report(report_path)
    homology_classes = defaultdict(lambda: {HUMAN_TAXON: set(), MOUSE_TAXON: set()})
    classes_of_human_gene = defaultdict(set)
    for class_key, taxon, symbol in report.itertuples(index=False):
        if taxon in (HUMAN_TAXON, MOUSE_TAXON):
            homology_classes[class_key][taxon].add(symbol)
            if taxon == HUMAN_TAXON:
                classes_of_human_gene[symbol].add(class_key)

    mapping, dropped = {}, []
    for human in symbols:
        class_keys = classes_of_human_gene.get(human, set())
        if not class_keys:
            dropped.append((human, "not found"))
            continue
        if len(class_keys) > 1:
            dropped.append((human, "many-to-many"))
            continue
        members = homology_classes[next(iter(class_keys))]
        n_human, n_mouse = len(members[HUMAN_TAXON]), len(members[MOUSE_TAXON])
        if n_mouse == 0:
            dropped.append((human, "not found"))
        elif n_human == 1 and n_mouse == 1:
            mapping[human] = next(iter(members[MOUSE_TAXON]))
        elif n_human == 1:
            dropped.append((human, "one-to-many"))
        elif n_mouse == 1:
            dropped.append((human, "many-to-one"))
        else:
            dropped.append((human, "many-to-many"))
    return mapping, dropped


def _split_symbols(field: str) -> list[str]:
    return [symbol.strip() for symbol in field.strip('"').split("|") if symbol.strip()]


def resolve_hgnc_symbols(symbols: Iterable[str], hgnc_path: Path) -> pd.DataFrame:
    """Look up outdated human symbols among HGNC previous and alias symbols.

    A symbol is resolved only when exactly one approved symbol lists it as a previous
    or alias symbol. Symbols that are themselves approved are left unresolved.

    Returns
    -------
    pd.DataFrame
        One row per symbol with columns symbol, hgnc_symbol (empty when unresolved),
        symbol_source ("previous symbol", "alias" or both, joined by "+") and
        hgnc_note (why a symbol was left unresolved).
    """
    hgnc = pd.read_csv(hgnc_path, sep="\t", dtype=str, keep_default_na=False)
    hgnc = hgnc[hgnc["status"] == "Approved"]
    approved = set(hgnc["symbol"])
    sources_of = defaultdict(lambda: defaultdict(set))
    for symbol, previous, alias in hgnc[["symbol", "prev_symbol", "alias_symbol"]].itertuples(
        index=False
    ):
        for old in _split_symbols(previous):
            sources_of[old][symbol].add("previous symbol")
        for old in _split_symbols(alias):
            sources_of[old][symbol].add("alias")

    rows = []
    for symbol in symbols:
        candidates = sources_of.get(symbol, {})
        row = {"symbol": symbol, "hgnc_symbol": "", "symbol_source": "", "hgnc_note": ""}
        if symbol in approved:
            row["hgnc_note"] = "approved symbol"
        elif not candidates:
            row["hgnc_note"] = "no hgnc match"
        elif len(candidates) > 1:
            row["hgnc_note"] = f"ambiguous: {'|'.join(sorted(candidates))}"
        else:
            ((current, sources),) = candidates.items()
            row["hgnc_symbol"] = current
            row["symbol_source"] = "+".join(sorted(sources, reverse=True))
        rows.append(row)
    return pd.DataFrame(rows, columns=["symbol", "hgnc_symbol", "symbol_source", "hgnc_note"])


def mouse_ensembl_ids(report_path: Path, ensembl_report_path: Path) -> dict[str, str]:
    """Map mouse symbols in the homology report to Ensembl gene IDs through MGI IDs."""
    report = pd.read_csv(report_path, sep="\t", dtype=str, keep_default_na=False)
    taxon = _find_column(report.columns, "taxon")
    symbol = next(c for c in report.columns if c.strip().lower() == "symbol")
    mgi_id = _find_column(report.columns, "mgi id")
    mouse = report[report[taxon] == MOUSE_TAXON]
    mgi_of_symbol = dict(zip(mouse[symbol], mouse[mgi_id], strict=True))

    # MRK_ENSEMBL.rpt has no header: column 1 is the MGI ID, column 6 the Ensembl gene ID.
    markers = pd.read_csv(ensembl_report_path, sep="\t", header=None, dtype=str)
    if not (markers[0].str.startswith("MGI:").all() and markers[5].str.startswith("ENSMUSG").all()):
        raise ValueError(f"unexpected layout in {ensembl_report_path}")
    ensembl_of_mgi = dict(zip(markers[0], markers[5], strict=True))
    return {
        mouse_symbol: ensembl_of_mgi[mgi]
        for mouse_symbol, mgi in mgi_of_symbol.items()
        if mgi in ensembl_of_mgi
    }
