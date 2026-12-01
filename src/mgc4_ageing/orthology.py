"""Human-to-mouse gene mapping from the MGI homology report.

The report, HOM_MouseHumanSequence.rpt, lists one row per gene and groups genes
into homology classes by a class key.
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
HUMAN_TAXON = "9606"
MOUSE_TAXON = "10090"


def fetch_mgi_report(cache_dir: Path, url: str = MGI_URL) -> Path:
    """Return the path of the cached MGI report, downloading it if absent."""
    report_path = Path(cache_dir) / MGI_REPORT_NAME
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
