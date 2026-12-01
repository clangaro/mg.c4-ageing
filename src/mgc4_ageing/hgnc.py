"""Current HGNC symbols for outdated human gene symbols.

The HGNC complete set lists the previous and alias symbols of each approved human
gene symbol.
"""

import logging
import urllib.request
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HGNC_NAME = "hgnc_complete_set.txt"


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
