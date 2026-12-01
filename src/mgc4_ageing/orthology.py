"""Human -> mouse gene mapping from the MGI homology report.

The report (HOM_MouseHumanSequence.rpt) lists one row per gene, grouped into
homology classes by a class key. A human gene is mapped only when its class
holds exactly one human gene and exactly one mouse gene (1:1 orthology).
"""

import os
import urllib.request
from collections import defaultdict

import pandas as pd

MGI_URL = "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt"
DEFAULT_PATH = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", "..", "data", "HOM_MouseHumanSequence.rpt"))
HUMAN_TAXON, MOUSE_TAXON = "9606", "10090"


def ensure_report(path=DEFAULT_PATH, url=MGI_URL):
    """Download the MGI report to path unless it is already there."""
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        tmp = path + ".part"
        print(f"downloading {url} -> {path}")
        urllib.request.urlretrieve(url, tmp)
        os.replace(tmp, path)
    return path


def _column(columns, *needles):
    """The one header column whose lower-cased name contains all needles."""
    hits = [c for c in columns if all(n in c.lower() for n in needles)]
    if len(hits) != 1:
        raise ValueError(f"expected one column matching {needles}, found {hits} in {list(columns)}")
    return hits[0]


def load_report(path):
    """Report as a frame with columns class_key, taxon, symbol."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    cols = {
        "class_key": _column(df.columns, "class key"),
        "taxon": _column(df.columns, "taxon"),
        "symbol": next(c for c in df.columns if c.strip().lower() == "symbol"),
    }
    return df[list(cols.values())].set_axis(list(cols), axis=1)


def map_human_to_mouse(symbols, path=None):
    """Map human symbols to mouse symbols using 1:1 MGI homology classes.

    Returns (mapping, dropped): mapping is {human: mouse}; dropped is a list of
    (human, reason) with reason one of 'not found', 'one-to-many',
    'many-to-one' or 'many-to-many'.
    """
    df = load_report(path or ensure_report())
    classes = defaultdict(lambda: {HUMAN_TAXON: set(), MOUSE_TAXON: set()})
    human_classes = defaultdict(set)
    for key, taxon, sym in df.itertuples(index=False):
        if taxon in (HUMAN_TAXON, MOUSE_TAXON):
            classes[key][taxon].add(sym)
            if taxon == HUMAN_TAXON:
                human_classes[sym].add(key)

    mapping, dropped = {}, []
    for h in symbols:
        keys = human_classes.get(h, set())
        if len(keys) != 1:
            # Absent from the report, or listed in several classes.
            dropped.append((h, "not found" if not keys else "many-to-many"))
            continue
        c = classes[next(iter(keys))]
        n_h, n_m = len(c[HUMAN_TAXON]), len(c[MOUSE_TAXON])
        if n_m == 0:
            dropped.append((h, "not found"))
        elif n_h == 1 and n_m == 1:
            mapping[h] = next(iter(c[MOUSE_TAXON]))
        elif n_h == 1:
            dropped.append((h, "one-to-many"))
        elif n_m == 1:
            dropped.append((h, "many-to-one"))
        else:
            dropped.append((h, "many-to-many"))
    return mapping, dropped
