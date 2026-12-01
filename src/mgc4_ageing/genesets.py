"""Mouse gene sets for mg.C4 and its comparators.

mg.C4 is the microglial state described by Han, Rexach et al. (Nat Commun 2026,
doi:10.1038/s41467-026-73007-1).
"""

import logging
from pathlib import Path

from mgc4_ageing.orthology import fetch_mgi_report, map_human_to_mouse

logger = logging.getLogger(__name__)

DATA_DIR = Path("data")

# The nine mg.C4 genes named in the main text of Han, Rexach et al. 2026. The last six
# are upregulated with disease within mg.C4 (Supplementary Fig. 10B).
MGC4_HUMAN = [
    "PLP1",
    "SOX10",
    "MAPT",
    "SLC24A3",
    "LAT2",
    "CST7",
    "CTSC",
    "DUSP5",
    "BRF2",
]

OLIGODENDROCYTE_GENES_IN_MGC4 = {"Plp1", "Sox10", "Mapt"}

# Oligodendrocyte genes outside the mg.C4 set.
OLIGO_CONTROL = ["Mbp", "Mobp", "Mog", "Mag", "Cldn11", "Opalin"]

# Core disease-associated microglia genes (Keren-Shaul et al., Cell 2017).
DAM_CORE = ["Cst7", "Lpl", "Itgax", "Spp1", "Clec7a", "Axl", "Apoe", "Cd9"]


def load_gene_sets(cache_dir: Path = DATA_DIR) -> dict[str, list[str]]:
    """Build the mouse gene sets, mapping MGC4_HUMAN through 1:1 MGI orthologues.

    Parameters
    ----------
    cache_dir
        Directory holding the MGI homology report. The report is downloaded
        there if it is missing.

    Returns
    -------
    dict
        Gene set name (mgc4, mgc4_no_oligo, oligo_control, dam_core) to mouse symbols.
    """
    mapping, dropped = map_human_to_mouse(MGC4_HUMAN, fetch_mgi_report(cache_dir))
    mgc4 = [mapping[gene] for gene in MGC4_HUMAN if gene in mapping]
    dropped_text = ", ".join(f"{gene} ({reason})" for gene, reason in dropped) or "none"
    logger.info(
        f"mg.c4 orthologues: {len(mgc4)} of {len(MGC4_HUMAN)} mapped, dropped {dropped_text}"
    )
    return {
        "mgc4": mgc4,
        "mgc4_no_oligo": [gene for gene in mgc4 if gene not in OLIGODENDROCYTE_GENES_IN_MGC4],
        "oligo_control": list(OLIGO_CONTROL),
        "dam_core": list(DAM_CORE),
    }
