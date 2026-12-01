"""Gene sets used in the analysis (mouse symbols).

mg.C4 is defined in Han et al. (2026, Nat Commun, doi:10.1038/s41467-026-73007-1)
from snATAC-seq. The main text names only a few genes, so this set is provisional.
Replace MGC4_HUMAN with the full signature (Fig. 4G / supplement, or from the
authors) before drawing conclusions.
"""

import logging
from pathlib import Path

from mgc4_ageing.orthology import fetch_mgi_report, map_human_to_mouse

logger = logging.getLogger(__name__)

DATA_DIR = Path("data")

# Genes named in the text: PLP1 (most upregulated), SOX10, MAPT, plus the
# disease-upregulated genes shown in Supp. Fig. 10B.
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

# If an age effect only appears with Plp1/Sox10 included, it may come from
# oligodendrocyte RNA rather than from microglia.
OLIGODENDROCYTE_GENES_IN_MGC4 = {"Plp1", "Sox10", "Mapt"}

# Oligodendrocyte genes that are NOT in the mg.C4 set, used as a
# contamination control.
OLIGO_CONTROL = ["Mbp", "Mobp", "Mog", "Mag", "Cldn11", "Opalin"]

# Comparator: core disease-associated microglia genes (Keren-Shaul et al. 2017),
# which overlap the white-matter-associated microglia signature (Safaiyan et al. 2021).
DAM_CORE = ["Cst7", "Lpl", "Itgax", "Spp1", "Clec7a", "Axl", "Apoe", "Cd9"]


def load_gene_sets(cache_dir: Path = DATA_DIR) -> dict[str, list[str]]:
    """Mouse gene sets, with mg.C4 mapped from MGC4_HUMAN through 1:1 MGI orthologues."""
    mapping, dropped = map_human_to_mouse(MGC4_HUMAN, fetch_mgi_report(cache_dir))
    mgc4 = [mapping[gene] for gene in MGC4_HUMAN if gene in mapping]
    dropped_text = ", ".join(f"{gene} ({reason})" for gene, reason in dropped) or "none"
    logger.info(f"mg.C4 human->mouse: dropped {dropped_text}; {len(mgc4)}/{len(MGC4_HUMAN)} mapped")
    return {
        "mgc4": mgc4,
        "mgc4_no_oligo": [gene for gene in mgc4 if gene not in OLIGODENDROCYTE_GENES_IN_MGC4],
        "oligo_control": list(OLIGO_CONTROL),
        "dam_core": list(DAM_CORE),
    }
