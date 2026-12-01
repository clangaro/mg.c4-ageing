"""Gene sets used in the analysis (mouse symbols).

mg.C4 is defined in Han et al. (2026, Nat Commun, doi:10.1038/s41467-026-73007-1)
from snATAC-seq. The main text names only a few genes, so this set is provisional.
Replace MGC4_HUMAN with the full signature (Fig. 4G / supplement, or from the
authors) before drawing conclusions.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from orthology import map_human_to_mouse  # noqa: E402

# Genes named in the text: PLP1 (most upregulated), SOX10, MAPT, plus the
# disease-upregulated genes shown in Supp. Fig. 10B.
MGC4_HUMAN = [
    "PLP1", "SOX10", "MAPT",
    "SLC24A3", "LAT2", "CST7", "CTSC", "DUSP5", "BRF2",
]

# Mouse orthologues from MGI homology classes, 1:1 only (see orthology.py).
_MAPPING, MGC4_DROPPED = map_human_to_mouse(MGC4_HUMAN)
MGC4_MOUSE = [_MAPPING[g] for g in MGC4_HUMAN if g in _MAPPING]
print("mg.C4 human->mouse: dropped "
      + (", ".join(f"{g} ({why})" for g, why in MGC4_DROPPED) if MGC4_DROPPED else "none")
      + f"; {len(MGC4_MOUSE)}/{len(MGC4_HUMAN)} mapped")

# The same set without oligodendrocyte genes. If an age effect only appears
# with Plp1/Sox10 included, it may come from oligodendrocyte RNA rather
# than from microglia.
MGC4_MOUSE_NO_OLIGO = [g for g in MGC4_MOUSE if g not in {"Plp1", "Sox10", "Mapt"}]

# Oligodendrocyte genes that are NOT in the mg.C4 set, used as a
# contamination control.
OLIGO_CONTROL = ["Mbp", "Mobp", "Mog", "Mag", "Cldn11", "Opalin"]

# Comparator: core disease-associated microglia genes (Keren-Shaul et al. 2017),
# which overlap the white-matter-associated microglia signature (Safaiyan et al. 2021).
DAM_CORE = ["Cst7", "Lpl", "Itgax", "Spp1", "Clec7a", "Axl", "Apoe", "Cd9"]

GENE_SETS = {
    "mgc4": MGC4_MOUSE,
    "mgc4_no_oligo": MGC4_MOUSE_NO_OLIGO,
    "oligo_control": OLIGO_CONTROL,
    "dam_core": DAM_CORE,
}
