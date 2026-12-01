"""Mouse gene sets used alongside the mg.C4 signature."""

from pathlib import Path

DATA_DIR = Path("data")

# Core disease-associated microglia genes (Keren-Shaul et al., Cell 2017).
DAM_CORE = ["Cst7", "Lpl", "Itgax", "Spp1", "Clec7a", "Axl", "Apoe", "Cd9"]

# Homeostatic microglial identity genes.
MICROGLIA_IDENTITY = ["P2ry12", "Tmem119", "Cx3cr1"]
