# mgc4-ageing

Tests whether an mg.C4-like microglial state, described in human tauopathy brains by Han, Rexach and colleagues (*Nat Commun* 2026, doi:10.1038/s41467-026-73007-1), expands with normal ageing in the mouse brain.

The original cohort was age-matched, so the question could not be tested there. This repo scores brain microglia from Tabula Muris Senis (Brain myeloid cells, Smart-seq2) against the mg.C4 genes and asks whether the score, or the share of mg.C4-high cells, rises with age across mice.

## Run

```bash
conda env create -f environment.yml
conda activate mgc4-ageing
python tests/test_synthetic.py            # checks the pipeline on synthetic data
python src/fetch_tms.py --out data/tms_microglia.h5ad
python src/analyse.py --h5ad data/tms_microglia.h5ad --out results/
```

Outputs in `results/`:

- `per_mouse.csv`: mean scores and mg.C4-high fraction for each mouse, by assay
- `age_tests.csv`: Spearman correlation with age across mice, by assay
- `contamination_check.csv`: per-cell correlation between the mg.C4 score and an oligodendrocyte score built from other genes
- `age_vs_scores.png`

## Design

- **Unit of analysis.** Cells are scored, then averaged per mouse. Age is tested across mice, so thousands of cells from a few animals don't inflate significance.
- **Scoring.** Mean expression of the gene set minus expression-matched control genes (the Seurat/scanpy `score_genes` method, implemented in numpy).
- **mg.C4-high.** A cell counts as mg.C4-high if its score is above the 95th percentile of the youngest mice in the same assay.
- **Assays analysed separately.** FACS (Smart-seq2) and droplet (10x) are never pooled.

## Caveats

1. **Provisional gene set.** mg.C4 was defined from snATAC-seq. The main text names only PLP1, SOX10, MAPT and the disease-upregulated genes SLC24A3, LAT2, CST7, CTSC, DUSP5 and BRF2. Replace `MGC4_HUMAN` in `src/genesets.py` with the full signature before drawing conclusions.
2. **Oligodendrocyte contamination.** PLP1 and SOX10 are oligodendrocyte genes. `mgc4_no_oligo` drops them, and `oligo_control` scores other oligodendrocyte genes. An age effect is only credible if it holds in `mgc4_no_oligo` and isn't mirrored by `oligo_control`.
3. **Species.** mg.C4 comes from human tauopathy brains, and the gene set is mapped to mouse orthologues.
4. **Comparator.** `dam_core` scores core disease-associated microglia genes. These overlap the white-matter-associated microglia that Safaiyan et al. (*Neuron* 2021) found to expand with age.
