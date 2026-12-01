# mgc4-ageing

Tests whether an mg.C4-like microglial state, described in human tauopathy brains by Han, Rexach and colleagues (*Nat Commun* 2026, doi:10.1038/s41467-026-73007-1), expands with normal ageing in the mouse brain.

The original cohort was age-matched, so the question could not be tested there. This repo scores brain microglia from Tabula Muris Senis (Brain myeloid cells, Smart-seq2) against the mg.C4 genes and asks whether the score, or the share of mg.C4-high cells, rises with age across mice.

## Data

Tabula Muris Senis "Brain myeloid cells" (Smart-seq2), dataset `c08f8441-4a10-4748-872a-e70c0bcccdba`, read from CELLxGENE Census version `2025-11-08`. Cells annotated as microglia: 14 mice at 3, 18 and 24 months.

Age comes from the donor ID (`24_58_M` is 24 months). The Census development stage lumps the oldest mice into "20-month-old stage and over", so it can't give their exact age. The two are checked against each other, and the run stops if they disagree.

The cells in this dataset are flagged `is_primary_data=False` because the "All - Smart-seq2" dataset holds the primary copy. The fetch selects this dataset by ID, so no cell appears twice.

## Run

```bash
conda env create -f environment.yml
conda activate mgc4-ageing
python -m pytest tests                    # synthetic pipeline check and orthology fixture test
python src/fetch_tms.py --out data/tms_microglia.h5ad
python src/analyse.py --h5ad data/tms_microglia.h5ad --out results/
```

The first run downloads the MGI homology report to `data/HOM_MouseHumanSequence.rpt` and reuses it afterwards.

Outputs in `results/`:

- `mice_summary.csv`: donor ID, age, sex and cell count for each mouse (written by `fetch_tms.py`)
- `per_mouse.csv`: mean scores and mg.C4-high fraction for each mouse, by assay
- `age_tests.csv`: Spearman and OLS age tests across mice, with BH q-values
- `contamination_check.csv`: per-cell correlation between the mg.C4 score and an oligodendrocyte score built from other genes
- `age_vs_scores.png`

## Design

- **Unit of analysis.** Cells are scored, then averaged per mouse. Age is tested across mice, so thousands of cells from a few animals don't inflate significance. Mice with fewer than 20 cells are excluded, and the run prints how many.
- **Scoring.** Mean expression of the gene set minus expression-matched control genes (the Seurat/scanpy `score_genes` method, implemented in numpy).
- **mg.C4-high.** A cell counts as mg.C4-high if its score is above the 95th percentile of the youngest mice in the same assay.
- **Assays analysed separately.** Different assays are never pooled. The current dataset is Smart-seq2 only.

## Orthology

`src/orthology.py` maps human genes to mouse with the MGI report `HOM_MouseHumanSequence.rpt`. Rows are grouped by their homology class key, and a human gene is kept only if its class holds exactly one human and one mouse gene. Other genes are dropped with a reason: not found, one-to-many, many-to-one or many-to-many. `genesets.py` builds `MGC4_MOUSE` this way and prints the dropped genes. `MGC4_MOUSE_NO_OLIGO` is that set minus Plp1, Sox10 and Mapt.

## Statistics

For each measure, within each assay, across mice:

- **Spearman** correlation of the per-mouse value with age.
- **OLS** of the per-mouse value on `age_months + sex` (statsmodels). If only one sex is present, sex is left out and the run says so. The table reports the age coefficient (change per month), its 95% CI and p, and the fitted formula in `ols_model`.
- **Benjamini-Hochberg FDR** across the measures of each assay, applied separately to the Spearman p-values (`q_spearman`) and the OLS p-values (`q_ols`). The measures share genes and are correlated, so they are not independent tests.

With 3 age groups and 14 mice, these tests have little power.

## Caveats

1. **Provisional gene set.** mg.C4 was defined from snATAC-seq, and the gene set here is only the 9 genes named in the paper's text: PLP1, SOX10, MAPT, SLC24A3, LAT2, CST7, CTSC, DUSP5 and BRF2. Six of them (SLC24A3, LAT2, CST7, CTSC, DUSP5, BRF2) are genes upregulated with disease within mg.C4. They are not markers that separate mg.C4 from other microglia. Replace `MGC4_HUMAN` in `src/genesets.py` with the full signature before drawing conclusions.
2. **Oligodendrocyte contamination.** PLP1 and SOX10 are oligodendrocyte genes. `mgc4_no_oligo` drops them, and `oligo_control` scores other oligodendrocyte genes. An age effect is only credible if it holds in `mgc4_no_oligo` and isn't mirrored by `oligo_control`.
3. **Shared gene.** Cst7 is in both `mgc4` and `dam_core`, so those two scores are not independent.
4. **Species.** mg.C4 comes from human tauopathy brains, and the gene set is mapped to mouse orthologues.
5. **Comparator.** `dam_core` scores core disease-associated microglia genes. These overlap the white-matter-associated microglia that Safaiyan et al. (*Neuron* 2021) found to expand with age.
