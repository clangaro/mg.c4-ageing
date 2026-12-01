# mgc4-ageing

## What this tests

Han, Rexach and colleagues described mg.C4, a microglial state in human tauopathy brains (*Nat Commun* 2026, doi:10.1038/s41467-026-73007-1). Their cohort was age-matched, so it could not show whether the state changes with age. This repository scores mouse brain microglia from Tabula Muris Senis against the mg.C4 genes and tests whether the scores, or the share of mg.C4-high cells, rise with age across mice.

## Data

The cells are the microglia in the Tabula Muris Senis "Brain myeloid cells" dataset (Smart-seq2), read from CELLxGENE Census version 2025-11-08 as dataset c08f8441-4a10-4748-872a-e70c0bcccdba. There are 13,130 cells from 14 mice: six at 3 months (three male, three female), four at 18 months (two male, two female) and four at 24 months (all male).

Census flags these cells as `is_primary_data=False` because the "All - Smart-seq2" dataset holds the primary copies of the same cells. The download selects the dataset by its ID, which takes each cell once.

Each mouse's age is read from its donor ID: `24_58_M` is 24 months old. Census records the oldest mice only as "20-month-old stage and over", so the stage cannot give their exact age. The code checks the donor ID against the stage and stops if they disagree.

## How to run

Run these from the repository root, since `data/` and `results/` are relative paths. The conda environment installs the package in editable mode with its development extras.

```bash
conda env create -f environment.yml
conda activate mgc4-ageing
python -m mgc4_ageing.fetch       # writes data/tms_microglia.h5ad and results/mice_summary.csv
python -m mgc4_ageing.analyse
python -m mgc4_ageing.followup
python -m pytest
```

In an existing environment, `pip install -e ".[dev]"` installs the package with pytest and ruff. The first run of `analyse` or `followup` downloads the MGI homology report to `data/HOM_MouseHumanSequence.rpt` and reuses it afterwards. The tests read a small copy of that report from `tests/fixtures/` and need no network access.

## Method

The mg.C4 set holds the nine genes the paper names in its main text: PLP1, SOX10, MAPT, SLC24A3, LAT2, CST7, CTSC, DUSP5 and BRF2. PLP1 and SOX10 are oligodendrocyte genes, so an age effect that appears only when they are included could come from oligodendrocyte RNA in the samples. Three further sets help to tell these apart. `mgc4_no_oligo` drops Plp1, Sox10 and Mapt. `oligo_control` scores six oligodendrocyte genes outside the mg.C4 set (Mbp, Mobp, Mog, Mag, Cldn11, Opalin). `dam_core` scores eight core disease-associated microglia genes (Keren-Shaul et al., *Cell* 2017), which overlap the white-matter-associated microglia that Safaiyan et al. (*Neuron* 2021) found to expand with age. The follow-up analysis also uses mg.C4 without Cst7 and Ctsc, and mg.C4 without Cst7, Ctsc, Plp1, Sox10 and Mapt. A second follow-up adds SORT1, which the paper names as an mg.C4 marker peak (Fig. 4J), in two sets: `mgc4_plus_sort1` holds the nine genes plus Sort1, and `mgc4_direct` holds only Plp1, Sox10, Mapt and Sort1, the genes the paper ties to mg.C4 directly, because the other six are listed as the genes most upregulated in disease across disease-associated microglial states and link to mg.C4 more loosely.

Human genes are mapped to mouse with the MGI report HOM_MouseHumanSequence.rpt. Its rows are grouped by homology class key, and a human gene is kept only when its class holds exactly one human gene and one mouse gene. Other genes are dropped and logged as not found, one-to-many, many-to-one or many-to-many. All nine mg.C4 genes have 1:1 orthologues.

Counts are scaled to 10,000 per cell and log1p-transformed. A cell's score for a gene set is the mean expression of the set minus the mean expression of control genes, following Seurat's AddModuleScore and scanpy's score_genes (Tirosh et al., *Science* 2016). Genes are split into 25 bins by mean expression, and up to 50 control genes are drawn, with a fixed seed, from each bin that holds a set gene.

The mouse is the unit of analysis, so thousands of cells from a few animals do not inflate the sample size. Cell scores are averaged per mouse, and mice with fewer than 20 cells are excluded. None of the 14 mice falls below that limit. A cell counts as mg.C4-high when its score is above the 95th percentile of scores among cells from the 3-month mice of the same assay, and each mouse's mg.C4-high fraction is the share of its cells above that threshold. In the males-only follow-up the threshold comes from 3-month male cells.

Each per-mouse measure is tested against age with a Spearman correlation and with an ordinary least squares fit of `measure ~ age_months + sex`. Sex is left out of the model when only one sex is present. The tables give the age coefficient per month with its 95% confidence interval and p-value. Benjamini-Hochberg q-values are computed within each table: across the measures in `age_tests.csv`, across the three gene sets in each high-fraction table, and across the tested genes in the per-gene table, separately for Spearman and OLS p-values where both are present. A gene with the same mean in every mouse cannot be ranked and is reported untested.

The contamination check is the Spearman correlation between the mg.C4 and oligo_control scores across cells. The follow-up also compares mg.C4-high cells with all other cells in each age group, pooling cells across mice, on the dam_core score, the oligo_control score and the fraction of cells with any Plp1 reads.

## Limitations

The mg.C4 set is a proxy. mg.C4 was defined from snATAC-seq, and the paper's full signature is not in its main text. Six of the nine genes (SLC24A3, LAT2, CST7, CTSC, DUSP5, BRF2) are upregulated with disease within mg.C4; they do not mark mg.C4 apart from other microglia.

Sox10 and Dusp5 have no reads in any of the 13,130 cells. The nine-gene set therefore scores seven expressed genes, and the reduced set without Cst7, Ctsc, Plp1, Sox10 and Mapt scores three.

The mg.C4-high cells overlap disease-associated microglia. Cst7 is in both mgc4 and dam_core, and mg.C4-high cells have higher dam_core scores than other cells at every age.

All four 24-month mice are male, so age and sex are partly confounded. With 14 mice in three age groups, the tests have little power.

The fraction of cells with any Plp1 reads is much higher in the 3-month mice than in the 18- and 24-month mice, so scores that include Plp1 partly track how much oligodendrocyte RNA each age group's cells carry.

## Outputs

- `results/mice_summary.csv`: donor ID, age, sex and cell count for each mouse.
- `results/per_mouse.csv`: mean score per gene set and mg.C4-high fraction for each mouse.
- `results/age_tests.csv`: Spearman and OLS age tests for each per-mouse measure, with q-values.
- `results/contamination_check.csv`: correlation across cells between the mg.C4 and oligo_control scores.
- `results/age_vs_scores.png`: per-mouse measures plotted against age.
- `results/followup_frac_high.csv`: mg.C4-high fraction against age for the full and two reduced gene sets.
- `results/followup_frac_high_males.csv`: the same tests in males only.
- `results/followup_per_gene.csv`: per-mouse mean expression of each mg.C4 gene against age.
- `results/followup_high_vs_other.csv`: mg.C4-high cells against other cells in each age group.
