# mgc4-ageing

## What this tests

Han, Rexach and colleagues described mg.C4, a microglial state in human tauopathy brains (*Nat Commun* 2026, doi:10.1038/s41467-026-73007-1), in a cohort that was age-matched and so could not show whether the state changes with age. This repository takes the paper's mg.C4 marker genes, scores mouse brain microglia from Tabula Muris Senis against them, and tests whether the part of the signature that is not oligodendrocyte-derived rises with age across mice.

## Data

The microglia are the cells annotated as microglial cells in the Tabula Muris Senis "Brain myeloid cells" dataset (Smart-seq2), read from CELLxGENE Census version 2025-11-08 as dataset c08f8441-4a10-4748-872a-e70c0bcccdba. There are 13,130 cells from 14 mice: six at 3 months (three male, three female), four at 18 months (two male, two female) and four at 24 months (all male). Each mouse's age is read from its donor ID (`24_58_M` is 24 months old), because Census records the oldest mice only as "20-month-old stage and over"; the code checks the two against each other.

The oligodendrocytes are the cells labelled "oligodendrocyte" in the Tabula Muris Senis "Brain non-myeloid cells" dataset (Smart-seq2), Census dataset 66ff82b4-9380-469c-bc4b-cfa08eacd325 from the same Census version. Oligodendrocyte precursor cells carry a separate label and are left out.

Census flags the cells of both datasets as `is_primary_data=False`, because the "All - Smart-seq2" dataset holds the primary copies. The download selects each dataset by its ID, which takes each cell once.

The mg.C4 marker genes come from Supplementary Data 12 of the paper (the file `41467_2026_73007_MOESM2_ESM.xlsx`), which you download from the journal and copy to `data/`.

## How to run

Run these from the repository root, since `data/` and `results/` are relative paths.

```bash
conda env create -f environment.yml        # installs the package with its development extras
conda activate mgc4-ageing
cp ~/Downloads/41467_2026_73007_MOESM2_ESM.xlsx data/
python -m mgc4_ageing.fetch                 # microglia, oligodendrocytes and results/mice_summary.csv
python -m mgc4_ageing.analyse               # the signature analysis, written to results/
python -m mgc4_ageing.proxy                 # the earlier 9-gene proxy, written to results/proxy/
python -m pytest
```

In an existing environment, `pip install -e ".[dev]"` installs the package with pytest and ruff. The first run of `analyse` or `proxy` downloads the MGI homology report to `data/HOM_MouseHumanSequence.rpt` and reuses it afterwards. The tests use small fixture files in `tests/fixtures/` and need no network access.

## Method

Supplementary Data 12 lists ArchR gene scores from snATAC-seq for 50 subclusters, each compared with the other subclusters of its own cell type. The signature is every gene listed for mg.C4 with FDR of at most 0.05 and Log2FC of at least 1, which gives 508 genes; the analysis stops if the count differs.

Human genes are mapped to mouse with the MGI report HOM_MouseHumanSequence.rpt. Its rows are grouped by homology class key, and a gene is kept only when its class holds exactly one human gene and one mouse gene. Dropped genes are listed with the reason: not found, one-to-many, many-to-one or many-to-many. The mapped genes are saved to `data/mgc4_signature_mouse.csv`.

Each mapped gene is then assigned to an oligodendrocyte part or a non-oligodendrocyte part using Tabula Muris Senis itself. A gene is oligodendrocyte-enriched when its mean log-normalised expression in oligodendrocytes is at least twice that in the microglia and it is detected in at least 20% of oligodendrocytes. Genes missing from the Census gene list are left out of both parts.

Counts are scaled to 10,000 per cell and log1p-transformed. A cell's score for a gene set is the mean expression of the set minus the mean expression of control genes, following Seurat's AddModuleScore and scanpy's score_genes (Tirosh et al., *Science* 2016). Genes are split into 25 bins by mean expression, and up to 50 control genes are drawn, with a fixed seed, from each bin that holds a set gene. Every microglial cell is scored for the full signature, the oligodendrocyte part and the non-oligodendrocyte part.

The mouse is the unit of analysis, so thousands of cells from a few animals do not inflate the sample size. For each set, a cell is high when its score is above the 95th percentile of scores among cells from the 3-month mice. Each mouse contributes its mean score and its fraction of high cells for each of the three sets, which makes six measures; mice with fewer than 20 cells are excluded. Each measure is tested against age with a Spearman correlation and with an ordinary least squares fit of `measure ~ age_months + sex`, and the age coefficient per month is reported with its 95% confidence interval and p-value. Benjamini-Hochberg q-values are computed across the six measures, separately for the Spearman and OLS p-values. The tests are repeated in the nine male mice, with high-cell thresholds taken from the 3-month male cells and sex left out of the model.

To check what the non-oligodendrocyte high cells are, they are compared with all other microglia in each age group, pooling cells across mice, on mean log-normalised expression of the microglial identity genes P2ry12, Tmem119 and Cx3cr1, the oligodendrocyte-part score, and a score for eight core disease-associated microglia genes (Keren-Shaul et al., *Cell* 2017).

## Limitations

The signature comes from chromatin accessibility gene scores in human tauopathy tissue, and its use here assumes that accessibility near these genes tracks their RNA in mouse microglia.

Oligodendrocyte RNA in sorted microglia may be contamination from oligodendrocytes or myelin. This is the reason for the split, and the oligodendrocyte part should not be read as microglial expression.

The supplementary table uses older human gene symbols for some genes, and those symbols are not found in the current MGI report, so some genes with mouse orthologues are dropped. Two mapped genes are absent from the Census gene list under their current mouse symbols.

There are 14 mice in three age groups, and all four 24-month mice are male, so age and sex are partly confounded.

The fraction of microglia with any Plp1 reads is much higher in the 3-month mice than in the 18- and 24-month mice.

## Earlier proxy

The first version of this analysis used a proxy of nine genes named in the paper's main text: PLP1, SOX10, MAPT, SLC24A3, LAT2, CST7, CTSC, DUSP5 and BRF2, with SORT1 added in two further sets. Supplementary Data 12 replaced it: six of those genes are listed in the paper as the genes most upregulated in disease across disease-associated microglial states, and CST7 and LAT2 have negative Log2FC for mg.C4 in Supplementary Data 12. The proxy code is in `src/mgc4_ageing/proxy.py` and its outputs are written to `results/proxy/`.

## Outputs

- `data/mgc4_signature_mouse.csv`: the mapped signature genes with human and mouse symbols, Log2FC and FDR.
- `results/mice_summary.csv`: donor ID, age, sex and number of microglia for each mouse.
- `results/signature_mapping.csv`: every signature gene with its mouse orthologue or the reason it was dropped.
- `results/oligo_split.csv`: expression in microglia and oligodendrocytes and the assigned part for each mapped gene.
- `results/per_mouse.csv`: mean score and high-cell fraction for each set and mouse.
- `results/age_tests.csv`: Spearman and OLS age tests of the six measures in all mice, with q-values.
- `results/age_tests_males.csv`: the same tests in male mice.
- `results/high_cells.csv`: non-oligodendrocyte high cells against other cells in each age group.
- `results/proxy/`: the outputs of the earlier 9-gene proxy analyses.
