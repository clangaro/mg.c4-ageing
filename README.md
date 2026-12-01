# mgc4-ageing

## What this tests

Han, Rexach and colleagues described mg.C4, a microglial state in human tauopathy brains (*Nat Commun* 2026, doi:10.1038/s41467-026-73007-1), in a cohort that was age-matched and so could not show whether the state changes with age. This repository takes the paper's mg.C4 marker genes, scores mouse brain microglia from Tabula Muris Senis against them, and tests whether the part of the signature that is not enriched in other brain cell types rises with age across mice.

## Data

The microglia are the cells annotated as microglial cells in the Tabula Muris Senis "Brain myeloid cells" dataset (Smart-seq2), read from CELLxGENE Census version 2025-11-08 as dataset c08f8441-4a10-4748-872a-e70c0bcccdba. There are 13,130 cells from 14 mice: six at 3 months (three male, three female), four at 18 months (two male, two female) and four at 24 months (all male). Each mouse's age is read from its donor ID (`24_58_M` is 24 months old), because Census records the oldest mice only as "20-month-old stage and over"; the code checks the two against each other.

The other brain cell types come from the Tabula Muris Senis "Brain non-myeloid cells" dataset (Smart-seq2), Census dataset 66ff82b4-9380-469c-bc4b-cfa08eacd325 from the same Census version. Every cell type label with at least 100 cells, other than microglial cell, is used: endothelial cell, oligodendrocyte, astrocyte, brain pericyte, neuron, oligodendrocyte precursor cell, interneuron, neuroepithelial stem cell, CD8-positive alpha-beta T cell and medium spiny neuron. The oligodendrocytes are the cells labelled "oligodendrocyte"; oligodendrocyte precursor cells carry their own label.

Census flags the cells of both datasets as `is_primary_data=False`, because the "All - Smart-seq2" dataset holds the primary copies. The download selects each dataset by its ID, which takes each cell once.

The mg.C4 marker genes come from Supplementary Data 12 of the paper (the file `41467_2026_73007_MOESM2_ESM.xlsx`), which you download from the journal and copy to `data/`.

## How to run

Run these from the repository root, since `data/` and `results/` are relative paths.

```bash
conda env create -f environment.yml        # installs the package with its development extras
conda activate mgc4-ageing
cp ~/Downloads/41467_2026_73007_MOESM2_ESM.xlsx data/
python -m mgc4_ageing.fetch                 # microglia, non-myeloid cells and results/mice_summary.csv
python -m mgc4_ageing.analyse               # the signature analysis, written to results/
python -m mgc4_ageing.proxy                 # the earlier 9-gene proxy, written to results/proxy/
cp ~/Downloads/GSE278576_hippocampus_RNA_seurat_object_filtered_cells_metadata.tsv data/human/
python -m mgc4_ageing.human                 # the human hippocampus analysis, written to results/human/
python -m pytest
```

In an existing environment, `pip install -e ".[dev]"` installs the package with pytest and ruff. The first run of `analyse` or `proxy` downloads the MGI homology report `HOM_MouseHumanSequence.rpt`, the MGI marker-to-Ensembl report `MRK_ENSEMBL.rpt` and the HGNC complete set `hgnc_complete_set.txt` to `data/`, and reuses them afterwards. `python -m mgc4_ageing.analyse --before DIR` also writes `results/compare_before_after.csv`, which sets the age tests in `DIR` beside the new ones. The tests use small fixture files in `tests/fixtures/` and need no network access.

## Method

Supplementary Data 12 lists ArchR gene scores from snATAC-seq for 50 subclusters, each compared with the other subclusters of its own cell type. The signature is every gene listed for mg.C4 with FDR of at most 0.05 and Log2FC of at least 1, which gives 508 genes; the analysis stops if the count differs.

Human genes are mapped to mouse with the MGI report HOM_MouseHumanSequence.rpt. Its rows are grouped by homology class key, and a gene is kept only when its class holds exactly one human gene and one mouse gene. Some symbols in Supplementary Data 12 have since been renamed. Each gene that MGI does not find is looked up among the previous and alias symbols of the current HGNC complete set, and a match is accepted only when it points to exactly one approved symbol; that symbol is then mapped again. The original symbol stays in the output beside the one that was mapped, and genes left unresolved carry a note saying whether HGNC found no match, found several, or already lists the symbol as approved. A mouse gene that a higher-ranked signature gene has already claimed is dropped as a duplicate. Dropped genes are listed with the reason: not found, one-to-many, many-to-one, many-to-many or duplicate. The mapped genes are saved to `data/mgc4_signature_mouse.csv`.

Census names genes with an older symbol set than MGI, so some mouse symbols are missing from it. For those, the MGI ID of the mouse gene is converted to its Ensembl gene ID with MRK_ENSEMBL.rpt and matched to the Census `feature_id`. Genes found neither way are left out.

Each mapped gene is then assigned to one of three parts using Tabula Muris Senis itself. A gene is enriched in a cell type when its mean log-normalised expression there is at least twice that in the microglia and it is detected in at least 20% of that type's cells. Genes enriched in oligodendrocytes form the oligodendrocyte part. Genes enriched in any other cell type, and not in oligodendrocytes, form the other-cell-type part, and the types are recorded. Genes enriched in none of the types form the microglial part.

Counts are scaled to 10,000 per cell and log1p-transformed. A cell's score for a gene set is the mean expression of the set minus the mean expression of control genes, following Seurat's AddModuleScore and scanpy's score_genes (Tirosh et al., *Science* 2016). Genes are split into 25 bins by mean expression, and up to 50 control genes are drawn, with a fixed seed, from each bin that holds a set gene. Every microglial cell is scored for the full signature and for each of the three parts.

The mouse is the unit of analysis, so thousands of cells from a few animals do not inflate the sample size. For each set, a cell is high when its score is above the 95th percentile of scores among cells from the 3-month mice. Each mouse contributes its mean score and its fraction of high cells for each of the four sets, which makes eight measures; mice with fewer than 20 cells are excluded. Each measure is tested against age with a Spearman correlation and with an ordinary least squares fit of `measure ~ age_months + sex`, and the age coefficient per month is reported with its 95% confidence interval and p-value. Benjamini-Hochberg q-values are computed across the eight measures, separately for the Spearman and OLS p-values. The tests are repeated in the nine male mice, with high-cell thresholds taken from the 3-month male cells and sex left out of the model.

To check what the microglial-part high cells are, they are compared with all other microglia in each age group, pooling cells across mice, on mean log-normalised expression of the microglial identity genes P2ry12, Tmem119 and Cx3cr1, the oligodendrocyte-part score, and a score for eight core disease-associated microglia genes (Keren-Shaul et al., *Cell* 2017).

## Limitations

The signature comes from chromatin accessibility gene scores in human tauopathy tissue, and its use here assumes that accessibility near these genes tracks their RNA in mouse microglia.

Oligodendrocyte RNA in sorted microglia may be contamination from oligodendrocytes or myelin. This is the reason for the split, and the oligodendrocyte part should not be read as microglial expression.

HGNC previous symbols can join a gene to a neighbouring one. An antisense or readthrough symbol that HGNC has merged into an overlapping gene is mapped to that gene, although the ArchR gene score in Supplementary Data 12 was computed for the original locus.

The three-way split depends on how Tabula Muris Senis labels its non-myeloid cells and on how many cells each label has. Cell types with fewer than 100 cells, such as ependymal cells and Bergmann glia, are not used, so genes enriched only in them stay in the microglial part. Enrichment is measured against microglia from the same atlas, and contamination of sorted microglia by those cell types would lower the contrast.

There are 14 mice in three age groups, and all four 24-month mice are male, so age and sex are partly confounded.

The fraction of microglia with any Plp1 reads is much higher in the 3-month mice than in the 18- and 24-month mice.

## Human hippocampus

A second analysis asks the same question in human microglia, using single-nucleus RNA from the hippocampus multiome study of Zemke and colleagues (GEO GSE278576). It covers 40 neurotypical donors aged 20 to 95, ten in each of the age groups 20-39, 40-59, 60-79 and 80-100, with five men and five women in each group. The cell metadata from GEO, which carries the authors' subclass labels, goes in `data/human/`, and `python -m mgc4_ageing.human` downloads each donor's raw feature-barcode matrix from the GEO supplementary folder, skipping files already present at the size GEO lists. Only Gene Expression features are read from these multiome files, and only barcodes listed in the metadata are kept; the run stops if any of them is missing from its donor's file.

The 508 mg.C4 genes are used as human symbols, with no orthology step. Up to 2,000 cells of each non-microglial subclass are sampled across donors with a fixed seed, leaving out the brain macrophage subclass Macro, and the enrichment rule used for the mouse split assigns each gene to an oligodendrocyte part (subclass Oligo), an other-cell-type part or a microglial part. Cells of the Microglia subclass are scored with the method used for the mouse microglia. Each donor contributes its mean score and its fraction of high cells for the full signature and each part, with high cells above the 95th percentile of microglia from the 20-39 group. Each measure is tested against age with a Spearman correlation and an OLS fit of `measure ~ Age + sex`, with Benjamini-Hochberg q-values across the eight measures. Two sensitivity analyses repeat the tests without donors that have fewer than 100 microglia, and with the donor's fraction of cells labelled Oligo added to the OLS model as a measure of how much oligodendrocyte RNA surrounded the nuclei. The identity check compares microglial-part high cells with other microglia in each age group on P2RY12, TMEM119 and CX3CR1 and on the oligodendrocyte-part score.

Sequencing depth is checked in four ways. In the depth-matched analysis, every microglial cell's raw counts are downsampled without replacement to the same total, the 10th percentile of microglial counts, before log-normalisation and scoring; cells below that total are dropped, and the eight measures are tested again. A second model adds to the OLS on the original scores whether the donor's library is a deep library and the log of the donor's median microglial count. A within-batch analysis repeats the depth-matched tests in the deep-library donors alone, with high-cell thresholds from their own 20-39 microglia. As a negative control, 100 random gene sets of the size of the microglial part, each gene drawn from the same expression bin as a microglial-part gene and outside the signature, are scored with the depth-matched pipeline, and the Spearman correlation of each set's per-donor mean score and high-cell fraction with age is recorded.

The tissue differs from the paper's: Han, Rexach et al. sampled cortical regions, and this study sampled the hippocampus. The signature comes from chromatin gene scores, and here it is applied to RNA. Four donors have fewer than 100 microglia, which makes their per-donor values less precise. Twenty-two donors were sequenced in deep libraries, whose barcodes carry the tag deep_ in the GEO metadata, and these libraries are spread unevenly across age: they include every donor aged 80 to 100, seven of the ten aged 20 to 39, four aged 60 to 79 and one aged 40 to 59. Deep libraries have more counts per microglial nucleus, so depth and library batch are partly confounded with age, which is why the depth checks above exist. Downsampling matches the total per cell, and library-specific differences in which genes are captured can remain after it.

## Earlier proxy

The first version of this analysis used a proxy of nine genes named in the paper's main text: PLP1, SOX10, MAPT, SLC24A3, LAT2, CST7, CTSC, DUSP5 and BRF2, with SORT1 added in two further sets. Supplementary Data 12 replaced it: six of those genes are listed in the paper as the genes most upregulated in disease across disease-associated microglial states, and CST7 and LAT2 have negative Log2FC for mg.C4 in Supplementary Data 12. The proxy code is in `src/mgc4_ageing/proxy.py` and its outputs are written to `results/proxy/`.

## Outputs

- `data/mgc4_signature_mouse.csv`: the mapped signature genes with original and current human symbols, MGI and Census mouse symbols, Log2FC and FDR.
- `results/mice_summary.csv`: donor ID, age, sex and number of microglia for each mouse.
- `results/signature_mapping.csv`: every signature gene with its HGNC symbol update, mouse orthologue, Census match, or the reason it was dropped.
- `results/cell_type_split.csv`: expression in microglia and in each non-myeloid cell type, the types each gene is enriched in, and its part.
- `results/per_mouse.csv`: mean score and high-cell fraction for each set and mouse.
- `results/age_tests.csv`: Spearman and OLS age tests of the eight measures in all mice, with q-values.
- `results/age_tests_males.csv`: the same tests in male mice.
- `results/high_cells.csv`: microglial-part high cells against other cells in each age group.
- `results/compare_before_after.csv`: rho, q-values and age coefficient of each measure from an earlier run beside the current ones, written when `--before` is given.
- `results/human/donor_summary.csv`: age, sex, microglia count, oligo fraction and per-set measures for each human donor.
- `results/human/signature_split.csv`: expression in microglia and in each sampled subclass, and the part of each human signature gene.
- `results/human/age_tests.csv`: Spearman and OLS age tests across the 40 donors.
- `results/human/age_tests_min100.csv`: the same tests in donors with at least 100 microglia.
- `results/human/age_tests_oligo_adjusted.csv`: the tests with the donor's oligo fraction added to the OLS model.
- `results/human/high_cells.csv`: microglial-part high microglia against other microglia in each age group.
- `results/human/donor_depth.csv`: library tag, median microglial counts and genes, and cells kept after downsampling for each donor.
- `results/human/age_tests_downsampled.csv`: the age tests on depth-matched scores.
- `results/human/age_tests_batch_adjusted.csv`: the age tests with deep library and log median count added to the OLS model.
- `results/human/age_tests_deep_only.csv`: the depth-matched age tests in deep-library donors.
- `results/human/negative_control.csv`: Spearman correlations with age for 100 expression-matched random gene sets.
- `results/proxy/`: the outputs of the earlier 9-gene proxy analyses.
