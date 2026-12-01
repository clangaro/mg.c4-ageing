# mgc4-ageing

## What this tests

Han, Rexach and colleagues described mg.C4, a microglial state in human tauopathy brains (*Nat Commun* 2026, doi:10.1038/s41467-026-73007-1), in a cohort that was age-matched and so could not show whether the state changes with age. This repository scores human hippocampal microglia from donors aged 20 to 95 against the paper's mg.C4 marker genes and tests whether the scores change with age.

## Data

The mg.C4 genes come from Supplementary Data 12 of the paper, the file `41467_2026_73007_MOESM2_ESM.xlsx`, which you download from the journal and copy to `data/`. Sheet 12 lists ArchR gene scores from snATAC-seq for 50 subclusters, each compared with the other subclusters of its own cell type. The signature is every gene listed for mg.C4 with FDR of at most 0.05 and Log2FC of at least 1, which gives 508 genes; the analysis stops if the count differs.

The microglia come from the human hippocampus multiome study of Zemke and colleagues, GEO series GSE278576. It covers 40 neurotypical donors aged 20 to 95, ten in each of the age groups 20-39, 40-59, 60-79 and 80-100, with five men and five women in each group. Its cell metadata holds 295,033 cells with the authors' subclass labels, 15,225 of them in the Microglia subclass. Two kinds of file are needed:

- `GSE278576_hippocampus_RNA_seurat_object_filtered_cells_metadata.tsv.gz` from the GEO series page, copied to `data/human/` as downloaded. An uncompressed copy named `GSE278576_hippocampus_RNA_seurat_object_filtered_cells_metadata.tsv` also works; when both are present, the `.tsv.gz` is read.
- The 40 per-donor files `GSE278576_<donor>_raw_feature_bc_matrix.h5` from the series' supplementary folder. The analysis downloads them to `data/human/h5/` on its first run, about 5 GB in all, and skips any file already there at the size GEO lists.

In the metadata, 22 donors have barcodes of the form `<donor>_deep_<barcode>`, while their h5 files hold the plain barcode. The analysis matches these with the `deep_` tag removed, keeps the tag as the donor's library tag, and stops if any metadata cell is missing from its donor's file.

## How to run

Run these from the repository root, since `data/` and `results/` are relative paths.

```bash
conda env create -f environment.yml        # installs the package with pytest and ruff
conda activate mgc4-ageing
cp ~/Downloads/41467_2026_73007_MOESM2_ESM.xlsx data/
mkdir -p data/human
cp ~/Downloads/GSE278576_hippocampus_RNA_seurat_object_filtered_cells_metadata.tsv.gz data/human/
python -m mgc4_ageing.human                 # downloads the h5 files if needed and writes results/human/
python -m pytest
```

In an existing environment, `pip install -e ".[dev]"` installs the package with pytest and ruff. The tests use small fixture files in `tests/fixtures/` and need no network access.

## Method

The signature genes are matched to the 10x gene names by their symbols as given in Supplementary Data 12, with no conversion. Some of those symbols have since been renamed. The package includes an HGNC lookup, `mgc4_ageing.hgnc`, which reads the HGNC complete set and returns the current symbol for an outdated one, accepting a match only when exactly one approved symbol lists it as a previous or alias symbol. The analysis does not apply this lookup at present, so genes whose symbol in the table differs from the 10x gene name are left out.

Each matched gene is assigned to one of three parts using the non-microglial cells of the same study. Up to 2,000 cells of each non-microglial subclass are sampled across donors with a fixed seed; the brain macrophage subclass Macro is left out. A gene is enriched in a subclass when its mean log-normalised expression there is at least twice that in microglia and it is detected in at least 20% of that subclass's cells. Genes enriched in oligodendrocytes (subclass Oligo) form the oligodendrocyte part, genes enriched in any other subclass and not in oligodendrocytes form the other-cell-type part, and genes enriched in none form the microglial part.

Only cells of the Microglia subclass are scored. Counts are scaled to 10,000 per cell and log1p-transformed, and a cell's score for a gene set is the mean expression of the set minus the mean expression of control genes, following Seurat's AddModuleScore and scanpy's score_genes (Tirosh et al., *Science* 2016). Genes are split into 25 bins by mean expression, and up to 50 control genes are drawn, with a fixed seed, from each bin that holds a set gene. Each cell is scored for the full signature and for each of the three parts.

The donor is the unit of analysis. For each set, a cell is high when its score is above the 95th percentile of scores among microglia from the 20-39 group. Each donor contributes its mean score and its fraction of high cells for each of the four sets, which makes eight measures. Each measure is tested against age with a Spearman correlation and with an ordinary least squares fit of `measure ~ Age + sex`, and the age coefficient per year is reported with its 95% confidence interval and p-value. Benjamini-Hochberg q-values are computed across the eight measures, separately for the Spearman and OLS p-values. The tests are repeated without donors that have fewer than 100 microglia, and with the donor's fraction of cells labelled Oligo added to the OLS model as a measure of how much oligodendrocyte RNA surrounded the nuclei. An identity check compares microglial-part high cells with the other microglia in each age group on mean log-normalised P2RY12, TMEM119 and CX3CR1, the oligodendrocyte-part score and the number of donors.

Library depth is checked in four further ways. In the depth-matched analysis, every microglial cell's raw counts are downsampled without replacement to the same total, the 10th percentile of microglial counts, before log-normalisation and scoring; cells below that total are dropped, and the eight measures are tested again. A batch-adjusted model adds to the OLS on the original scores whether the donor's library is a deep library and the log of the donor's median microglial count. A deep-batch test repeats the depth-matched tests in the deep-library donors alone, with high-cell thresholds from their own 20-39 microglia. As a negative control, 100 random gene sets of the size of the microglial part, each gene drawn from the same expression bin as a microglial-part gene and outside the signature, are scored with the depth-matched pipeline, and the Spearman correlation of each set's per-donor mean score and high-cell fraction with age is recorded.

## Limitations

The signature comes from chromatin accessibility gene scores in cortical tissue from tauopathy brains, and here it is tested with RNA in the hippocampus of neurotypical donors.

The 22 deep-library donors include all ten donors aged 80 to 100, seven aged 20 to 39, four aged 60 to 79 and one aged 40 to 59, so age and library batch overlap. Deep libraries have more counts per microglial nucleus. Downsampling matches the total count per cell, and library-specific differences in which genes are captured can remain after it.

Some donors have fewer than 100 microglia, which makes their per-donor values less precise.

## Outputs

- `results/human/donor_summary.csv`: age, sex, microglia count, fraction of cells labelled Oligo and the eight measures for each donor.
- `results/human/signature_split.csv`: expression in microglia and in each sampled subclass, the subclasses each gene is enriched in, and its part.
- `results/human/age_tests.csv`: Spearman and OLS age tests of the eight measures across the 40 donors.
- `results/human/age_tests_min100.csv`: the same tests in donors with at least 100 microglia.
- `results/human/age_tests_oligo_adjusted.csv`: the tests with the donor's Oligo fraction added to the OLS model.
- `results/human/high_cells.csv`: microglial-part high microglia against the other microglia in each age group.
- `results/human/donor_depth.csv`: library tag, median microglial counts and genes, and cells kept after downsampling for each donor.
- `results/human/age_tests_downsampled.csv`: the age tests on depth-matched scores.
- `results/human/age_tests_batch_adjusted.csv`: the age tests with deep library and log median count added to the OLS model.
- `results/human/age_tests_deep_only.csv`: the depth-matched age tests in deep-library donors.
- `results/human/negative_control.csv`: Spearman correlations with age for 100 expression-matched random gene sets.

Earlier mouse analyses are kept under the git tag `mouse-analysis`.
