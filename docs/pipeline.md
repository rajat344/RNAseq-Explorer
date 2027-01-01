# RNA-seq Explorer: pipeline notes

## Scope and inputs

This repository implements downstream analysis of processed human bulk RNA-seq gene-level counts from GEO accession [GSE335921](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335921).

The downstream workflow expects:

- `data/processed/counts.csv`: one row per gene, a `gene_id` column, and one integer raw-count column per sample. Sample columns use the `_count` suffix.
- `metadata/samples.csv`: one row per sample, with `sample`, `geo_accession`, `donor`, `microenvironment`, and `treatment` columns.

The optional `scripts/prepare_data.py` step requires the GEO supplementary files `GSE335921_raw_gene_matrix.txt.gz` and `GSE335921_family.soft.gz` in `data/raw/`. Those files must be obtained separately from GEO.

## Execution order

Run commands from the repository root unless otherwise stated.

1. Optional data preparation: `python scripts/prepare_data.py`
2. Sample and gene QC: `python scripts/qc.py`
3. PCA: `python scripts/pca.py`
4. Sample correlation: `python scripts/correlation.py`
5. Experimental design summaries: `python scripts/design.py`
6. Differential expression: `Rscript scripts/differential_expression.R`
7. Differential-expression plots and top-gene tables: `Rscript scripts/de_visualization.R`
8. GO and Reactome enrichment: `Rscript scripts/enrichment.R`
9. Interactive results exploration: `shiny::runApp("app")` in R from the repository root.

## Quality control and exploratory analysis

The Python QC script reports library sizes, detected genes, and gene-level detection summaries. PCA is performed on log2(CPM + 1) values for up to 5,000 genes with the highest variance. The correlation script calculates Pearson correlations across samples using the same log-CPM transformation.

Before analysis, the Python scripts validate count-column naming, sample matching, gene identifiers, missing values, and non-negative integer count values. The design summary additionally checks that each donor has exactly one sample per treatment and microenvironment. These checks validate the structure of the supplied input; they do not establish the biological validity of the dataset.

These are exploratory summaries. They do not replace raw-read QC, batch-effect assessment, or an investigation of potential outlier samples.

## Differential expression model

The R script splits the dataset by microenvironment and fits a DESeq2 model within each subset:

```r
design = ~ donor + treatment
```

Within each microenvironment, each listed treatment is contrasted against Control. This is a donor-adjusted treatment comparison. It is not a single model testing treatment-by-microenvironment interaction, and the resulting contrasts should not be interpreted as a formal test of differences between microenvironments.

The script checks that counts are non-negative integers and that count columns and metadata samples match. Statistical significance is summarized using Benjamini-Hochberg adjusted p-value < 0.05.

## Enrichment

For each comparison, genes with a non-missing log2 fold change form the tested-gene background. Genes with adjusted p-value < 0.05 are split into upregulated and downregulated sets. Ensembl identifiers have version suffixes removed before mapping.

GO Biological Process enrichment uses `clusterProfiler::enrichGO`; Reactome analysis uses `ReactomePA::enrichPathway`. Both use the mapped tested-gene background and Benjamini-Hochberg adjustment. Identifier mapping is not guaranteed to be one-to-one, so mapping summaries are written alongside enrichment results.

Enrichment is exploratory and depends on the tested background, annotation version, identifier mapping, and statistical thresholds. It does not establish causal mechanisms.

## Outputs

- `results/qc/`: sample/gene QC summaries, PCA coordinates, correlation matrix.
- `results/design/`: group counts, donor summaries, contrast plan, design matrix.
- `results/differential_expression/`: complete comparison tables, summary tables, and top-gene tables.
- `results/enrichment/`: GO and Reactome result tables, enrichment and mapping summaries.
- `figures/`: QC, design, differential-expression, and enrichment plots.

## Reproducibility notes

Python package names are listed in `requirements.txt`, but versions are not pinned. R dependencies are installed through Bioconductor; an `renv.lock` file has not yet been added. For strict reproducibility, record R, Bioconductor, and package versions alongside the analysis outputs.

The scripts are intended to be run in the order above. The DE and enrichment stages use the committed processed count matrix and metadata as their starting inputs.
