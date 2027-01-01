# RNA-seq Explorer

[![Code checks](https://github.com/rajat344/RNAseq-Explorer/actions/workflows/code-checks.yml/badge.svg)](https://github.com/rajat344/RNAseq-Explorer/actions/workflows/code-checks.yml)

A downstream bulk RNA-seq analysis workflow for studying treatment-associated gene-expression changes across distinct human stromal microenvironments.

RNA-seq Explorer combines Python-based quality control and exploratory analysis with R/Bioconductor differential expression, functional enrichment, pathway analysis, and an R Shiny interface for exploring the generated results.

> **Scope:** This repository starts from a processed gene-level raw-count matrix. It does not perform FASTQ quality control, read alignment, or transcript quantification.

## Project at a glance

| Item | Details |
|---|---|
| Dataset | [GSE335921](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335921) |
| Organism | *Homo sapiens* |
| Data type | Bulk RNA-seq |
| Samples | 36 |
| Genes | 58,735 |
| Experimental factors | Donor, microenvironment, treatment |
| Differential expression | DESeq2 |
| Functional analysis | GO Biological Process, Reactome |
| Interactive interface | R Shiny |

## Research question

How do different treatments affect gene expression across distinct experimental microenvironments, and which biological processes and pathways are associated with those changes?

The analysis compares each treatment with its corresponding control within each microenvironment. Donor is included as a covariate in the differential-expression design to account for donor-associated variation.

## Workflow

```text
Processed gene-count matrix + sample metadata
                    |
                    v
          Input validation
                    |
                    v
       Python quality control
       - Library sizes
       - Detected genes
       - Low-count assessment
       - PCA on log-CPM
       - Sample correlation
                    |
                    v
       Experimental design review
                    |
                    v
      Differential expression
              (DESeq2)
       - Donor-adjusted model
       - Treatment vs control
       - Benjamini-Hochberg FDR
                    |
                    v
       Functional enrichment
       - GO Biological Process
       - Reactome pathways
                    |
                    v
        Tables and visualizations
                    |
                    v
         R Shiny results explorer
```

## Selected outputs

The repository includes generated figures from the current analysis:

### Sample-level quality control

| Library size | PCA |
|---|---|
| ![Library size by sample](figures/qc/library_size.png) | ![PCA of RNA-seq samples](figures/qc/pca_samples.png) |

### Differential expression and enrichment

| Volcano plot | GO Biological Process |
|---|---|
| ![Microenvironment 3 immunotherapy volcano plot](figures/differential_expression/Microenvironment_3_Immunotherapy_vs_Control_volcano.png) | ![Microenvironment 3 combination treatment GO enrichment](figures/enrichment/Microenvironment_3_Chemotherapy_Immunotherapy_vs_Control_Upregulated_GO_BP_dotplot.png) |

These figures are included as representative outputs. They are not a substitute for inspecting the complete result tables and experimental design.

## Analysis details

### 1. Input validation and quality control

The Python scripts read the processed count matrix and sample metadata, check sample matching and gene identifiers, and generate sample- and gene-level QC summaries.

The QC stage includes:

- Library size per sample
- Number of detected genes per sample
- Gene detection and low-count summaries
- PCA using log2(CPM + 1), based on the most variable genes
- Pearson sample-to-sample correlation

The saved exploratory analysis reports that PC1 explains **50.42%** of the variance and PC2 explains **23.28%**. The mean pairwise sample correlation is **0.949**. These are descriptive QC results, not evidence that all samples are free of technical or biological confounding.

### 2. Experimental design

The metadata records 36 samples across three microenvironments, with donor and treatment information. The planned comparisons are:

| Microenvironment | Treatment comparison |
|---|---|
| Microenvironment 1 | 5-FU vs Control |
| Microenvironment 1 | Oxaliplatin vs Control |
| Microenvironment 2 | 5-FU vs Control |
| Microenvironment 2 | Oxaliplatin vs Control |
| Microenvironment 3 | Immunotherapy vs Control |
| Microenvironment 3 | Chemotherapy + Immunotherapy vs Control |

### 3. Differential expression

Differential expression is performed with DESeq2 using the design:

```r
~ donor + treatment
```

For each microenvironment, treatment groups are compared with the corresponding control. The workflow checks that the input contains non-negative integer counts and that count-matrix sample names match the metadata.

Results include base mean, log2 fold change, standard error, Wald statistic, p-value, and adjusted p-value. The project uses **adjusted p-value < 0.05** as its significance threshold.

The currently saved summary reports the following numbers of genes below that threshold:

| Microenvironment | Treatment | Genes with FDR < 0.05 |
|---|---|---:|
| 1 | 5-FU | 870 |
| 1 | Oxaliplatin | 440 |
| 2 | 5-FU | 432 |
| 2 | Oxaliplatin | 421 |
| 3 | Immunotherapy | 154 |
| 3 | Chemotherapy + Immunotherapy | 1,292 |

These counts summarize the committed analysis output; they should be interpreted in the context of the dataset, model, and comparison rather than as independently validated biological findings.

### 4. Functional enrichment and pathway analysis

Significant genes are separated by direction of change. Ensembl identifiers are mapped to Entrez identifiers using `org.Hs.eg.db`.

The workflow runs:

- Gene Ontology Biological Process enrichment with `clusterProfiler`
- Reactome pathway enrichment with `ReactomePA`
- Benjamini-Hochberg multiple-testing correction

Mapping summaries are retained because not every input identifier is guaranteed to map to the annotation databases. Enrichment results are hypothesis-generating and do not establish causal mechanisms.

### 5. Interactive exploration

The Shiny application reads the generated enrichment summary and supports filtering by gene-expression direction and comparison, with plots for mapped genes, GO Biological Process terms, and Reactome pathway terms.

Run the app from the repository root after generating the enrichment results:

```r
shiny::runApp("app")
```

## Repository structure

```text
RNAseq-Explorer/
├── app/
│   └── app.R
├── data/
│   ├── processed/
│   │   └── counts.csv
│   └── raw/
├── metadata/
│   └── samples.csv
├── scripts/
│   ├── qc.py
│   ├── pca.py
│   ├── correlation.py
│   ├── design.py
│   ├── differential_expression.R
│   ├── enrichment.R
│   └── de_visualization.R
├── results/
│   ├── qc/
│   ├── design/
│   ├── differential_expression/
│   └── enrichment/
├── figures/
│   ├── qc/
│   ├── design/
│   ├── differential_expression/
│   └── enrichment/
├── docs/
│   └── pipeline.md
└── README.md
```

## Getting started

### Requirements

- Python 3.9 or later
- R 4.x
- Bioconductor packages compatible with your R installation

### Python environment

From the repository root:

```bash
python -m venv .venv
```

Activate the environment, then install the Python dependencies:

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Run the Python analysis stages:

```bash
python scripts/qc.py
python scripts/pca.py
python scripts/correlation.py
python scripts/design.py
```

If you have downloaded the GEO supplementary files, place `GSE335921_raw_gene_matrix.txt.gz` and `GSE335921_family.soft.gz` in `data/raw/`. The optional preparation script reads those files and rebuilds the processed count matrix and sample metadata:

```bash
python scripts/prepare_data.py
```

The two supplementary files are not generated by this script; obtain them from the [GSE335921 GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335921). The downstream workflow can be run directly using the committed processed matrix and metadata.

### R dependencies

Install the required packages in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "DESeq2",
  "clusterProfiler",
  "org.Hs.eg.db",
  "ReactomePA",
  "enrichplot"
))

install.packages(c("ggplot2", "shiny"))
```

Run differential expression and enrichment from the repository root:

```bash
Rscript scripts/differential_expression.R
Rscript scripts/de_visualization.R
Rscript scripts/enrichment.R
```

Then launch the Shiny application:

```r
shiny::runApp("app")
```

The analysis scripts expect the committed input files at `data/processed/counts.csv` and `metadata/samples.csv`. Run the stages in order because downstream scripts depend on outputs created by earlier stages. Python dependencies are listed in `requirements.txt`, but versions are not pinned. R dependency capture with `renv` is documented in [docs/reproducibility.md](docs/reproducibility.md); an `renv.lock` file has not yet been generated and committed, so exact cross-machine reproducibility is still a work in progress.

## Reproducibility

See [docs/reproducibility.md](docs/reproducibility.md) for instructions to capture and restore the R environment and record analysis provenance.

## Outputs

| Stage | Main outputs |
|---|---|
| Quality control | Sample/gene QC tables, PCA coordinates, correlation matrix |
| Experimental design | Group summaries, donor summaries, contrast plan |
| Differential expression | Comparison-specific result tables and summary |
| Enrichment | GO and Reactome tables, mapping summary |
| Figures | QC, design, differential-expression and enrichment plots |

Generated tables are stored under `results/`; figures are stored under `figures/`.

## Validation status

A GitHub Actions workflow checks Python compilation, runs project input-integrity tests, executes the Python QC/PCA/correlation/design stages, and parses the R scripts on pushes and pull requests. It does not install the Bioconductor analysis dependencies or execute the DESeq2, enrichment, and Shiny stages, and it does not verify the scientific validity of the results.

The enrichment background and identifier-version handling have recently been updated in the analysis script. The committed enrichment tables and figures were generated before that change and should be regenerated with the documented run order before being treated as outputs of the latest code.

## Limitations

- The workflow starts from processed gene-level counts and does not process raw FASTQ files.
- The analysis is based on one public dataset.
- Identifier mapping can exclude genes from downstream enrichment.
- PCA and correlation are exploratory summaries and do not, by themselves, establish data quality or remove batch effects.
- Enrichment results are associations that require biological interpretation and, where appropriate, independent validation.
- Dependency versions are not currently pinned in a lockfile or fully automated environment specification.

## Technologies

**Python:** pandas, NumPy, Matplotlib, scikit-learn

**R / Bioconductor:** DESeq2, clusterProfiler, org.Hs.eg.db, ReactomePA, enrichplot, ggplot2

**Interactive analysis:** Shiny

**Data source:** NCBI Gene Expression Omnibus (GEO), GSE335921

## Author

**Rajat Kandpal**  
B.Tech Biotechnology — Computational Biotechnology

Interests: bioinformatics, computational biology, transcriptomics, biological data science, and AI applications in life sciences.

## Acknowledgements

This project uses publicly available data from the NCBI Gene Expression Omnibus and open-source tools from the R, Bioconductor, and Python ecosystems. Please consult the dataset record and individual package documentation for citation and licensing requirements.
