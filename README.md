# RNA-seq Explorer

[![Code checks](https://github.com/rajat344/RNAseq-Explorer/actions/workflows/code-checks.yml/badge.svg)](https://github.com/rajat344/RNAseq-Explorer/actions/workflows/code-checks.yml)

Downstream analysis of bulk RNA-seq data: how do treatments change gene expression in human stromal samples under three tumour microenvironment conditions?

**Data:** NCBI GEO [GSE335921](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335921) (36 samples, 4 donors, 58,735 genes). The analysis starts from processed counts, not FASTQ.

## Key findings
Significant genes (DESeq2, adjusted p < 0.05, design `~ donor + treatment`), each treatment vs its control:

| Microenvironment | Treatment | Significant | Up | Down |
|---|---|---|---|---|
| 1 | 5-FU | 870 | 380 | 490 |
| 1 | Oxaliplatin | 440 | 195 | 245 |
| 2 | 5-FU | 432 | 173 | 259 |
| 2 | Oxaliplatin | 421 | 159 | 262 |
| 3 | Immunotherapy | 154 | 81 | 73 |
| 3 | Chemotherapy + Immunotherapy | 1,292 | 730 | 562 |

The combined treatment in microenvironment 3 had the most significant genes, about 8 times as many as immunotherapy alone. Gene counts alone do not show effect size or mechanism.

## Plots
![PCA of samples](figures/qc/pca_samples.png)
![Volcano plot: chemotherapy + immunotherapy](figures/differential_expression/Microenvironment_3_Chemotherapy_Immunotherapy_vs_Control_volcano.png)

## Workflow
Validation → QC and PCA (Python) → DESeq2 (R) → GO and Reactome enrichment → Shiny app

## Run it
```bash
pip install -r requirements.txt
python scripts/qc.py
python scripts/pca.py
python scripts/correlation.py
```
In R, from the project root:
```r
source("scripts/differential_expression.R")
source("scripts/enrichment.R")
shiny::runApp("app")
```
R packages: DESeq2, clusterProfiler, org.Hs.eg.db, ReactomePA, enrichplot, ggplot2, shiny.

More detail: [docs/pipeline.md](docs/pipeline.md)

## Limitations
- No raw-read processing (FASTQ QC, trimming, alignment or quantification)
- One public dataset, with no experimental validation
- Gene ID mapping rates differ between comparisons

## Author
Rajat Kandpal, B.Tech Biotechnology
