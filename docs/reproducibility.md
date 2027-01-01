# Reproducibility

## Current status

The repository contains a Python dependency list in `requirements.txt`. Python package versions are not pinned. R dependencies are listed in the README, but the repository does not yet contain an `renv.lock` file.

The GitHub Actions workflow checks Python syntax and project input integrity, executes the Python QC/PCA/correlation/design stages, and parses the R scripts. It does not install the full R/Bioconductor analysis environment or execute the DESeq2, enrichment, or Shiny stages.

## Capture the R environment

Run the following from the repository root in an R session:

```r
install.packages("renv")
renv::init()
```

Install the analysis packages into the project library:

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

Record the installed project dependencies:

```r
renv::snapshot()
```

This creates or updates `renv.lock`. Commit that file and the generated `renv/activate.R` and `.Rprofile` files so another machine can restore the recorded package versions.

## Restore the recorded R environment

After an `renv.lock` file has been committed, a fresh checkout can restore the project library with:

```r
install.packages("renv")
renv::restore()
```

Do not claim that the R environment is locked until `renv.lock` has been generated, reviewed, and committed.

## Record the analysis inputs and outputs

Before running the analysis, record the repository commit:

```bash
git rev-parse HEAD
```

Run the workflow in the order documented in [pipeline.md](pipeline.md). Keep the input count matrix and sample metadata unchanged for a reproducible rerun, and retain the generated QC, differential-expression, enrichment, and mapping summaries.

The enrichment script writes `mapping_summary.csv` alongside `enrichment_summary.csv`. Review mapping counts before interpreting GO or Reactome results. The committed enrichment tables and figures may be stale relative to the current scripts; regenerate them after updating the environment.

## Scope of validation

A successful syntax and input-integrity CI run does not establish that the full statistical workflow executes successfully or that its biological conclusions are valid. Full validation requires executing the pipeline with the recorded environment and reviewing the generated outputs.
