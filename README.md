# Comp-Tools-HW2

Homework 2 for BioE Computational Tools (Fall 2026): a reproducible analysis
of stickleback RNA-seq counts in Python and Quarto.

## Overview

The dataset contains gut gene-expression counts for 80 stickleback fish
from two host genotypes raised under two microbiota treatments (conventional
vs. mono-associated; n = 20 per group), across 600 genes. The analysis selects
the four genes with the lowest mean expression, summarizes them by genotype and
microbiota group, and fianlly compares the mean and variance of the genes to the
Poisson expectation. The Quarto report regenerates every table, figure and
in-text number from the data on each render.

## Data

| Data | Source | Location in repo |
|------|--------|------------------|
| Gene counts + sample metadata (`Stickle_RNAseq.tsv`) | [course page / Canvas] | `data/` (not tracked) |

Raw data are not stored in this repository (`data/` is in `.gitignore`).
To reproduce, place `Stickle_RNAseq.tsv` in `data/`.

## Repository structure

```
Comp-Tools-HW2/
├── README.md                    <- you are here
├── environment.yml              <- conda environment
├── data/                        <- raw data (not tracked; add Stickle_RNAseq.tsv)
├── scripts/
│   └── analyze_stickleback.py   <- reshape, gene choice, tables, figures
├── results/                     <- tables (.csv) and figures (.svg, .png)
├── report.qmd                   <- Quarto report source
└── report.html                  <- rendered report
```

## Requirements

- Python 3.12.10 with `pandas`, `matplotlib`, and `jupyter`
- Quarto >= 1.4 (for inline Python in the report)

Recreate the environment with:

```bash
conda env create -f environment.yml
conda activate hw2
```

## Reproducing the analysis

From the project root:

```bash
# 1. run the analysis; writes tables and figures to results/
python3 scripts/analyze_stickleback.py

# 2. render the report (re-runs the script, builds report.html)
quarto render report.qmd
```

Expected runtime: around or below 1 minute on a laptop.

## Contact

andco@uoregon.edu
