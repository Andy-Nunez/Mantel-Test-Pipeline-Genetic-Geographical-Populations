# Mantel Test Pipeline for Genetic Variances in Geographical Populations

This repository contains a statistical pipeline for performing Mantel tests to analyze the correlation between genetic and geographic distance matrices across different population datasets.

## Overview

The Mantel test is used to assess the correlation between two distance matrices, commonly applied in population genetics to test for isolation by distance (IBD) - the hypothesis that genetic differentiation increases with geographic distance.

## Datasets

This pipeline analyzes three datasets:

1. **GIGEO** (18×18): Complete dataset with 18 populations
2. **REGIONES** (6×6): Regional subset with 6 populations  
3. **ACGEO** (7×7): Another geographic subset with 7 populations

## Files

- `cleaned data/jupyter_with_R.ipynb` - Jupyter notebook with R kernel containing the full analysis
- `cleaned data/R_script.R` - Standalone R script version of the analysis
- `cleaned data/*_genetic_matrix.csv` - Genetic distance matrices
- `cleaned data/*_geo_matrix.csv` - Geographic distance matrices

## Requirements

```r
install.packages(c("vegan", "ggplot2", "pheatmap", "dplyr", "kableExtra"))
```

## Usage

### Using Jupyter Notebook

1. Open `cleaned data/jupyter_with_R.ipynb` in Jupyter with R kernel
2. Run all cells sequentially

### Using R Script

1. Set your working directory or update the path in the script
2. Source the R script:

```r
source("cleaned data/R_script.R")
```

## Analysis Output

The pipeline produces:

- Mantel test statistics (r, p-value, permutations)
- Scatterplots showing isolation by distance patterns
- Heatmaps of distance matrices
- Summary table of all test results

## Methodology

- **Test**: Mantel test with Pearson correlation
- **Permutations**: 9,999 (for robust p-value estimation)
- **Approach**: Pairwise comparison of geographic and genetic distance matrices

## License

This project is open source and available for research and educational purposes.
