# scProtocol - Single-Cell Analysis Pipeline

A comprehensive Shiny-based application for single-cell RNA sequencing (scRNA-seq) data analysis and visualization.

## Overview

`scProtocol` is a web-based single-cell analysis platform built with R/Shiny, providing an intuitive interface for comprehensive scRNA-seq data exploration, quality control, dimensionality reduction, cell type annotation, and differential expression analysis.

### Key Capabilities:

- Quality control and filtering
- Dimensionality reduction (PCA, UMAP, t-SNE)
- Cell clustering and annotation
- Differential gene expression analysis
- Pseudotime trajectory analysis
- Gene set enrichment analysis (GSEA)
- SCENIC regulatory network analysis

---

## Features

### Core Analysis Modules

#### 1. Basic Analysis
- Quality control metrics visualization
- Cell and gene filtering
- Normalization methods
- Dimensionality reduction

#### 2. Differential Expression (DEG)
- Pseudobulk analysis
- Marker gene identification
- Statistical testing with multiple methods

#### 3. Gene Expression Visualization
- Feature plots
- Dot plots
- Ridge plots
- Violin plots

#### 4. Pseudotime Analysis
- Trajectory inference (Slingshot)
- Pseudotemporal ordering
- Branch point detection

#### 5. SCENIC Analysis
- Gene regulatory network inference
- Motif analysis
- Regulon activity scoring

#### 6. Additional Tools
- CytoTrace for stemness scoring
- MiloR for neighborhood analysis
- Virtual knock-out simulations

---

## Installation

### Prerequisites

- R (version 4.0 or higher)
- RStudio (recommended)
- Required R packages (see Dependencies section)

### Clone the Repository

```bash
git clone https://github.com/zhongzhonglab/scProtocol.git
cd scProtocol
```

---

## Quick Start

### Running Locally

1. **Install Required Packages**

```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install dependencies
install.packages(c("shiny", "shinydashboard", "ggplot2", "dplyr"))
BiocManager::install(c("Seurat", "SingleCellExperiment", "scater", "scran"))
```

2. **Run the Shiny App**

```r
library(shiny)
runApp("/path/to/scProtocol/app")
```

Or open `app/server.R` in RStudio and click "Run App".

### Deploy to Shiny Server

```r
# Using rsconnect
library(rsconnect)
deployApp(appName = "scProtocol", 
          appSource = "app/",
          lint = FALSE)
```

---

## Project Structure

```
scProtocol/
├── README.md                      # Documentation
├── .gitignore                     # Git ignore rules
└── app/                          # Shiny application directory
    ├── global.R                  # Global variables and data loading
    ├── ui.R                      # User interface definition
    ├── server.R                  # Server logic
    ├── server/                   # Modular server functions
    │   ├── basic_analysis.R      # Basic analysis module
    │   ├── deg.R                 # Differential expression module
    │   ├── gene_expression.R     # Gene expression visualization
    │   ├── pseudotime.R          # Pseudotime analysis
    │   ├── scenic.R              # SCENIC analysis
    │   └── others/               # Additional modules
    ├── utils/                    # Utility functions
    │   ├── basic_analysis.R      # Core analysis utilities
    │   ├── DEG.R                # DEG helper functions
    │   ├── pseudotime.R          # Pseudotime utilities
    │   ├── scenic.R              # SCENIC utilities
    │   └── qa.R                 # Quality assessment
    ├── faq/                      # Frequently asked questions
    └── www/                      # Static resources
        ├── home.png             # Homepage image
        └── styles.css           # Custom CSS styles
```

---

## Usage

### Step 1: Data Preparation

Supported input formats:
- Seurat object (.rds, .rdata)
- SingleCellExperiment (.h5ad via conversion)
- 10X Genomics (h5 format)
- CSV/TSV expression matrices

### Step 2: Upload Data

Navigate to the "Data Upload" section in the Shiny app and upload your single-cell dataset.

### Step 3: Quality Control

Set filtering thresholds for cells and genes, then review QC metrics such as mitochondrial gene percentage and library size.

### Step 4: Run Analysis

Choose analysis modules from the sidebar:
- Basic clustering and visualization
- Differential expression
- Pseudotime trajectory
- Gene regulatory networks (SCENIC)

### Step 5: Explore Results

Interactive plots and tables allow you to:
- Zoom and pan on UMAP/t-SNE plots
- Export high-resolution figures
- Download result tables for further analysis

---

## Dependencies

### Core R Packages

```r
# Shiny framework
library(shiny)
library(shinydashboard)
library(shinyFiles)
library(shinyWidgets)
library(DT)

# Visualization
library(ggplot2)
library(pheatmap)
library(circlize)
library(ggrepel)

# Single-cell analysis
library(Seurat)
library(SingleCellExperiment)
library(scater)
library(scran)

# Advanced analysis
library(slingshot)      # Trajectory inference
library(miloR)          # Neighborhood analysis
library(cytotrace2)     # Stemness scoring
```

### Version Requirements

- R >= 4.0.0
- Seurat >= 4.0.0
- Shiny >= 1.7.0

---

## FAQ

Common questions and troubleshooting:

1. **How do I prepare and import data?**  
   See the FAQ documentation in the `app/faq/` directory for data format requirements and conversion guides.

2. **How to upload data files?**  
   Step-by-step upload instructions are provided in the Shiny app interface.

3. **Why does not my chart show?**  
   Check that your data meets the minimum quality thresholds and that all required packages are installed.

4. **What is the pseudobulk method in DE analysis?**  
   Pseudobulk analysis aggregates counts from cells within each group before performing differential expression testing, which can reduce technical variation.

---

## Contributing

Contributions are welcome! Here's how you can help:

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/YourFeature`)
3. Commit your changes (`git commit -m 'Add your feature'`)
4. Push to the branch (`git push origin feature/YourFeature`)
5. Open a Pull Request

### Development Guidelines

- Follow R coding style (tidyverse conventions)
- Add comments for complex functions
- Update documentation when adding new features
- Test thoroughly before submitting changes

---

## Author

**Zhongzhong Lab**  
GitHub: [@zhongzhonglab](https://github.com/zhongzhonglab)

For questions or suggestions, please open an issue or contact the maintainer.

---

## License

This project is licensed under the MIT License - see the LICENSE file for details.

---

## References

Key methods and tools used in this project:

- **Seurat**: Stuart et al., Cell 2019
- **SCENIC**: Aibar et al., Genome Biology 2017
- **Slingshot**: Street et al., Genome Biology 2018
- **MiloR**: Goncalves et al., Nature Biotechnology 2021

---

**Last Updated:** September 2024  
**Version:** 1.0.0
