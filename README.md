# scProtocol - Single-Cell Analysis Pipeline 🧬

A comprehensive Shiny-based application for single-cell RNA sequencing (scRNA-seq) data analysis and visualization.

## 📖 Table of Contents

- [Overview](#overview)
- [Features](#features)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Project Structure](#project-structure)
- [Usage](#usage)
- [Dependencies](#dependencies)
- [FAQ](#faq)
- [Contributing](#contributing)
- [Author](#author)
- [License](#license)

---

## 🎯 Overview

`scProtocol` is a web-based single-cell analysis platform built with R/Shiny, providing an intuitive interface for comprehensive scRNA-seq data exploration, quality control, dimensionality reduction, cell type annotation, and differential expression analysis.

### Key Capabilities:
- ✅ Quality control and filtering
- ✅ Dimensionality reduction (PCA, UMAP, t-SNE)
- ✅ Cell clustering and annotation
- ✅ Differential gene expression analysis
- ✅ Pseudotime trajectory analysis
- ✅ Gene set enrichment analysis (GSEA)
- ✅ SCENIC regulatory network analysis

---

## 🌟 Features

### Core Analysis Modules

1. **Basic Analysis**
   - Quality control metrics visualization
   - Cell and gene filtering
   - Normalization methods
   - Dimensionality reduction

2. **Differential Expression (DEG)**
   - Pseudobulk analysis
   - Marker gene identification
   - Statistical testing with multiple methods

3. **Gene Expression Visualization**
   - Feature plots
   - Dot plots
   - Ridge plots
   - Violin plots

4. **Pseudotime Analysis**
   - Trajectory inference (Slingshot)
   - Pseudotemporal ordering
   - Branch point detection

5. **SCENIC Analysis**
   - Gene regulatory network inference
   - Motif analysis
   - regulon activity scoring

6. **Additional Tools**
   - CytoTrace for stemness scoring
   - MiloR for neighborhood analysis
   - Virtual knock-out simulations

---

## 📦 Installation

### Prerequisites

- R (version 4.0 or higher)
- RStudio (recommended)
- Required R packages (see [Dependencies](#dependencies))

### Clone the Repository

```bash
git clone https://github.com/zhongzhonglab/scProtocol.git
cd scProtocol
```

---

## 🚀 Quick Start

### Method 1: Running Locally

```r
# Install required packages first
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install dependencies
install.packages(c("shiny", "shinydashboard", "ggplot2", "dplyr"))
BiocManager::install(c("Seurat", "SingleCellExperiment", "scater", "scran"))

# Run the Shiny app
library(shiny)
runApp("/path/to/scProtocol/app")
```

### Method 2: Using RStudio

1. Open `app/server.R` in RStudio
2. Click the "Run App" button (▶️ icon)
3. The app will automatically open in your default browser at `http://localhost:3838`

### Method 3: Deploy to Shiny Server

```r
# Using rsconnect
library(rsconnect)
deployApp(appName = "scProtocol", 
          appSource = "app/",
          lint = FALSE)
```

---

## 📁 Project Structure

```
scProtocol/
├── README.md                      # This file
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
    │       ├── about.R           # About page
    │       ├── results.R         # Results summary
    │       └── ...               # More modules
    ├── utils/                    # Utility functions
    │   ├── basic_analysis.R      # Core analysis utilities
    │   ├── DEG.R                # DEG helper functions
    │   ├── pseudotime.R          # Pseudotime utilities
    │   ├── scenic.R              # SCENIC utilities
    │   ├── qa.R                 # Quality assessment
    │   └── others/              # Additional utilities
    ├── faq/                      # Frequently asked questions
    │   ├── 01-How do I prepare and import data.md
    │   ├── 02-Why does not my chart show.md
    │   └── ...                   # More FAQ entries
    └── www/                      # Static resources
        ├── home.png             # Homepage image
        └── styles.css           # Custom CSS styles
```

---

## 💻 Usage

### Step 1: Data Preparation

Supported input formats:
- **Seurat object** (.rds, .rdata)
- **SingleCellExperiment** (.h5ad via conversion)
- **10X Genomics** (h5 format)
- **CSV/TSV** expression matrices

### Step 2: Upload Data

Navigate to the "Data Upload" section in the Shiny app and upload your single-cell dataset.

### Step 3: Quality Control

- Set filtering thresholds for cells and genes
- Review QC metrics (mitochondrial gene percentage, library size, etc.)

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

## 📚 Dependencies

### R Packages

```r
# Core packages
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
library(Scran)

# Trajectory and advanced analysis
library(slingshot)
library(miloR)
library(cytotrace2)
library(SCENIC)
```

### Version Requirements

- R >= 4.0.0
- Seurat >= 4.0.0
- Shiny >= 1.7.0

---

## ❓ FAQ

Common questions and troubleshooting:

1. **[How do I prepare and import data?](app/faq/01-How%20do%20I%20prepare%20and%20import%20data.md)**
   - Data format requirements and conversion guides

2. **[How to upload data files?](app/faq/01-How%20to%20upload%20data%20files.md)**
   - Step-by-step upload instructions

3. **[Why does not my chart show?](app/faq/02-Why%20does%20not%20my%20chart%20show.md)**
   - Troubleshooting visualization issues

4. **[What is the pseudobulk method in DE analysis?](app/faq/10-What%20is%20the%20pseudobulk%20method%20in%20DE%20analysis.md)**
   - Understanding pseudobulk approaches

---

## 🤝 Contributing

Contributions are welcome! Here's how you can help:

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/AmazingFeature`)
3. Commit your changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

### Development Guidelines

- Follow R coding style (tidyverse conventions)
- Add comments for complex functions
- Update documentation when adding new features
- Test thoroughly before submitting changes

---

## 👤 Author

**Zhongzhong Lab**  
GitHub: [@zhongzhonglab](https://github.com/zhongzhonglab)

For questions or suggestions, please open an issue or contact the maintainer.

---

## 📄 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

```
MIT License

Copyright (c) 2024 Zhongzhong Lab

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

---

## 📖 References

Key methods and tools used in this project:

- **Seurat**: Stuart et al., Cell 2019
- **SCENIC**: Aibar et al., Genome Biology 2017
- **Slingshot**: Street et al., Genome Biology 2018
- **MiloR**: Goncalves et al., Nature Biotechnology 2021

---

## 🌟 Stay Updated

- ⭐ Star this repository if you find it useful!
- 🔔 Enable notifications for updates
- 📢 Share with colleagues working on single-cell analysis

---

**Last Updated:** September 2024  
**Version:** 1.0.0
