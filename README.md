# scProtocol - Single-Cell Analysis Pipeline

scProtocol is an R/Shiny application for interactive single-cell RNA sequencing (scRNA-seq) analysis and visualization. It provides a graphical interface for exploring data, running a basic analysis pipeline, and examining results.

## Overview

The application brings together data import, quality control, clustering, cell type annotation, differential expression, functional enrichment, and visualization in one interface.

### Key capabilities

- Import expression profiles or process FASTQ files with Cell Ranger.
- Perform quality control, normalization, dimensionality reduction, and clustering.
- Integrate datasets with Harmony.
- Identify marker genes and annotate cell types manually or with a large language model (LLM).
- Visualize gene expression and compare groups using cell-level or pseudobulk differential expression analysis.
- Explore functional enrichment and infer copy number variation with inferCNV.

## Features

### Basic pipeline

- Import single-cell data and cell metadata.
- Inspect quality control metrics and filter cells.
- Identify variable features, reduce dimensions with PCA and UMAP or t-SNE, and cluster cells.
- Perform optional batch correction with Harmony.
- Identify cluster markers with Seurat or COSG.
- Assign cell types manually or with LLM-assisted annotation.

LLM-assisted annotation sends marker-gene information and analysis context to an external service. Review the service's data handling policies before use and do not submit information you cannot share. Some providers require an API key; do not commit keys to this repository.

### Analysis tools

- **Gene expression:** explore expression patterns in selected cell populations.
- **Differential expression:** compare groups using Seurat or a pseudobulk approach.
- **Functional enrichment:** explore GO and KEGG results for differential genes.
- **inferCNV:** examine inferred copy number variation relative to selected reference cells.

Pseudobulk analysis relies on biological samples as replicates. See the [pseudobulk FAQ](app/faq/10-What%20is%20the%20pseudobulk%20method%20in%20DE%20analysis.md) for a discussion of experimental replication.

## Getting Started

### Requirements

- An R environment with Shiny, Seurat, and the other packages used by the application. The repository currently does not include a complete dependency manifest or a lockfile; see `app/global.R` and the namespaced calls in `app/server/` and `app/utils/` for package requirements.
- A Linux environment is recommended for the current version: `app/global.R` reads `/proc/meminfo` to detect available memory. Running directly on macOS or Windows may require adapting that code.
- Cell Ranger and a compatible reference genome are required only for the FASTQ import workflow.

The repository does not currently include an installation script or a Docker configuration. Package versions and a complete installation procedure have not yet been specified.

### Clone the repository

```bash
git clone https://github.com/zhongzhonglab/scProtocol.git
cd scProtocol
```

### Run the application

After setting up the required R packages, run the following from the repository root:

```r
shiny::runApp("app")
```

Open the address printed in the R console in a web browser. The application creates local output directories and an SQLite database under `app/`; use a writable working copy. The database initialization in the current code recreates `app/SQL/scprotocol.sqlite` on startup, so do not rely on that file for persistent storage.

## Data Input

The application supports the following import routes:

- **Expression profile directory:** 10x Genomics matrix files, an `.h5` file, or a CSV count matrix, organized as a single sample directory or as per-sample subdirectories.
- **Single file:** a Seurat object in `.qs2`, `.qs`, or `.RData` format, an `.h5ad` file, or a CSV count matrix.
- **FASTQ:** Cell Ranger-compatible `.fastq.gz` files, together with a Cell Ranger reference genome.

CSV count matrices should have genes as rows and cells as columns. See [How do I prepare and import data?](app/faq/01-How%20do%20I%20prepare%20and%20import%20data.md) for directory layouts and FASTQ requirements.

The local example file `app/so_cleft_lip_and_palate_NC202501_3.qs` is not included in the GitHub repository. To try the application after cloning, provide your own compatible dataset.

## Typical Workflow

1. Open **Basic Pipeline** and import expression profiles or FASTQ-derived data.
2. Review quality control metrics and apply appropriate filters.
3. Normalize the data, calculate embeddings, and cluster cells; use batch correction when appropriate.
4. Inspect marker genes and annotate cell types.
5. Open **Analysis Tools** to explore expression, compare groups, run enrichment analysis, or use inferCNV.
6. Review and export the available plots and results.

## Project Structure

```text
scProtocol/
├── README.md
└── app/
    ├── global.R             # Shared configuration and functions
    ├── ui.R                 # Shiny interface
    ├── server.R             # Server entry point
    ├── server/              # Analysis server components
    ├── utils/               # Analysis helper functions
    ├── extdata/             # Gene annotations and gene sets
    ├── faq/                 # Data import and analysis guidance
    └── www/                 # Images and styles
```

## Documentation and Questions

- [Data preparation and import](app/faq/01-How%20do%20I%20prepare%20and%20import%20data.md)
- [LLM-assisted cell type annotation](app/faq/02-How%20does%20scProtocol%20perform%20cell%20type%20annotation%20with%20large%20language%20models.md)
- [Pseudobulk differential expression](app/faq/10-What%20is%20the%20pseudobulk%20method%20in%20DE%20analysis.md)

For questions, suggestions, or bug reports, please open an issue on [GitHub](https://github.com/zhongzhonglab/scProtocol/issues).

## Acknowledgments

scProtocol builds on tools from the R, Shiny, and single-cell analysis communities, including Seurat, Harmony, COSG, clusterProfiler, inferCNV, and DeepCellSeek. The LLM annotation workflow adapts selected functions from [DeepCellSeek](https://github.com/ZhangLab-Kiz/DeepCellSeek).

## Author

**Zhongzhong Lab**  
GitHub: [@zhongzhonglab](https://github.com/zhongzhonglab)
