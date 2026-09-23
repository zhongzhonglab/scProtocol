scProtocol supports three import routes.

**1. Import a directory of per-sample data**

Two directory structures are accepted:

- A parent directory containing one or more subdirectories, each of which corresponds to one sample. Each sample subdirectory must contain a 10x Genomics output (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz` or `genes.tsv.gz`), a single `.h5` file, or a single `.csv` count matrix (genes as rows, cells as columns).
- A single sample directory as described above. In this case, the data of one sample are imported directly.

Select the directory via *Load Data → Directory*. When multiple samples are present, they are merged into a single Seurat object.

**2. Import a single file**

Via *Load Data → File*, scProtocol accepts the following formats:

| Format                  | Requirements                                            |
| ----------------------- | ------------------------------------------------------- |
| `.qs2`, `.qs`, `.RData` | Must contain a Seurat object.                           |
| `.h5ad`                 |                                                         |
| `.csv`                  | A count matrix with genes as rows and cells as columns. |

**3. Import raw FASTQ files**

If the selected directory contains `.fastq.gz` files, scProtocol launches `cellranger count` in the background (one run per immediate subdirectory). Just like the first import route, two directory structures are also accepted. Before starting, you should:

1. (a) ensure that the paired-end read files of every sample follow the Cell Ranger naming convention, i.e., `{Sample}_S1_L00X_R1_001.fastq.gz` and `{Sample}_S1_L00X_R2_001.fastq.gz`, where `X` denotes the lane number;
2. specify the resource limits (CPU cores, memory);
3. click **Folder of reference genome** button to select a valid Cell Ranger reference directory (identifiable by `reference.json`). If you do not yet have a reference, download the appropriate pre-built genome from the <a href="https://www.10xgenomics.com/support/software/cell-ranger/downloads#reference-downloads" target="_blank">official 10x Genomics website</a>;
4. click **Folder of fastq** button to select directory contains `.fastq.gz` files.

When finished, click **Import results into platform** button to load the `filtered_feature_bc_matrix` outputs. Intermediate results  (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`) can also be downloaded as a compressed archive by click **Download 10x results** button.
