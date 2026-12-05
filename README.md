# ClonoCNV

ClonoCNV is an R package for clone-aware copy number inference from shallow single-cell DNA sequencing data. It counts aligned reads in genomic bins, imputes read depths within cell groups, and infers shared breakpoints and absolute copy numbers.

## Installation

Choose one of the two dependency installation methods below, then install ClonoCNV in the same R environment.

### Option 1. Install dependencies with BiocManager

Run these commands in R to install the required packages from CRAN and Bioconductor.

```r
install.packages(c("BiocManager", "remotes"))

BiocManager::install(
  c(
    "RANN", "Matrix", "igraph", "glmnet", "withr", "MASS", "mixtools",
    "Biostrings", "GenomeInfoDb", "GenomicRanges", "IRanges",
    "Rsamtools", "rtracklayer", "S4Vectors"
  ),
  ask = FALSE,
  update = FALSE
)
```

### Option 2. Install dependencies with Conda (Linux)

Run these commands in a Linux terminal to create an R 4.4 environment with prebuilt dependencies. This option avoids compiling dependencies such as `XML` from source.

```bash
conda create -n clonocnv --override-channels \
  -c conda-forge -c bioconda --strict-channel-priority \
  r-base=4.4 r-remotes r-xml \
  r-rann r-matrix r-igraph r-glmnet r-withr r-mass r-mixtools \
  bioconductor-biostrings bioconductor-genomeinfodb \
  bioconductor-genomicranges bioconductor-iranges \
  bioconductor-rsamtools bioconductor-rtracklayer bioconductor-s4vectors

conda activate clonocnv
R
```

### Install ClonoCNV

After either option completes, run the following in the same R environment.

```r
remotes::install_github(
  "CuiYue0606/ClonoCNV",
  dependencies = FALSE,
  upgrade = "never"
)

library(ClonoCNV)
```

## Input files and functions

| Function | Inputs | Output |
| --- | --- | --- |
| `ClonoCNV::count()` | Cell and BAM lists, reference FASTA, genome assembly, and reference annotations | Read count TSV |
| `ClonoCNV::impute()` | Read count TSV, with optional cell group assignments | Imputed read-depth TSV |
| `ClonoCNV::detect()` | Read count and imputed read-depth TSVs, with an optional list of normal reference cells | Bin- and segment-level copy numbers and log₂ read depth ratios |

### Start from aligned BAM files

Create a cell ID list and a BAM path list with one entry per line in matching order. Use the uncompressed FASTA used for BAM alignment and download the mappability and blacklist files for your assembly. See the [reference documentation](reference/README.md) for filenames and download sources.

```r
counts_file <- ClonoCNV::count(
  bin_size = 200000,
  genome = "hg19",
  fasta_file = "alignment.fa",
  cell_list = "cells.txt",
  bam_list = "bam_paths.txt",
  output_dir = "results/sample",
  reference_dir = "reference"
)
```

Use the returned `counts_file` as the input to `impute()` and `detect()` below.

### Start from an existing count matrix

Use your own count TSV or download the [P3 example files](examples/README.md). The example matrices are distributed in this repository. From its root directory, use the following paths for P3.

```r
counts_file <- "examples/Readcount-P3-hg19-200000bp.tsv"
imputed_file <- ClonoCNV::impute(
  counts_file = counts_file,
  output_dir = "results/p3"
)

result_files <- ClonoCNV::detect(
  counts_file = counts_file,
  imputed_file = imputed_file,
  bin_size = 200000,
  output_dir = "results/p3"
)

result_files[["seg_cn_mat"]]
```

To use the supplied imputed matrix, set `imputed_file <- "examples/Imputed-P3-hg19-200000bp.tsv"` and call `detect()` directly. The default detects normal reference cells automatically. To supply a list, pass its path as `normal_cells`. The TSV must contain a single column named `cell_id`. See the [example documentation](examples/README.md) for the result file descriptions.

## Command-line scripts

The original `Rscript` commands are available from a clone of this repository and use the same code as the package. Run them from the repository root.

```sh
Rscript scripts/calculatecounts.R --help
Rscript scripts/imputation.R --help
Rscript scripts/bpDetect.R --help
```
