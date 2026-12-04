# ClonoCNV example

This example uses read counts from 200 P3 cells across 13,347 hg19 genomic bins at 200 kb resolution. It starts from the supplied count matrices and runs breakpoint detection and absolute copy-number inference.

## Input files

| File | Contents |
| --- | --- |
| `Readcount-P3-hg19-200000bp.tsv` | Observed read counts per bin and cell. |
| `Imputed-P3-hg19-200000bp.tsv` | Imputed, normalized read depths for the same bins and cells. |
| `normals.tsv` | Example of the optional normal-cell list. It contains one column with the header `cell_id`. |

Both matrices begin with `chr`, `start`, and `end`, followed by one column per cell.

## Quick start

Install the R dependencies with `install.packages(c("mixtools", "withr"))`. From the repository root, run [`bpDetect.R`](../scripts/bpDetect.R) with the supplied imputed matrix and observed counts. The third argument is the bin size in base pairs.

```sh
Rscript scripts/bpDetect.R examples/Imputed-P3-hg19-200000bp.tsv examples/Readcount-P3-hg19-200000bp.tsv 200000 results/p3
```

This command identifies normal reference cells automatically. If you have a predefined list of normal cells, append `--normal-cells path/to/normals.tsv`. Use the format shown in `examples/normals.tsv` and match each `cell_id` to a matrix column name.

The script writes the following files to `results/p3/` with the prefix `BpDetect-P3-hg19-200000bp-`.

| Suffix | Contents |
| --- | --- |
| `bin_cn_mat.tsv` | Inferred absolute integer copy numbers per bin and cell. |
| `seg_cn_mat.tsv` | Inferred absolute integer copy numbers per segment and cell. |
| `bin_logratio_mat.tsv` | Segmented log₂ read depth ratios reported per bin and cell. |
| `seg_logratio_mat.tsv` | Log₂ read depth ratios per segment and cell. |
| `parameters.txt` | Run parameters, including the source of the normal reference cells. |

## Run imputation from observed counts

To run [`imputation.R`](../scripts/imputation.R), install its R dependencies with `install.packages(c("RANN", "igraph", "glmnet", "withr"))`. Run the following commands from the repository root to generate an imputed matrix and use it for copy-number inference.

```sh
Rscript scripts/imputation.R examples/Readcount-P3-hg19-200000bp.tsv results/p3-from-counts
Rscript scripts/bpDetect.R results/p3-from-counts/Imputed-P3-hg19-200000bp.tsv examples/Readcount-P3-hg19-200000bp.tsv 200000 results/p3-from-counts
```
