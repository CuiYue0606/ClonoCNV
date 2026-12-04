##### Bayesian imputation of single-cell read counts #####
# Usage:
# Rscript imputation.R Readcount-SRR_list-hg19-200000bp.tsv results --workers 4
#
# Install the R packages with install.packages(c("RANN", "igraph", "glmnet", "withr")).
# The input and output TSVs both start with chr, start, end.
# The remaining columns contain raw counts in the input and imputed normalized
# read depths in the output.
# --k sets the neighborhood size for automatic clustering.
# --clusters supplies a TSV with cell_id and cluster columns.
# --workers specifies how many clusters can be imputed at the same time.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste("Usage: Rscript imputation.R <input_counts.tsv> <output_dir>",
               "[--k N | --clusters assignments.tsv] [--workers N]")
if (identical(args, "--help") || identical(args, "-h")) {
  cat(usage, "\n")
  cat("Automatic clustering uses k = round(0.1 * the number of input cells), bounded by the number of available neighbors.\n")
  cat("--clusters expects a TSV with cell_id and cluster columns. Default workers: 2.\n")
  quit(save = "no", status = 0)
}
if (length(args) < 2L || length(args) %% 2L != 0L) {
  stop(usage, call. = FALSE)
}
option_args <- args[-c(1, 2)]
value_positions <- 2L * seq_len(length(option_args) %/% 2L)
option_names <- option_args[value_positions - 1L]
if (anyDuplicated(option_names) || any(!option_names %in% c("--k", "--clusters", "--workers"))) {
  stop(usage, call. = FALSE)
}
cli <- as.list(stats::setNames(option_args[value_positions], option_names))
if (all(c("--k", "--clusters") %in% option_names)) {
  stop("Use --k for automatic clustering or --clusters for supplied assignments.", call. = FALSE)
}
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
repo_dir <- file.path(dirname(script_file), "..")
core <- new.env(parent = globalenv())
sys.source(file.path(repo_dir, "R", "helpers.R"), envir = core)
sys.source(file.path(repo_dir, "R", "impute.R"), envir = core)

core$impute(counts_file = args[1L], output_dir = args[2L], k = cli[["--k"]],
            clusters = cli[["--clusters"]],
            workers = if (is.null(cli[["--workers"]])) 2L else cli[["--workers"]])
