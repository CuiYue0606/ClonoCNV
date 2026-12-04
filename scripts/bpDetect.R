##### Breakpoint detection and integer copy-number inference #####
# Rscript bpDetect.R imputed.tsv rawcounts.tsv 200000 results
#
# Both TSVs start with chr, start and end, followed by cell columns.
# --normal-cells supplies a single-column TSV with a cell_id header.
# Without this option, normal cells are selected using mixtools::normalmixEM.
# --smooth-three and --smooth-ends enable the respective merging steps.
# Result TSVs and a parameter text file are written to the output directory.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste("Usage: Rscript bpDetect.R",
  "<imputed.tsv> <rawcounts.tsv> <bin_size_bp> <output_dir>",
  "[--normal-cells normals.tsv] [--smooth-three] [--smooth-ends] [--max-cn N]")
if (identical(args, "--help") || identical(args, "-h")) {
  cat(usage, "\n")
  cat("--normal-cells expects a single-column TSV with a cell_id header.\n")
  cat("Without --normal-cells, normal cells are identified automatically. Both smoothing steps are off by default.\n")
  cat("--max-cn sets the maximum candidate copy number (default: 10).\n")
  cat("Writes four result TSVs and one parameter text file to the output directory.\n")
  quit(save = "no", status = 0)
}
if (length(args) < 4L) {
  stop(usage, call. = FALSE)
}
options_args <- args[-(1:4)]
normal_file <- NULL
normal_pos <- which(options_args == "--normal-cells")
if (length(normal_pos) > 0L) {
  if (length(normal_pos) != 1L || normal_pos == length(options_args)) {
    stop(usage, call. = FALSE)
  }
  normal_file <- path.expand(options_args[normal_pos + 1L])
  options_args <- options_args[-c(normal_pos, normal_pos + 1L)]
}
max_cn <- 10L
max_cn_pos <- which(options_args == "--max-cn")
if (length(max_cn_pos) > 0L) {
  if (length(max_cn_pos) != 1L || max_cn_pos == length(options_args)) {
    stop(usage, call. = FALSE)
  }
  max_cn <- options_args[max_cn_pos + 1L]
  options_args <- options_args[-c(max_cn_pos, max_cn_pos + 1L)]
}
if (anyDuplicated(options_args) || any(!options_args %in% c("--smooth-three", "--smooth-ends"))) {
  stop(usage, call. = FALSE)
}
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
repo_dir <- file.path(dirname(script_file), "..")
core <- new.env(parent = globalenv())
sys.source(file.path(repo_dir, "R", "helpers.R"), envir = core)
sys.source(file.path(repo_dir, "R", "detect.R"), envir = core)

core$detect(counts_file = args[2L], imputed_file = args[1L], bin_size = args[3L],
            output_dir = args[4L], normal_cells = normal_file, max_cn = max_cn,
            smooth_three = "--smooth-three" %in% options_args,
            smooth_ends = "--smooth-ends" %in% options_args)
