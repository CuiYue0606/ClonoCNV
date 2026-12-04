##### Read counts in fixed-width genomic bins #####
# Usage:
# Rscript calculatecounts.R 200000 hg19 /path/to/alignment.fa SRR_list.txt pathway.txt results
#
# Each input list has one entry per line, in the same order.
# BAM paths can be absolute or relative to the working directory.
# The output directory receives one TSV with chr, start, end and the cell counts.
# Install the R packages with:
# BiocManager::install(c("GenomicRanges", "IRanges", "rtracklayer", "Rsamtools", "Biostrings"))
#
# Pass the uncompressed FASTA used to align the BAM files as the third argument.
# Put the annotation files in reference/ at the repository root, or in the
# directory specified by CLONOCNV_REFERENCE_DIR.
# hg19: hg19_mappability.bw, hg19_blacklist.bed.gz
# hg38: hg38_mappability.bw, hg38_blacklist.bed.gz
# The hg38 BigWig is the UCSC Umap 100-mer multi-read mappability track.
# Only chr1-chr22, chrX and chrY present in the FASTA are used.

args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript calculatecounts.R <bin_size_bp> <hg19|hg38> <ref_fasta> <cell_name_list> <bam_path_list> <output_dir>"
if (identical(args, "--help") || identical(args, "-h")) {
  cat(usage, "\n")
  quit(save = "no", status = 0)
}
if (length(args) != 6L) {
  stop(usage, call. = FALSE)
}
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
repo_dir <- file.path(dirname(script_file), "..")
core <- new.env(parent = globalenv())
sys.source(file.path(repo_dir, "R", "helpers.R"), envir = core)
sys.source(file.path(repo_dir, "R", "count.R"), envir = core)

reference_dir <- Sys.getenv("CLONOCNV_REFERENCE_DIR")
if (!nzchar(reference_dir)) {
  reference_dir <- file.path(repo_dir, "reference")
}
core$count(bin_size = args[1L], genome = args[2L], fasta_file = args[3L],
           cell_list = args[4L], bam_list = args[5L], output_dir = args[6L],
           reference_dir = reference_dir)
