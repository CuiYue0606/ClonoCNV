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
# hg19: ENCFF000EHH.bigWig, ENCFF001TDO.bed.gz
# hg38: hg38.bigWig, ENCFF356LFX.bed.gz
# hg38.bigWig is the hg38 mappability track used for the analysis.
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

bin_size <- suppressWarnings(as.numeric(args[1]))
if (!is.finite(bin_size) || bin_size < 1 || bin_size != floor(bin_size) ||
    bin_size > .Machine$integer.max) {
  stop("Bin size must be a positive integer in bp.", call. = FALSE)
}
bin_size <- as.integer(bin_size)
hgref <- args[2]
if (!hgref %in% c("hg19", "hg38")) {
  stop("Reference genome should be hg19 or hg38.", call. = FALSE)
}

fasta_file <- path.expand(args[3])
if (!nzchar(fasta_file) || file.access(fasta_file, mode = 4L) != 0L || dir.exists(fasta_file)) {
  stop("The reference FASTA must be a readable file: ", sQuote(fasta_file), call. = FALSE)
}
input_sampname <- path.expand(args[4])
input_bamdir <- path.expand(args[5])
output_dir <- path.expand(args[6])
if (!nzchar(trimws(output_dir))) {
  stop("The output directory must be specified.", call. = FALSE)
}
if (any(file.access(c(input_sampname, input_bamdir), mode = 4L) != 0L)) {
  stop("The cell name list and BAM path list must both be readable.", call. = FALSE)
}
sampname <- readLines(input_sampname, warn = FALSE)
bamdir <- path.expand(readLines(input_bamdir, warn = FALSE))
if (length(sampname) == 0L || length(sampname) != length(bamdir)) {
  stop("The two input lists must have the same nonzero number of entries.", call. = FALSE)
}
if (any(!nzchar(trimws(sampname))) || anyDuplicated(sampname)) {
  stop("Cell names must be nonempty and unique.", call. = FALSE)
}
if (any(grepl("[\t\r]", sampname)) || any(sampname %in% c("chr", "start", "end"))) {
  stop("Cell names must not contain tabs or match the coordinate column names (chr, start, end).",
       call. = FALSE)
}
missing_bam <- bamdir[!nzchar(trimws(bamdir)) | file.access(bamdir, mode = 4L) != 0L | dir.exists(bamdir)]
if (length(missing_bam) > 0L) {
  stop("BAM path is empty or not a readable file: ", sQuote(missing_bam[1]), call. = FALSE)
}

script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
reference_dir <- Sys.getenv("CLONOCNV_REFERENCE_DIR")
if (!nzchar(reference_dir)) {
  script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
  reference_dir <- file.path(dirname(script_dir), "reference")
}
reference_dir <- path.expand(reference_dir)

if (hgref == "hg19") {
  mappability_file <- file.path(reference_dir, "ENCFF000EHH.bigWig")
  blacklist_file <- file.path(reference_dir, "ENCFF001TDO.bed.gz")
} else {
  mappability_file <- file.path(reference_dir, "hg38.bigWig")
  blacklist_file <- file.path(reference_dir, "ENCFF356LFX.bed.gz")
}
annotation_files <- c(mappability_file, blacklist_file)
missing_ref <- annotation_files[file.access(annotation_files, mode = 4L) != 0L | dir.exists(annotation_files)]
if (length(missing_ref) > 0L) {
  stop("Reference annotation files are missing or unreadable:\n", paste(missing_ref, collapse = "\n"),
       "\nSet CLONOCNV_REFERENCE_DIR to the directory containing these files.", call. = FALSE)
}
if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Could not create the output directory: ", sQuote(output_dir), call. = FALSE)
}
if (file.access(output_dir, mode = 2L) != 0L) {
  stop("The output directory must be writable: ", sQuote(output_dir), call. = FALSE)
}

library(GenomicRanges)   # 处理基因组区间
library(IRanges)         # 处理区间范围
library(rtracklayer)     # 读取 mappability 和 blacklist 文件
library(Rsamtools)       # 读取 BAM 和 FASTA
library(Biostrings)      # 计算 GC 含量

cal_gc_mapp <- function(ref, refseq, mappability_file){
  gc <- rep(0, length(ref))
  mapp <- rep(1, length(ref))
  mapp_bw <- rtracklayer::import(mappability_file)
  mapp_gr <- GRanges(seqnames = seqnames(mapp_bw),
                     ranges = ranges(mapp_bw),
                     score = score(mapp_bw))

  chrom_names <- as.character(seqnames(ref))
  for (chrom in unique(chrom_names)) {
    # calculate GC
    message("Getting GC for ", chrom)
    chrom.bin.index <- which(chrom_names == chrom)
    ir <- IRanges(start = start(ref[chrom.bin.index]), end = end(ref[chrom.bin.index]))
    chrom.bin <- Views(refseq[[chrom]], ir)
    af <- alphabetFrequency(chrom.bin, baseOnly = TRUE, as.prob = TRUE)
    gc[chrom.bin.index] <- (af[, 'C'] + af[, 'G']) * 100

    # calculate mappability using the original interval-width weights
    message("Getting mappability for ", chrom)
    overlap <- findOverlaps(ref[chrom.bin.index], mapp_gr)
    overlap.bin <- split(subjectHits(overlap), queryHits(overlap))
    for (i in names(overlap.bin)) {
      overlap.bin.index <- overlap.bin[[i]]
      interval_width <- width(mapp_gr[overlap.bin.index])
      mapp[chrom.bin.index[as.integer(i)]] <-
        sum(interval_width * mcols(mapp_gr[overlap.bin.index])$score) / sum(interval_width)
    }
  }
  ref$gc <- gc
  ref$mappability <- mapp
  return(ref)
}

calculate_bin_quality <- function(ref, blacklist_file){
  blacklist <- rtracklayer::import(blacklist_file)
  if (!is.null(blacklist$name)) {
    blacklist <- blacklist[blacklist$name != "High_Mappability_island"]
  }
  ref$quality.score <- 1
  overlap <- findOverlaps(ref, blacklist)
  if (length(overlap) != 0L) {
    overlap.bin <- pintersect(ref[queryHits(overlap)], blacklist[subjectHits(overlap)])
    overlap.bin.width <- width(overlap.bin)
    overlap.bin.basenum <- tapply(overlap.bin.width, queryHits(overlap), sum)
    overlap.bin.index <- as.numeric(names(overlap.bin.basenum))
    total.basenum <- width(ref[overlap.bin.index])
    badbase.percent <- overlap.bin.basenum / total.basenum
    ref[overlap.bin.index]$quality.score <- (1 - badbase.percent)
  }
  return(ref)
}

mask_bin <- function(ref, blacklist_file, mingc = 20, maxgc = 80,
                     minmappability = 0.9, minquality.score = 0.9){
  ref <- calculate_bin_quality(ref, blacklist_file)
  ref <- ref[which((ref$gc > mingc) & (ref$gc < maxgc) &
                   (ref$mappability > minmappability) & (ref$quality.score > minquality.score))]
  return(ref)
}

##### coverage #####
cal_coverage <- function(ref, bamdir, sampname, type, mapqthres = 0){
  # check PE or SE
  what <- c("rname", "pos", "mapq", "qwidth")
  if (type == "SE") {
    flag <- scanBamFlag(isPaired = FALSE, isDuplicate = FALSE,
                        isNotPassingQualityControls = FALSE,
                        isUnmappedQuery = FALSE)
  } else if (type == "PE") {
    flag <- scanBamFlag(isPaired = TRUE, isDuplicate = FALSE,
                        isNotPassingQualityControls = FALSE,
                        isUnmappedQuery = FALSE, isFirstMateRead = TRUE)
  }
  param <- ScanBamParam(what = what, flag = flag)
  coverage <- data.frame(matrix(NA, nrow = length(ref), ncol = length(sampname)))
  colnames(coverage) <- sampname
  for (i in seq_len(length(sampname))) {
    # read BAM
    message("Calculating read counts for ", sampname[i])
    bam <- scanBam(bamdir[i], param = param)[[1]]
    if (is.null(bam$rname)) {
      cat(sampname[i], "BAM is blank\n")
      coverage[, i] <- 0
    } else {
      bam.bin <- GRanges(seqnames = bam$rname, ranges = IRanges(
        start = bam$pos, width = bam$qwidth))
      names(bam.bin) <- seq_len(length(bam.bin))
      # filter reads by mapping quality
      bam.bin <- bam.bin[bam$mapq >= mapqthres]
      coverage[, i] <- countOverlaps(ref, bam.bin)
    }
  }
  return(coverage)
}

# construct bins
ref <- readDNAStringSet(fasta_file)
names(ref) <- sub("[[:space:]].*$", "", names(ref))
ref.seqinfo <- seqinfo(ref)
chromosomes <- intersect(seqlevels(ref.seqinfo), paste0("chr", c(1:22, "X", "Y")))
if (length(chromosomes) == 0L) {
  stop("No UCSC-style chromosomes were found in the reference FASTA.", call. = FALSE)
}
ref.seqinfo <- ref.seqinfo[chromosomes]
genome(ref.seqinfo) <- hgref
ref.bin <- tileGenome(ref.seqinfo,
                     tilewidth = bin_size,
                     cut.last.tile.in.chrom = TRUE)
names(ref.bin) <- seq_len(length(ref.bin))

message("Calculating GC content and mappability for each chromosome.")
ref.bin.gcmapp <- cal_gc_mapp(ref.bin, ref, mappability_file)
ref.bin.gcmapp.mask <- mask_bin(ref.bin.gcmapp, blacklist_file,
                              mingc = 20, maxgc = 80,
                              minmappability = 0.9, minquality.score = 0.9)
if (length(ref.bin.gcmapp.mask) == 0L) {
  stop("No reference bins passed the GC, mappability and blacklist filters.", call. = FALSE)
}
rm(ref, ref.bin, ref.bin.gcmapp)

# Check whether each BAM file is paired end or single end
PE_bamdir <- c()
PE_sampname <- c()
SE_bamdir <- c()
SE_sampname <- c()
ref_lengths <- seqlengths(ref.bin.gcmapp.mask)
message("Checking whether each BAM file is paired-end or single-end.")
for (i in seq_along(bamdir)) {
  bam_path <- bamdir[i]
  sample <- sampname[i]

  bam_targets <- scanBamHeader(bam_path)[[1]]$targets
  common_chrom <- intersect(names(bam_targets), names(ref_lengths))
  if (length(common_chrom) == 0L || any(bam_targets[common_chrom] != ref_lengths[common_chrom])) {
    stop("BAM chromosome names or lengths do not match ", hgref, ": ", bam_path, call. = FALSE)
  }
  is_paired <- testPairedEndBam(bam_path)
  if (is.na(is_paired)) {
    stop("Could not determine the read layout of BAM: ", bam_path, call. = FALSE)
  }

  if (is_paired) {
    PE_bamdir <- c(PE_bamdir, bam_path)
    PE_sampname <- c(PE_sampname, sample)
  } else {
    SE_bamdir <- c(SE_bamdir, bam_path)
    SE_sampname <- c(SE_sampname, sample)
  }
}

cat("Paired-end cells:", length(PE_sampname), "\n")
cat("Single-end cells:", length(SE_sampname), "\n")
cat("Calculating coverage\n")
rawcounts_PE <- NULL
rawcounts_SE <- NULL
if (length(PE_sampname) > 0L) {
  rawcounts_PE <- cal_coverage(ref.bin.gcmapp.mask, PE_bamdir, PE_sampname, "PE", mapqthres = 0)
}
if (length(SE_sampname) > 0L) {
  rawcounts_SE <- cal_coverage(ref.bin.gcmapp.mask, SE_bamdir, SE_sampname, "SE", mapqthres = 0)
}
if (!is.null(rawcounts_PE) && nrow(rawcounts_PE) > 0L &&
    !is.null(rawcounts_SE) && nrow(rawcounts_SE) > 0L) {
  rawcounts <- cbind(rawcounts_PE, rawcounts_SE)
} else if (!is.null(rawcounts_PE) && nrow(rawcounts_PE) > 0L) {
  rawcounts <- rawcounts_PE
} else if (!is.null(rawcounts_SE) && nrow(rawcounts_SE) > 0L) {
  rawcounts <- rawcounts_SE
} else {
  stop("No coverage data generated.")
}

ref.info <- data.frame(
    chr   = as.character(seqnames(ref.bin.gcmapp.mask)),
    start = start(ref.bin.gcmapp.mask),
    end   = end(ref.bin.gcmapp.mask)
)
list_name <- tools::file_path_sans_ext(basename(input_sampname))
output_file <- file.path(output_dir,
                         paste0("Readcount-", list_name, "-", hgref, "-", bin_size, "bp.tsv"))
count_table <- cbind(ref.info, rawcounts)
output_temp <- tempfile(pattern = ".Readcount-", tmpdir = output_dir)
tryCatch({
  write.table(count_table, file = output_temp, sep = "\t", quote = FALSE,
              row.names = FALSE, fileEncoding = "UTF-8")
  if (!file.rename(output_temp, output_file)) {
    stop("Could not write the count table to: ", sQuote(output_file), call. = FALSE)
  }
}, finally = unlink(output_temp))
message("Saved read counts to ", output_file)
