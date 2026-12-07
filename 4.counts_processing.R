#!/usr/bin/env Rscript
# ==============================================================================
# Combine per-sample featureCounts tables into one count table
# Author: Guilherme Wenceslau
# Year: 2026
#
# Usage:
#   Rscript 4.counts_processing.R INPUT_DIR OUTPUT_FILE [--phage]
#
#   INPUT_DIR    folder with one featureCounts table per sample (*.tsv),
#                as written by 3.gene_counting.sh
#   OUTPUT_FILE  combined table to write
#   --phage      phage table for the temporal analysis: keeps the gene Length
#                column and drops the uninfected (0 min) samples
#
# Examples:
#   # Host counts for DESeq2 (all samples, including 0 min)
#   Rscript 4.counts_processing.R 4.gene_counts/host PA14_ZC01_counts.tsv
#   # Phage counts for the temporal analysis (Length, infected samples only)
#   Rscript 4.counts_processing.R 4.gene_counts/phage ZC01_counts.tsv --phage
#
# Sample names are taken from the file names, without the file suffixes:
# ZC01_T15_rep2.tsv -> ZC01_T15_rep2. Older Illumina-style names also work
# (ZC01_2_15m_S9_L001.sorted.tsv -> ZC01_2_15m).
# Columns are ordered by replicate, then by time.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript 4.counts_processing.R INPUT_DIR OUTPUT_FILE [--phage]"

phage <- "--phage" %in% args
args <- setdiff(args, "--phage")
if (length(args) != 2) stop(usage, call. = FALSE)
input_dir <- args[1]
output_file <- args[2]

# ------------------------------------------------------------------------------
# 1. Locate the per-sample featureCounts tables
# ------------------------------------------------------------------------------
files <- list.files(input_dir, pattern = "\\.tsv$", full.names = TRUE)
if (length(files) == 0) stop("No .tsv files found in ", input_dir, call. = FALSE)

samples <- sub("(_S[0-9]+)?(_L[0-9]{3})?(\\.sorted)?(\\.bam)?\\.tsv$", "", basename(files))
if (anyDuplicated(samples)) stop("Duplicated sample names: ",
                                 paste(samples[duplicated(samples)], collapse = ", "), call. = FALSE)

# ------------------------------------------------------------------------------
# 2. Read the tables: gene ID, gene length and the sample's count column
# ------------------------------------------------------------------------------
read_featurecounts <- function(file) {
  x <- read.delim(file, comment.char = "#", check.names = FALSE)
  if (!all(c("Geneid", "Length") %in% names(x)) || ncol(x) != 7) {
    stop(file, " is not a single-sample featureCounts table", call. = FALSE)
  }
  x
}
tables <- lapply(files, read_featurecounts)

# All tables must come from the same annotation (same genes in the same order)
gene_ids <- tables[[1]]$Geneid
for (i in seq_along(tables)) {
  if (!identical(tables[[i]]$Geneid, gene_ids)) {
    stop("Gene IDs differ between ", basename(files[1]), " and ", basename(files[i]), call. = FALSE)
  }
}

counts <- do.call(cbind, lapply(tables, function(x) x[[7]]))
colnames(counts) <- samples

# ------------------------------------------------------------------------------
# 3. Order samples by replicate and time
#    names like ZC01_T<time>_rep<replicate> (or the older ZC01_<replicate>_<time>m)
# ------------------------------------------------------------------------------
new_style <- grepl("_T[0-9]+_rep[0-9]+$", samples)
old_style <- grepl("_[0-9]+_[0-9]+m$", samples)
if (all(new_style)) {
  time <- as.integer(sub("^.*_T([0-9]+)_rep[0-9]+$", "\\1", samples))
  replicate <- as.integer(sub("^.*_rep([0-9]+)$", "\\1", samples))
  order_idx <- order(replicate, time)
} else if (all(old_style)) {
  replicate <- as.integer(sub("^.*_([0-9]+)_[0-9]+m$", "\\1", samples))
  time <- as.integer(sub("^.*_([0-9]+)m$", "\\1", samples))
  order_idx <- order(replicate, time)
} else {
  if (phage) stop("--phage needs sample names like ZC01_T15_rep2: ",
                  paste(samples[!new_style], collapse = ", "), call. = FALSE)
  time <- rep(NA_integer_, length(samples))
  order_idx <- order(samples)
}
counts <- counts[, order_idx, drop = FALSE]
time <- time[order_idx]

# ------------------------------------------------------------------------------
# 4. Build and write the output table
# ------------------------------------------------------------------------------
if (phage) {
  counts <- counts[, time != 0, drop = FALSE]
  out <- data.frame(Geneid = gene_ids, Length = tables[[1]]$Length, counts, check.names = FALSE)
} else {
  out <- data.frame(Geneid = gene_ids, counts, check.names = FALSE)
}

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, output_file, sep = "\t", quote = FALSE, row.names = FALSE)

message("Genes: ", nrow(out), " | samples: ", ncol(counts),
        if (phage) " (0 min samples removed)" else "")
message("Samples: ", paste(colnames(counts), collapse = ", "))
message("Written: ", output_file)
