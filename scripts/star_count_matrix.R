#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

# STAR GeneCounts: column 2 unstranded, 3 forward, 4 reverse.
# The first four rows are special assignment categories, not genes.
args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[1] else "."
files <- sort(list.files(dir, pattern = "\\.ReadsPerGene\\.out\\.tab$", full.names = TRUE))
if (!length(files)) stop("No STAR ReadsPerGene.out.tab files found")
samples <- sub("\\.ReadsPerGene\\.out\\.tab$", "", basename(files))
if (anyDuplicated(samples)) stop("Duplicate sample names in STAR count files")

x <- lapply(files, function(f) {
  z <- fread(f, header = FALSE, sep = "\t", col.names = c("gene_id", "unstranded", "forward", "reverse"))
  if (ncol(z) != 4L || nrow(z) <= 4L) stop("Invalid/empty STAR GeneCounts file: ", f)
  if (anyDuplicated(z$gene_id)) stop("Duplicate gene IDs in ", f)
  z
})

# Every sample must be counted against the same annotation.
genes <- x[[1L]]$gene_id[-(1:4)]
meta <- x[[1L]]$gene_id[1:4]
for (i in seq_along(x)) {
  if (!identical(x[[i]]$gene_id[-(1:4)], genes))
    stop("Inconsistent gene IDs/order in STAR counts for sample ", samples[i])
  if (!identical(x[[i]]$gene_id[1:4], meta))
    stop("Inconsistent STAR assignment summary categories for sample ", samples[i])
}

for (key in c("unstranded", "forward", "reverse")) {
  mat <- data.table(gene_id = genes)
  for (i in seq_along(samples))
    set(mat, j = samples[i], value = x[[i]][[key]][-(1:4)])
  fwrite(mat, paste0("gene_counts_", key, ".tsv"), sep = "\t")
}

assignment <- data.table(sample = rep(samples, each = 4L),
                         category = rep(meta, times = length(samples)))
for (key in c("unstranded", "forward", "reverse"))
  assignment[, (key) := unlist(lapply(x, function(z) z[[key]][1:4]), use.names = FALSE)]
fwrite(assignment, "gene_counts_assignment.tsv", sep = "\t")
