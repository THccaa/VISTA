#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
if (!(length(a) %in% c(3L, 4L)))
  stop("Usage: metadata_population.R metadata.csv output.tsv require_groups [sample_order.tsv]")
header <- names(fread(a[1], nrows = 0L))
if (anyDuplicated(header)) stop("metadata.csv column names must be unique")
x <- fread(a[1], na.strings = c("", "NA"),
           colClasses = list(character = intersect(c("sample", "population"), header)))
if (!"sample" %in% names(x)) stop("metadata.csv must contain sample")
if (!nrow(x) || anyNA(x$sample) || any(!nzchar(x$sample)) ||
    any(trimws(x$sample) != x$sample) || anyDuplicated(x$sample))
  stop("metadata.csv must contain unique, nonempty sample IDs without surrounding whitespace")
if (length(a) == 4L) {
  ids <- readLines(a[4], warn = FALSE)
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) ||
      any(trimws(ids) != ids) || anyDuplicated(ids))
    stop("VCF sample order must contain unique, nonempty sample IDs without surrounding whitespace")
  missing <- setdiff(ids, x$sample); extra <- setdiff(x$sample, ids)
  if (length(missing) || length(extra))
    stop("VCF/metadata sample mismatch; missing from metadata: ", paste(missing, collapse = ", "),
         "; absent from VCF: ", paste(extra, collapse = ", "))
  index <- match(ids, x$sample)
  # Use ordinary column indexing so annotation columns named ids/index/x do
  # not mask the VCF-order variables inside a data.table expression.
  x <- as.data.table(lapply(x, function(column) column[index]))
}
if (!"population" %in% names(x)) x[, population := NA_character_]
x[, population := trimws(as.character(population))]
x[is.na(population) | population == "", population := "default"]
x[is.na(population), population := "default"]
if (any(!grepl("^[A-Za-z0-9_.-]+$", x$population))) stop("Population names must contain only letters, numbers, dots, underscores, hyphens")
if (length(a) >= 3L && tolower(a[3]) == "true" && (uniqueN(x$population) < 2L || "default" %in% x$population))
  stop("FST/dXY/FIS require >=2 explicit populations in metadata.csv")
fwrite(x[, .(sample_name = sample, population)], a[2], sep = "\t")
