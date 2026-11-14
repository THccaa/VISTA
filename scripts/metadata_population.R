#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
x <- fread(a[1], na.strings = c("", "NA"))
if (!"sample" %in% names(x)) stop("metadata.csv must contain sample")
if (anyNA(x$sample) || anyDuplicated(x$sample) || any(!grepl("^[A-Za-z0-9_.-]+$", x$sample))) stop("Missing, invalid, or duplicated sample IDs")
if (!"population" %in% names(x)) x[, population := "default"]
x[is.na(population), population := "default"]
if (any(!grepl("^[A-Za-z0-9_.-]+$", x$population))) stop("Population names must contain only letters, numbers, dots, underscores, hyphens")
if (length(a) >= 3L && tolower(a[3]) == "true" && (uniqueN(x$population) < 2L || "default" %in% x$population))
  stop("FST/dXY/FIS require >=2 explicit populations in metadata.csv")
fwrite(x[, .(sample_name = sample, population)], a[2], sep = "\t")
