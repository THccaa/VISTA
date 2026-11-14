#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(LEA))
a <- commandArgs(TRUE)
# PED and LEA retain the same individual order; extract it before conversion.
con <- file(a[1],"rt")
ids <- character()
repeat {
  line <- readLines(con,n=1L)
  if (!length(line)) break
  first <- regmatches(line,regexpr("^[^[:space:]]+[[:space:]]+[^[:space:]]+",line))
  ids <- c(ids,tail(strsplit(trimws(first),"[[:space:]]+")[[1]],1L))
}
close(con)
if (anyDuplicated(ids)) stop("Duplicate sample IDs in PED")
writeLines(ids, a[3])
LEA::ped2geno(a[1], a[2], force=TRUE)
