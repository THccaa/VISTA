#!/usr/bin/env Rscript
# The default PopLDdecay OutType 1/2 schema and four-decimal output precision
# are defined in src/FileDeal.h::OUTStatFile in the upstream project:
# https://github.com/BGI-shenzhen/PopLDdecay/blob/master/src/FileDeal.h
# Dist is in bp; Sum_r^2 / NumberPairs is the supported pair-weighted mean.
suppressPackageStartupMessages({library(data.table)})
setDTthreads(1L)
a <- commandArgs(TRUE)
if (length(a) != 1L) stop("Usage: ld_decay_report.R LDdecay.stat.gz")
if (!file.exists(a[1])) stop("Missing PopLDdecay statistics: ", a[1])
read_stat <- function(path) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  if (!length(lines)) stop("Empty PopLDdecay statistics file")
  expected <- c("#Dist", "Mean_r^2", "Mean_D'", "Sum_r^2", "Sum_D'", "NumberPairs")
  header <- strsplit(trimws(lines[1L]), "[[:space:]]+")[[1L]]
  if (!identical(header, expected))
    stop("Unsupported PopLDdecay schema; expected default OutType 1/2 columns: ",
         paste(expected, collapse = ", "))
  body <- lines[-1L]
  body <- body[nzchar(trimws(body)) & !grepl("^[[:space:]]*#", body)]
  columns <- c("distance_bp", "mean_r2_reported", "mean_dprime_reported", "sum_r2", "sum_dprime", "number_pairs")
  if (!length(body)) return(as.data.table(setNames(rep(list(numeric()), 6L), columns)))
  x <- fread(text = paste(body, collapse = "\n"), header = FALSE,
             na.strings = c("NA", "NaN", "nan"), integer64 = "double")
  if (ncol(x) != 6L) stop("PopLDdecay records must have exactly six columns")
  setnames(x, columns)
  for (column in columns) {
    if (is.logical(x[[column]]) && all(is.na(x[[column]])))
      x[, (column) := as.numeric(get(column))]
    if (!is.numeric(x[[column]])) stop("PopLDdecay column is not numeric: ", column)
    x[, (column) := as.numeric(get(column))]
  }
  x
}
x <- read_stat(a[1])
if (any(!is.finite(x$distance_bp) | x$distance_bp < 1 | x$distance_bp != floor(x$distance_bp)) ||
    anyDuplicated(x$distance_bp)) stop("LD distances must be unique positive integer bp values")
if (any(!is.finite(x$number_pairs) | x$number_pairs < 0 |
        x$number_pairs != floor(x$number_pairs) | x$number_pairs > 2^53))
  stop("LD pair counts must be nonnegative exact integers")
if (any(!is.finite(x$sum_r2) | x$sum_r2 < 0 | x$sum_r2 > x$number_pairs + 5e-5))
  stop("Invalid PopLDdecay Sum_r^2 numerator")
if (any(x$number_pairs == 0 & (x$sum_r2 != 0 |
        (!is.na(x$mean_r2_reported) & x$mean_r2_reported != 0))))
  stop("Nonzero LD estimate with zero SNP pairs")
x[, mean_r2 := ifelse(number_pairs > 0, sum_r2 / number_pairs, NA_real_)]
# Both mean and sum are written rounded to four decimals by PopLDdecay.
if (any(x$number_pairs > 0 & (!is.finite(x$mean_r2_reported) |
        x$mean_r2_reported < 0 | x$mean_r2_reported > 1 |
        abs(x$mean_r2_reported - x$mean_r2) > 5e-5 + 5e-5 / pmax(x$number_pairs, 1) + 1e-12)))
  stop("PopLDdecay Mean_r^2 disagrees with Sum_r^2 / NumberPairs beyond output rounding")
x[, distance_kb := distance_bp / 1000]
setorder(x, distance_bp)
setcolorder(x, c("distance_bp", "distance_kb", "mean_r2", "mean_r2_reported",
                 "sum_r2", "number_pairs", "mean_dprime_reported", "sum_dprime"))
fwrite(x, "LDdecay_summary.csv", na = "NA")
if (!any(is.finite(x$mean_r2)))
  warning("No valid SNP pairs after LD filtering")
message("Wrote LDdecay_summary.csv with ", nrow(x), " observed distance bins; no imputed bins or fitted model")
