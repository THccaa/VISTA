#!/usr/bin/env Rscript
# PCOA_REPORT: annotate and plot a completed, matched PCoA eigensystem.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})

main <- function(a) {
  if (length(a) != 7L)
    stop("Usage: pcoa_report.R scores eigenvalues sample_order metadata assignments-or-NONE report_helpers ordination_helpers")
  source(a[6], local = TRUE)
  source(a[7], local = TRUE)
  ids <- readLines(a[3], warn = FALSE)
  vista_validate_sample_ids(ids, "PCoA sample order")
  x <- fread(a[1], colClasses = c(sample = "character"))
  eigenvalues <- fread(a[2])
  if (!all(c("sample", "PCoA1") %in% names(x))) stop("PCoA scores require sample and PCoA1")
  required <- c("axis", "eigenvalue", "corrected_eigenvalue", "fraction", "correction_applied", "positive_axes", "ordination_status")
  if (!all(required %in% names(eigenvalues)) || !nrow(eigenvalues))
    stop("PCoA eigenvalue table is incomplete")
  if (any(!is.finite(eigenvalues$corrected_eigenvalue)) ||
      anyNA(eigenvalues$positive_axes) || uniqueN(eigenvalues$positive_axes) != 1L ||
      anyNA(eigenvalues$correction_applied) || uniqueN(eigenvalues$correction_applied) != 1L)
    stop("PCoA eigenvalues/correction metadata are inconsistent")
  if (!eigenvalues$correction_applied[1L] %in% c("none", "lingoes"))
    stop("PCoA correction_applied must be none or lingoes")
  positive_axes <- eigenvalues$positive_axes[1L]
  if (positive_axes < 0 || positive_axes != as.integer(positive_axes))
    stop("PCoA positive_axes must be a nonnegative integer")
  coordinate_columns <- grep("^PCoA[0-9]+$", names(x), value = TRUE)
  if (any(!vapply(x[, ..coordinate_columns], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(x[, ..coordinate_columns]))))
    stop("PCoA scores contain nonfinite coordinates")
  if (positive_axes >= 2L && !"PCoA2" %in% names(x))
    stop("PCoA reports multiple positive axes but the second coordinate is absent")
  x[, `:=`(display_PCoA1 = if (positive_axes >= 1L) PCoA1 else 0,
            display_PCoA2 = if (positive_axes >= 2L) PCoA2 else 0,
            display_axis1_status = if (positive_axes >= 1L) "PCoA1" else "no_between_sample_distance",
            display_axis2_status = if (positive_axes >= 2L) "PCoA2" else "no_second_positive_axis")]
  axis_label <- function(j) {
    if (positive_axes < j)
      return(if (j == 1L) "No between-sample distance (displayed at zero)" else "No second positive PCoA axis (displayed at zero)")
    fraction <- eigenvalues[axis == j, fraction]
    if (length(fraction) != 1L || !is.finite(fraction) || fraction < 0 || fraction > 1)
      stop("Invalid PCoA variance fraction for axis ", j)
    sprintf("PCoA%d (%.1f%% of %svariance)", j, 100 * fraction,
            if (eigenvalues$correction_applied[1L] == "lingoes") "Lingoes-corrected " else "")
  }
  note <- if (eigenvalues$correction_applied[1L] == "lingoes")
    "Lingoes-corrected coordinates and eigenvalues." else "GENPOFAD distances are Euclidean; no correction was needed."
  if (positive_axes < 2L)
    note <- paste0(note, "\nUnavailable display axes are zero; the native calculated axes are retained in the CSV.")
  vista_ordination_report(x, eigenvalues, ids, a[4], a[5], "PCoA",
                          c("display_PCoA1", "display_PCoA2"), c(axis_label(1L), axis_label(2L)), note)
}

main(commandArgs(TRUE))
