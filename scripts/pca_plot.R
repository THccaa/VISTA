#!/usr/bin/env Rscript
# PCA_REPORT: annotate and plot completed PLINK eigenvectors, never fit PCA.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})

main <- function(a) {
  if (length(a) != 7L)
    stop("Usage: pca_plot.R eigenvec eigenval sample_order metadata assignments-or-NONE report_helpers ordination_helpers")
  source(a[6], local = TRUE)
  source(a[7], local = TRUE)
  ids <- readLines(a[3], warn = FALSE)
  vista_validate_sample_ids(ids, "PCA sample order")
  if (length(ids) < 2L) stop("PCA requires at least two samples")
  header <- names(fread(a[1], nrows = 0L, check.names = FALSE))
  x <- fread(a[1], check.names = FALSE,
             colClasses = list(character = intersect(c("IID", "#IID", "FID", "#FID"), header)))
  setnames(x, sub("^#", "", names(x)))
  if (!"IID" %in% names(x)) stop("PLINK eigenvec is missing IID")
  setnames(x, "IID", "sample")
  vista_validate_sample_ids(x$sample, "PLINK eigenvector IID")
  if (!setequal(x$sample, ids)) stop("PLINK eigenvectors changed the VCF sample set")
  v <- scan(a[2], what = double(), quiet = TRUE)
  if (!length(v) || any(!is.finite(v))) stop("PLINK eigenvalues must be finite and nonempty")
  pc_columns <- paste0("PC", seq_along(v))
  if (!all(pc_columns %in% names(x)) ||
      length(grep("^PC[0-9]+$", names(x))) != length(v))
    stop("PLINK eigenvector columns disagree with its eigenvalue count")
  if (any(!vapply(x[, ..pc_columns], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(x[, ..pc_columns]))))
    stop("PLINK principal-component coordinates must be finite numbers")
  tolerance <- max(abs(v)) * 1e-10
  positive_total <- sum(v[v > 0])
  # .eigenval contains only the requested top eigenvalues. Their sum is not
  # generally the full relationship-matrix trace, so it is not total variance.
  eigenvalues <- data.table(axis = pc_columns, eigenvalue = v, fraction = NA_real_,
                            fraction_of_reported_positive_eigenvalues = if (positive_total > 0) pmax(v, 0) / positive_total else NA_real_,
                            variance_fraction_status = "total_variance_not_supplied_by_PLINK_top_eigenvalues")
  usable <- c(v[1L] > tolerance, length(v) >= 2L && v[2L] > tolerance)
  x[, `:=`(display_PC1 = if (usable[1L]) PC1 else 0,
            display_PC2 = if (usable[2L]) PC2 else 0,
            display_axis1_status = if (usable[1L]) "PC1" else "no_positive_first_axis",
            display_axis2_status = if (usable[2L]) "PC2" else "no_second_positive_axis")]
  axis_labels <- c(if (usable[1L]) sprintf("PC1 (eigenvalue %.5g)", v[1L]) else "No positive PCA axis (displayed at zero)",
                   if (usable[2L]) sprintf("PC2 (eigenvalue %.5g)", v[2L]) else "No second positive PCA axis (displayed at zero)")
  note <- "Eigenvalues shown; percentages of total variance are unavailable from the retained top PCs."
  if (!all(usable)) note <- paste0(note, "\nUnavailable display axes are zero; native eigenvectors are retained in the CSV.")
  vista_ordination_report(x, eigenvalues, ids, a[4], a[5], "PCA",
                          c("display_PC1", "display_PC2"), axis_labels, note)
}

main(commandArgs(TRUE))
