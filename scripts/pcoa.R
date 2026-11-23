#!/usr/bin/env Rscript
# Calculation only: GENPOFAD distances and a matched PCoA eigensystem.
# Population labels and sNMF assignments belong to PCOA_REPORT.
suppressPackageStartupMessages({library(data.table); library(vcfR); library(ape); library(pofadinr)})

main <- function(a) {
  if (length(a) != 1L) stop("Usage: pcoa.R input.vcf.gz")
  v <- vcfR::read.vcfR(a[1], verbose = FALSE)
  ids <- colnames(v@gt)[-1L]
  check_ids <- function(x, label) {
    if (!is.character(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x))
      stop(label, " must contain unique, nonempty sample IDs")
  }
  check_ids(ids, "VCF header")
  if (length(ids) < 2L) stop("PCoA requires at least two samples")
  if (!nrow(v@fix)) stop("PCoA input VCF contains no variants")
  v@fix[, "REF"] <- toupper(v@fix[, "REF"])
  v@fix[, "ALT"] <- toupper(v@fix[, "ALT"])
  if (any(!v@fix[, "REF"] %in% c("A", "C", "G", "T") |
          !v@fix[, "ALT"] %in% c("A", "C", "G", "T")))
    stop("GENPOFAD PCoA requires biallelic A/C/G/T SNPs")
  gt <- vcfR::extract.gt(v, element = "GT", convertNA = FALSE)
  if (!is.matrix(gt) || !identical(dim(gt), c(nrow(v@fix), length(ids))))
    stop("VCF GT extraction changed the SNP/sample dimensions")
  if (any(!grepl("^[01.](?:[/|][01.])*$", gt[!is.na(gt)], perl = TRUE)))
    stop("Biallelic PCoA genotype alleles must be 0, 1 or missing")
  missing_gt <- is.na(gt) | matrix(grepl(".", gt, fixed = TRUE), nrow = nrow(gt), ncol = ncol(gt))
  empty_samples <- which(colSums(!missing_gt) == 0)
  if (length(empty_samples))
    stop("No complete genotype data for PCoA samples: ", paste(ids[empty_samples], collapse = ", "))
  dna <- vcfR::vcfR2DNAbin(v, consensus = TRUE, extract.haps = FALSE, verbose = FALSE)
  check_ids(rownames(dna), "DNA alignment")
  if (!setequal(rownames(dna), ids) || nrow(dna) != length(ids))
    stop("DNA conversion changed the VCF sample set")
  dna <- dna[match(ids, rownames(dna)), , drop = FALSE]
  if (ncol(dna) != nrow(gt)) stop("DNA conversion changed the SNP column count")
  # vcfR represents missing genotypes as N, but GENPOFAD interprets N as a
  # four-nucleotide polymorphism. Its documented missing symbols are ? and -.
  # Mask both fully and partially missing GTs before pairwise deletion.
  dna[t(missing_gt)] <- ape::as.DNAbin("?")
  distances <- pofadinr::dist.snp(dna, model = "GENPOFAD", pairwise.deletion = TRUE, as.matrix = TRUE)
  if (!identical(dim(distances), rep(length(ids), 2L)) ||
      !setequal(rownames(distances), ids) || !setequal(colnames(distances), ids))
    stop("GENPOFAD distance dimensions/sample labels disagree with the VCF")
  check_ids(rownames(distances), "Distance rows")
  check_ids(colnames(distances), "Distance columns")
  distances <- distances[ids, ids, drop = FALSE]
  bad <- which(!is.finite(distances), arr.ind = TRUE)
  if (nrow(bad))
    stop("GENPOFAD distance is undefined for samples ", ids[bad[1L, 1L]], " and ",
         ids[bad[1L, 2L]], "; check missing genotypes and shared callable SNPs")
  if (any(distances < 0) || max(abs(distances - t(distances))) > 1e-10 ||
      any(abs(diag(distances)) > 1e-10))
    stop("GENPOFAD returned an invalid distance matrix")

  if (all(distances == 0)) {
    # This is a real absence of between-sample distance, not a fitted axis.
    coordinates <- data.table(sample = ids, PCoA1 = 0)
    eigenvalues <- data.table(axis = 1L, eigenvalue = 0, corrected_eigenvalue = 0,
                             fraction = NA_real_, correction_applied = "none",
                             positive_axes = 0L, ordination_status = "no_variation")
  } else {
    fit <- ape::pcoa(as.dist(distances), correction = "lingoes", rn = ids)
    corrected <- !is.null(fit$vectors.cor)
    scores <- if (corrected) fit$vectors.cor else fit$vectors
    selected_values <- if (corrected) fit$values$Corr_eig else fit$values$Eigenvalues
    if (!is.matrix(scores) || !ncol(scores) || any(!is.finite(scores)) ||
        any(!is.finite(selected_values)) || !setequal(rownames(scores), ids))
      stop("PCoA did not return a finite, labelled coordinate/eigenvalue system")
    scores <- scores[ids, , drop = FALSE]
    # Eigenvector signs are arbitrary. Anchor each axis to the sample with
    # largest absolute score (sample ID breaks ties) for reproducible orientation.
    for (j in seq_len(ncol(scores))) {
      anchor <- order(-abs(scores[, j]), ids, method = "radix")[1L]
      if (scores[anchor, j] < 0) scores[, j] <- -scores[, j]
    }
    coordinates <- as.data.table(scores)
    setnames(coordinates, paste0("PCoA", seq_len(ncol(scores))))
    coordinates[, sample := ids]
    setcolorder(coordinates, c("sample", paste0("PCoA", seq_len(ncol(scores)))))
    # Lingoes-corrected eigenvalues MUST accompany vectors.cor. A Euclidean
    # input needs no correction and has no Corr_eig column in ape.
    positive_total <- sum(selected_values[selected_values > 0])
    if (!is.finite(positive_total) || positive_total <= 0)
      stop("PCoA eigenvalues contain no positive variance")
    eigenvalues <- data.table(axis = seq_along(selected_values),
                             eigenvalue = as.numeric(fit$values$Eigenvalues),
                             corrected_eigenvalue = as.numeric(selected_values),
                             fraction = pmax(selected_values, 0) / positive_total,
                             correction_applied = if (corrected) "lingoes" else "none",
                             positive_axes = ncol(scores),
                             ordination_status = if (ncol(scores) == 1L) "one_positive_axis" else "ok")
  }
  fwrite(coordinates, "PCoA_scores.csv")
  fwrite(eigenvalues, "PCoA_eigenvalues_calculated.csv")
  writeLines(ids, "PCoA_sample_order.tsv")
  message("Calculated GENPOFAD PCoA for ", length(ids), " samples; ",
          eigenvalues$positive_axes[1L], " positive axes, correction: ", eigenvalues$correction_applied[1L])
}

main(commandArgs(TRUE))
