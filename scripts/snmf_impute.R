#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(LEA))
a <- commandArgs(TRUE)
geno <- a[1]; ids <- readLines(a[2]); alpha <- as.numeric(readLines(a[3])[1]); K <- as.integer(a[4])
reps <- as.integer(a[5]); cpus <- as.integer(a[6]); seed <- as.integer(a[7]); method <- a[8]
if (!(method %in% c("random","mode"))) stop("--impute_method must be random or mode")

# GENO stores one character per genotype. Scan in bounded chunks rather than
# loading the matrix just to decide whether imputation is needed.
has_missing_genotypes <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  repeat {
    chunk <- readBin(con, what="raw", n=1048576L)
    if (!length(chunk)) return(FALSE)
    if (any(chunk == charToRaw("9"))) return(TRUE)
  }
}

if (!has_missing_genotypes(geno)) {
  # Keep the sample-by-SNP LFMM format and every existing imputed_* filename.
  LEA::geno2lfmm(geno,"imputed_input.lfmm",force=TRUE)
  for (output in c("imputed_input.lfmm_imputed.lfmm", "imputed_genotypes.lfmm")) {
    if (!file.copy("imputed_input.lfmm",output,overwrite=TRUE))
      stop("Cannot write ", output)
  }
  writeLines(ids,"imputed_sample_order.txt")
  writeLines(sprintf("K=%d; run=NA; alpha=%g; method=%s; imputation=skipped (no missing genotypes)",
                     K,alpha,method),"imputed_parameters.txt")
  message("No missing genotypes found; skipped sNMF and imputation.")
  quit(save="no",status=0)
}

if (K < 2 || K >= length(ids)) stop("Require 2 <= --impute_k < number of samples")
res <- LEA::snmf(geno,K=K,project="new",repetitions=reps,CPU=cpus,alpha=alpha,
                 tolerance=1e-6,entropy=TRUE,percentage=.1,iterations=5000,ploidy=2,seed=seed)
run <- which.min(LEA::cross.entropy(res,K=K))
LEA::geno2lfmm(geno,"imputed_input.lfmm",force=TRUE)
LEA::impute(res,"imputed_input.lfmm",method=method,K=K,run=run)
file.copy("imputed_input.lfmm_imputed.lfmm","imputed_genotypes.lfmm")
writeLines(ids,"imputed_sample_order.txt")
writeLines(sprintf("K=%d; run=%d; alpha=%g; method=%s",K,run,alpha,method),"imputed_parameters.txt")
