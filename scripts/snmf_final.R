#!/usr/bin/env Rscript
# SNMF_FINAL: computation only. Runs LEA::snmf, saves a portable project and
# exports the cross-entropy table. No plotting here: a reporting failure must
# not force the expensive sNMF fits to be repeated (see SNMF_REPORT).
suppressPackageStartupMessages({library(data.table); library(LEA)})
a <- commandArgs(TRUE)
geno <- a[1]; ids <- readLines(a[2]); alpha <- as.numeric(readLines(a[3])[1])
kmin <- as.integer(a[4]); kmax <- as.integer(a[5]); reps <- as.integer(a[6]); cpus <- as.integer(a[7]); seed <- as.integer(a[8])
kmax <- min(kmax,length(ids)-1L)
if (kmax < kmin || kmin < 1) stop("Require 1 <= K < number of samples")
# Materialize the genotype file locally: under Nextflow's stageInMode 'symlink'
# the staged input is a symlink, and LEA would then resolve it and write the
# sNMF project next to the original file instead of this working directory.
local_geno <- file.path(getwd(), basename(geno))
# file.exists()+readlink detect a staged symlink: normalizePath() alone would
# resolve both paths through the same symlink and wrongly compare equal.
is_real_local <- file.exists(local_geno) && is.na(Sys.readlink(local_geno)) &&
  normalizePath(geno, mustWork = FALSE) == normalizePath(local_geno, mustWork = FALSE)
if (!is_real_local) {
  tmp_geno <- paste0(local_geno, ".tmp")
  if (!file.copy(geno, tmp_geno, overwrite = TRUE)) stop("Cannot read ", geno)
  if (!file.rename(tmp_geno, local_geno)) stop("Cannot materialize ", local_geno)
}
geno <- local_geno
# Preserve the sample order alongside the project (new file: the staged input
# must not be overwritten under stageInMode 'symlink').
writeLines(ids, "sNMF_sample_order.tsv")
proj <- LEA::snmf(geno,K=kmin:kmax,project="new",repetitions=reps,CPU=cpus,
                  alpha=alpha,tolerance=1e-6,entropy=TRUE,percentage=.1,
                  iterations=5000,ploidy=2,seed=seed)
# LEA::cross.entropy() returns a repetitions x 1 matrix whose column is named
# "K = <k>"; convert it explicitly so the table has plain K/run/cross_entropy
# columns instead of one "cross_entropy.K = <k>" column per K.
ce <- rbindlist(lapply(kmin:kmax, function(k) {
  values <- as.numeric(LEA::cross.entropy(proj, K = k))

  if (length(values) != reps)
    stop("Unexpected number of cross-entropy values for K = ", k)

  data.table(
    K = rep(k, length(values)),
    run = seq_along(values),
    cross_entropy = values
  )
}))
fwrite(ce,"sNMF_cross_entropy.csv")
# Make the saved project location-independent: LEA stores an absolute projDir
# in the .snmfProject file, so the project would only load from its original
# directory. The runs live in <snmfDir> on disk; clearing projDir makes the
# (.snmfProject + .snmf/) pair loadable from any directory, e.g. a different
# Nextflow work directory.
project_file <- sub("\\.geno$", ".snmfProject", geno)
proj@projDir <- ""
proj@runs <- list()
dput(proj, project_file)
# Sanity check: the rewritten project must reload and reproduce the same values.
reloaded <- LEA::load.snmfProject(project_file)
ce_check <- rbindlist(lapply(kmin:kmax, function(k) {
  values <- as.numeric(LEA::cross.entropy(reloaded, K = k))
  data.table(K = rep(k, length(values)), run = seq_along(values), cross_entropy = values)
}))
if (!isTRUE(all.equal(ce, ce_check)))
  stop("Reloaded sNMF project does not reproduce the cross-entropy values")
