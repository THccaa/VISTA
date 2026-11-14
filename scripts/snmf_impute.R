#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(LEA))
a <- commandArgs(TRUE)
geno <- a[1]; ids <- readLines(a[2]); alpha <- as.numeric(readLines(a[3])[1]); K <- as.integer(a[4])
reps <- as.integer(a[5]); cpus <- as.integer(a[6]); seed <- as.integer(a[7]); method <- a[8]
if (!(method %in% c("random","mode"))) stop("--impute_method must be random or mode")
if (K < 2 || K >= length(ids)) stop("Require 2 <= --impute_k < number of samples")
res <- LEA::snmf(geno,K=K,project="new",repetitions=reps,CPU=cpus,alpha=alpha,
                 tolerance=1e-6,entropy=TRUE,percentage=.1,iterations=5000,ploidy=2,seed=seed)
run <- which.min(LEA::cross.entropy(res,K=K))
LEA::geno2lfmm(geno,"imputed_input.lfmm",force=TRUE)
LEA::impute(res,"imputed_input.lfmm",method=method,K=K,run=run)
file.copy("imputed_input.lfmm_imputed.lfmm","imputed_genotypes.lfmm")
writeLines(ids,"imputed_sample_order.txt")
writeLines(sprintf("K=%d; run=%d; alpha=%g; method=%s",K,run,alpha,method),"imputed_parameters.txt")
