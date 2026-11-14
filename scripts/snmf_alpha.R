#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(LEA)})
a <- commandArgs(TRUE)
geno <- a[1]; choice <- a[2]; grid <- as.numeric(strsplit(a[3], ",", fixed=TRUE)[[1]])
reps <- as.integer(a[4]); cpus <- as.integer(a[5]); seed <- as.integer(a[6])
if (!length(grid) || any(!is.finite(grid)) || any(grid <= 0)) stop("Invalid alpha grid")
if (choice != "auto") {
  best <- as.numeric(choice)
  if (!is.finite(best) || best <= 0) stop("Invalid --snmf_alpha")
  out <- data.table(alpha=best,K=NA_integer_,mean_cross_entropy=NA_real_)
} else {
  n <- nchar(readLines(geno,n=1)); if (n<3L) stop("sNMF requires >=3 accessions")
  K <- 2:min(5,n-1)
  if (!length(K)) stop("sNMF requires at least 3 accessions")
  out <- rbindlist(lapply(grid, function(alpha) {
    project <- LEA::snmf(geno, K=K, project="new", repetitions=reps, CPU=cpus,
                         alpha=alpha, tolerance=1e-5, entropy=TRUE, percentage=.1,
                         iterations=5000, ploidy=2, seed=seed)
    ans <- data.table(alpha=alpha, K=K, mean_cross_entropy=vapply(K,function(k)
      mean(LEA::cross.entropy(project,K=k),na.rm=TRUE),numeric(1)))
    unlink(sub("\\.geno$", ".snmf", geno),recursive=TRUE)
    ans
  }))
  best <- out[,.(ce=mean(mean_cross_entropy,na.rm=TRUE)),by=alpha][order(ce,alpha)]$alpha[1]
}
fwrite(out,"alpha_optimization.csv")
writeLines(as.character(best),"alpha_selected.txt")
p <- ggplot(out[is.finite(mean_cross_entropy)], aes(alpha,mean_cross_entropy,color=factor(K))) +
  geom_line() + geom_point() + scale_x_log10() + theme_bw() +
  labs(title=paste("Selected alpha:",best),color="K")
ggsave("alpha_optimization.pdf",p,width=8,height=5)
