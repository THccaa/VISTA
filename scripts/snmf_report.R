#!/usr/bin/env Rscript
# SNMF_REPORT: reporting only. Loads a completed sNMF project with
# LEA::load.snmfProject() (never calls LEA::snmf()), selects the best
# repetition per K by minimum cross-entropy, exports Q matrices and plots.
suppressPackageStartupMessages({library(data.table); library(LEA); library(ggplot2)})
a <- commandArgs(TRUE)
project_file <- a[1]; ids <- readLines(a[2]); ce <- fread(a[3]); metadata <- fread(a[4])
alpha <- as.numeric(readLines(a[5])[1])
if (!all(c("K","run","cross_entropy") %in% names(ce)))
  stop("cross-entropy table must have columns K, run, cross_entropy")
if (!"population" %in% names(metadata)) metadata[, population := "all"]
metadata <- metadata[match(ids, sample)]
if (anyNA(metadata$sample)) stop("sample_order does not match metadata.csv")
proj <- LEA::load.snmfProject(project_file)
ks <- sort(unique(ce$K))
if (!identical(as.integer(ks), sort(unique(as.integer(proj@K)))))
  stop("cross-entropy table and sNMF project disagree on the K values")
pdf("sNMF_ancestry.pdf",width=12,height=6,onefile=TRUE)
for (k in ks) {
  # Best repetition independently for each K: minimum cross-entropy.
  r <- ce[K == k, run[which.min(cross_entropy)]]
  if (r != which.min(as.numeric(LEA::cross.entropy(proj, K = k))))
    stop("cross-entropy table and sNMF project disagree on the best run for K = ", k)
  q <- as.data.table(LEA::Q(proj,K=k,run=r))
  setnames(q,paste0("ancestry_",seq_len(ncol(q))))
  q[, sample := ids]; q[, population := metadata$population]
  fwrite(q,sprintf("sNMF_K%02d_Q.csv",k))
  qm <- q[,lapply(.SD,mean),by=population,.SDcols=patterns("^ancestry_")]
  fwrite(qm,sprintf("sNMF_K%02d_population_Q.csv",k))
  qs <- copy(q)[order(population,sample)]
  qs[, x := seq_len(.N)]
  z <- melt(qs,id.vars=c("sample","population","x"),measure.vars=patterns("^ancestry_"),
            variable.name="cluster",value.name="Q")
  print(ggplot(z,aes(x,Q,fill=cluster)) + geom_col(width=1) + ylim(0,1) +
        theme_bw() + theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
                            legend.position="top") +
        labs(title=sprintf("sNMF K=%d (run %d, alpha=%g)",k,r,alpha),x="Individuals ordered by population",y="Ancestry"))
}
print(ggplot(ce, aes(K, cross_entropy)) +
  geom_point(alpha = 0.3) +
  stat_summary(aes(group = 1), fun = min, geom = "line",
               color = "#315B7D") +
  theme_bw() +
  labs(title = "sNMF cross-entropy",
       x = "K", y = "Cross-entropy"))
dev.off()
