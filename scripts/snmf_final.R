#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(LEA); library(ggplot2)})
a <- commandArgs(TRUE)
geno <- a[1]; ids <- readLines(a[2]); metadata <- fread(a[3]); alpha <- as.numeric(readLines(a[4])[1])
kmin <- as.integer(a[5]); kmax <- as.integer(a[6]); reps <- as.integer(a[7]); cpus <- as.integer(a[8]); seed <- as.integer(a[9])
kmax <- min(kmax,length(ids)-1L)
if (kmax < kmin || kmin < 2) stop("Require 2 <= K < number of samples")
if (!"population" %in% names(metadata)) metadata[, population := "all"]
metadata <- metadata[match(ids, sample)]
if (anyNA(metadata$sample)) stop("sample_order does not match metadata.csv")
proj <- LEA::snmf(geno,K=kmin:kmax,project="new",repetitions=reps,CPU=cpus,
                  alpha=alpha,tolerance=1e-6,entropy=TRUE,percentage=.1,
                  iterations=5000,ploidy=2,seed=seed)
ce <- rbindlist(lapply(kmin:kmax,function(k) data.table(K=k,run=seq_len(reps),
                                 cross_entropy=LEA::cross.entropy(proj,K=k))))
fwrite(ce,"sNMF_cross_entropy.csv")
pdf("sNMF_ancestry.pdf",width=12,height=6,onefile=TRUE)
for (k in kmin:kmax) {
  r <- which.min(LEA::cross.entropy(proj,K=k))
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
print(ggplot(ce,aes(K,cross_entropy,group=run)) + geom_point(alpha=.3) +
      stat_summary(fun=min,geom="line",color="#315B7D") + theme_bw() +
      labs(title="sNMF cross-entropy",y="Cross-entropy"))
dev.off()
