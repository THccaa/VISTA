#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(vcfR);library(ape);library(pofadinr)})
a <- commandArgs(TRUE)
v <- read.vcfR(a[1], verbose = FALSE)
ids <- colnames(v@gt)[-1]
d <- vcfR2DNAbin(v, consensus = TRUE, extract.haps = FALSE)
dist <- pofadinr::dist.snp(d, model = "GENPOFAD", as.matrix = TRUE)
if (!is.null(rownames(dist))) ids <- rownames(dist)
res <- ape::pcoa(as.dist(dist), correction = "lingoes")
x <- data.table(sample = ids, PCoA1 = res$vectors[,1], PCoA2 = res$vectors[,2])
m <- fread(a[2]); x <- merge(x, m, by = "sample", all.x = TRUE, sort = FALSE)
if (!"population" %in% names(x)) x[, population := "all"]
fwrite(x, "PCoA_coordinates.csv")
fwrite(data.table(axis = seq_along(res$values$Corr_eig), corrected_eigenvalue = res$values$Corr_eig), "PCoA_eigenvalues.csv")
p <- ggplot(x, aes(PCoA1, PCoA2, color=population, text=sample)) + geom_point(size=1.8,alpha=.8) +
  theme_bw() + theme(legend.position="top") + labs(title="GENPOFAD PCoA (Lingoes correction)")
ggsave("PCoA_plot.pdf",p,width=9,height=7)
htmlwidgets::saveWidget(plotly::ggplotly(p,tooltip="text"),"PCoA_interactive.html",selfcontained=TRUE)
