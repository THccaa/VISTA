#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
a <- commandArgs(TRUE)
x <- fread(a[1], check.names = FALSE)
setnames(x, gsub("^#", "", names(x)))
if (!("IID" %in% names(x))) stop("PLINK eigenvec missing IID column")
setnames(x, "IID", "sample")
m <- fread(a[3]); x <- merge(x, m, by = "sample", all.x = TRUE, sort = FALSE)
v <- scan(a[2], quiet = TRUE)
fwrite(x, "PCA_coordinates.csv")
fwrite(data.table(axis = paste0("PC", seq_along(v)), eigenvalue = v, fraction = v/sum(v)), "PCA_eigenvalues.csv")
x[, PC1 := as.numeric(PC1)]; x[, PC2 := as.numeric(PC2)]
if (!"population" %in% names(x)) x[, population := "all"]
p <- ggplot(x, aes(PC1, PC2, color = population, text = sample)) + geom_point(size = 1.8, alpha = .8) +
  labs(x = sprintf("PC1 (%.1f%%)", 100*v[1]/sum(v)), y = sprintf("PC2 (%.1f%%)",100*v[2]/sum(v))) +
  theme_bw() + theme(legend.position="top")
ggsave("PCA_plot.pdf", p, width = 9, height = 7)
htmlwidgets::saveWidget(plotly::ggplotly(p,tooltip="text"),"PCA_interactive.html",selfcontained=TRUE)
